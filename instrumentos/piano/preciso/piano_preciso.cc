// The digital piano in double-double (docs/26, section "Piano"). Perfect harmonics n f (msg 114); every partial falls with its own
// exponential rate r_k (0.85 + 0.15 n), so the infinite series stays a closed form with rho_k(tau) = rho0 exp(-0.15 r_k tau):
//   string = sum_k w_k exp(-0.85 r_k tau) (rho_k / rho0) sin(phi) / (1 - 2 rho_k cos(phi) + rho_k^2)
// two stages (fast 5r weight 0.6, slow r weight 0.4). The damper D, the sympathetic halo H and the pedals are exact functions of the
// pedal lines (piecewise linear between exact rational corners). Nothing here knows a sample rate.
#include "instrumentos/piano/preciso/piano_preciso.hh"
#include "nava/fmath.hh"

#include <algorithm>
#include <cmath>
#include <limits>

namespace nava::inst {

namespace {

Dd dd_rat(Rational r) { return Dd::from_int(r.num) / Dd::from_int(r.den); }

// A piecewise-linear line of time: value v0 at a going linearly to v1 at b on [a, b); 0 outside every piece. Pieces sorted, disjoint.
template <class T> struct Linea {
    struct P { T a, b, v0, v1; };
    std::vector<P> p;
    T en(const P& q, const T& s) const { return q.v0 + (q.v1 - q.v0) * ((s - q.a) / (q.b - q.a)); }
    const P* pieza(const T& s) const {   // the piece with a <= s < b (right-continuous)
        for (const P& q : p) if (!(s < q.a) && s < q.b) return &q;
        return nullptr;
    }
    T valor(const T& s) const { const P* q = pieza(s); return q ? en(*q, s) : T(0.0); }
    // value of the linear formula that holds on (x, y) (the piece containing their midpoint), at s
    T formula(const T& x, const T& y, const T& s) const {
        const T m = (x + y) * T(0.5);
        const P* q = pieza(m);
        return q ? en(*q, s) : T(0.0);
    }
};

// Trapezoid pieces of the pedal stretches of one kind that act on frequency f.
template <class T, class Conv> Linea<T> linea_de(const std::vector<TramoPedal>& ts, PedalTipo tipo, double f, Conv conv,
                                                const Rational* captura_a = nullptr, const Rational* captura_b = nullptr) {
    Linea<T> L;
    std::vector<const TramoPedal*> v;
    for (const TramoPedal& t : ts) {
        if (t.tipo != tipo || f < t.desde_hz || f > t.hasta_hz) continue;
        if (captura_a && (t.inicio < *captura_a || *captura_b < t.inicio)) continue;   // sostenuto: key down when pressed
        v.push_back(&t);
    }
    std::sort(v.begin(), v.end(), [](const TramoPedal* x, const TramoPedal* y) { return x->inicio < y->inicio; });
    for (const TramoPedal* t : v) {
        const T d(t->profundidad);
        const Rational a = t->inicio, a2 = t->inicio + t->subida, b2 = t->fin - t->bajada, b = t->fin;
        if (a < a2) L.p.push_back({conv(a), conv(a2), T(0.0), d});
        if (a2 < b2) L.p.push_back({conv(a2), conv(b2), d, d});
        if (b2 < b) L.p.push_back({conv(b2), conv(b), d, T(0.0)});
    }
    return L;
}

template <class T> void esquinas_de(const Linea<T>& L, std::vector<T>& out) { for (const auto& q : L.p) { out.push_back(q.a); out.push_back(q.b); } }

// The damper integral I(t) = integral from ts to t of (1 - p)(1 - q) ds, exact (the integrand is quadratic between corners: Simpson).
template <class T> struct Apagador {
    T ts;
    std::vector<T> bp, cum;   // breakpoints >= ts and the integral up to each
    const Linea<T>* p = nullptr;
    const Linea<T>* q = nullptr;
    T f(const T& x, const T& y, const T& s) const {
        return (T(1.0) - p->formula(x, y, s)) * (T(1.0) - q->formula(x, y, s));
    }
    T simpson(const T& x, const T& y, const T& X, const T& Y) const {   // integral over [X, Y] inside the interval (x, y)
        const T m = (X + Y) * T(0.5);
        return (Y - X) / T(6.0) * (f(x, y, X) + T(4.0) * f(x, y, m) + f(x, y, Y));
    }
    void preparar(const T& ts_, const Linea<T>& P, const Linea<T>& Q) {
        ts = ts_; p = &P; q = &Q;
        std::vector<T> all;
        esquinas_de(P, all); esquinas_de(Q, all);
        bp.assign(1, ts);
        std::sort(all.begin(), all.end(), [](const T& x, const T& y) { return x < y; });
        for (const T& c : all) if (bp.back() < c) bp.push_back(c);
        cum.assign(1, T(0.0));
        for (std::size_t i = 0; i + 1 < bp.size(); ++i) cum.push_back(cum[i] + simpson(bp[i], bp[i + 1], bp[i], bp[i + 1]));
    }
    T integral(const T& t) const {
        if (!(ts < t)) return T(0.0);
        std::size_t i = 0;
        while (i + 1 < bp.size() && !(t < bp[i + 1])) ++i;
        if (i + 1 == bp.size()) return cum[i] + (t - bp[i]);   // no pedal after the last corner: the integrand is 1
        return cum[i] + simpson(bp[i], bp[i + 1], bp[i], t);
    }
};

// The halo build-up H' = gamma (p - H), H(t0) = 0, exact on each linear piece of p.
template <class T, class Exp> struct Halo {
    T t0, gamma;
    std::vector<T> bp, h;
    const Linea<T>* p = nullptr;
    T en_tramo(std::size_t i, const T& s, Exp ex) const {   // H at s inside [bp[i], bp[i+1])
        const T a = bp[i];
        const T y = (i + 1 < bp.size()) ? bp[i + 1] : a + T(1.0);
        const T pa = p->formula(a, y, a);
        const T m = (i + 1 < bp.size()) ? (p->formula(a, y, y) - pa) / (y - a) : T(0.0);
        return pa + m * (s - a) - m / gamma + (h[i] - pa + m / gamma) * ex(-(gamma * (s - a)));
    }
    void preparar(const T& t0_, const T& g, const Linea<T>& P, Exp ex) {
        t0 = t0_; gamma = g; p = &P;
        std::vector<T> all;
        esquinas_de(P, all);
        std::sort(all.begin(), all.end(), [](const T& x, const T& y) { return x < y; });
        bp.assign(1, t0);
        for (const T& c : all) if (bp.back() < c) bp.push_back(c);
        h.assign(1, T(0.0));
        for (std::size_t i = 0; i + 1 < bp.size(); ++i) h.push_back(en_tramo(i, bp[i + 1], ex));
    }
    T valor(const T& t, Exp ex) const {
        if (t < t0) return T(0.0);
        std::size_t i = 0;
        while (i + 1 < bp.size() && !(t < bp[i + 1])) ++i;
        return en_tramo(i, t, ex);
    }
};

struct DdExp { Dd operator()(const Dd& x) const { return dd_exp(x); } };
struct DExp { double operator()(double x) const { return fm::exp(x); } };

class VozPiano final : public VozPrecisa {
public:
    VozPiano(const NotaPiano& n, const std::vector<TramoPedal>& pedales) {
        const double f = to_double(n.frecuencia);
        const Rational suelta = n.inicio + n.duracion;
        auto cdd = [](Rational r) { return dd_rat(r); };
        auto cd = [](Rational r) { return to_double(r); };
        p_ = linea_de<Dd>(pedales, PedalTipo::Derecho, f, cdd);
        q_ = linea_de<Dd>(pedales, PedalTipo::Tonal, f, cdd, &n.inicio, &suelta);
        const Linea<Dd> s_ = linea_de<Dd>(pedales, PedalTipo::Suave, f, cdd);
        t0_ = dd_rat(n.inicio);
        dur_ = dd_rat(n.duracion);
        f_ = dd_rat(n.frecuencia);
        const Dd u0 = s_.valor(t0_);            // soft pedal at the strike
        const Dd v(n.fuerza);
        rho0_ = (Dd(0.35) + Dd(0.5) * v) * (Dd(1.0) - Dd(0.25) * u0);
        norma_ = dd_sqrt(Dd(1.0) - rho0_ * rho0_);
        const Dd g0 = dd_pow10_over20(n.volumen_db) * v * (Dd(1.0) - Dd(0.3) * u0);
        const Dd cyc = (Dd(n.posicion) + Dd(1.0)) / Dd(8.0);
        gl_ = g0 * norma_ * dd_cos2pi(cyc);
        gr_ = g0 * norma_ * dd_sin2pi(cyc);
        const double T = n.caida > 0.0 ? n.caida : 15.0 * fm::pow(261.6256 / f, 0.7);
        const Dd ln1000 = Dd(3.0) * dd_ln10();
        r_ = ln1000 / Dd(T);
        d_ = ln1000 / Dd(n.apagado);
        const Dd pi = dd_pi();
        ch_ = Dd(0.25) * (pi * pi / Dd(6.0) - Dd(1.0));
        apag_.preparar(dd_rat(suelta), p_, q_);
        halo_.preparar(t0_, Dd(4.0), p_, DdExp{});

        // ---- the declared end: first multiple of 1/1024 s where the absolute bound falls below 1e-20 (-400 dBFS), in nava::fm double
        Linea<double> pd = linea_de<double>(pedales, PedalTipo::Derecho, f, cd);
        Linea<double> qd = linea_de<double>(pedales, PedalTipo::Tonal, f, cd, &n.inicio, &suelta);
        Apagador<double> ad;
        ad.preparar(to_double(suelta), pd, qd);
        const double rho0 = rho0_.to_double(), rd = r_.to_double(), dd = d_.to_double();
        const double K = std::fabs(g0.to_double()) * norma_.to_double() * (1.0 / (1.0 - rho0) + ch_.to_double() * 0.8 / (1.0 - 0.8 * rho0));
        const double ti = to_double(n.inicio), td = to_double(n.duracion);
        auto cota = [&](std::int64_t k) {
            const double tau = static_cast<double>(k) / 1024.0;
            const double D = tau < td ? 1.0 : fm::exp(-dd * ad.integral(ti + tau));
            return K * fm::exp(-0.85 * rd * tau) * D;
        };
        std::int64_t hi = 1;
        while (!(cota(hi) < 1e-20)) hi *= 2;
        std::int64_t lo = hi / 2;   // cota(lo) >= 1e-20 or lo == 0
        while (hi - lo > 1) { const std::int64_t m = (lo + hi) / 2; (cota(m) < 1e-20 ? hi : lo) = m; }
        fin = n.inicio + make_rational(hi, 1024);
        cond_ = 1.0 / ((1.0 - rho0) * (1.0 - rho0));
        slope_ = K * cond_ * 6.2831853071795865 * f * (1.0 + ch_.to_double());

        inicio = n.inicio;
        esquinas.push_back(n.inicio);
        if (suelta < fin) esquinas.push_back(suelta);
        esquinas.push_back(fin);
        for (const TramoPedal& t : pedales)
            for (const Rational& c : {t.inicio, t.inicio + t.subida, t.fin - t.bajada, t.fin})
                if (inicio < c && c < fin) esquinas.push_back(c);
    }
    void valor(const Dd& tau, Dd& l, Dd& r, double& cond, double& err) const override {
        const Dd t = t0_ + tau;
        const Dd D = tau < dur_ ? Dd(1.0) : dd_exp(-(d_ * apag_.integral(t)));
        const Dd H = halo_.valor(t, DdExp{});
        Dd s, c;
        dd_sincos2pi(f_ * tau, s, c);
        const Dd one(1.0), two(2.0), a85 = Dd(17.0) / Dd(20.0), b15 = Dd(3.0) / Dd(20.0);
        Dd cuerda(0.0), lenta_e, lenta_rho;
        for (int k = 0; k < 2; ++k) {
            const Dd rk = k == 0 ? Dd(5.0) * r_ : r_;
            const Dd w = k == 0 ? Dd(0.6) : Dd(0.4);
            const Dd E = dd_exp(-(a85 * rk * tau));
            const Dd rho = rho0_ * dd_exp(-(b15 * rk * tau));
            cuerda = cuerda + w * E * (rho / rho0_) * s / (one - two * rho * c + rho * rho);
            if (k == 1) { lenta_e = E; lenta_rho = rho; }
        }
        Dd x = cuerda;
        if (!(H.hi == 0.0 && H.lo == 0.0)) {
            const Dd rh = Dd(0.8) * lenta_rho;
            x = x + ch_ * H * lenta_e * (rh / rho0_) * (c - rh) / (one - two * rh * c + rh * rh);
        }
        x = x * D;
        l = x * gl_;
        r = x * gr_;
        cond = std::max(cond, cond_);
        err += slope_ * std::fabs(tau.hi) * 1e-31;
    }
private:
    Linea<Dd> p_, q_;
    Apagador<Dd> apag_;
    Halo<Dd, DdExp> halo_;
    Dd t0_, dur_, f_, rho0_, norma_, gl_, gr_, r_, d_, ch_;
    double cond_ = 1.0, slope_ = 0.0;
};

}  // namespace

void piano_voces_precisas(const Document& doc, VocesPrecisas& out) {
    for (const NotaPiano& n : doc.piano) out.push_back(std::make_unique<VozPiano>(n, doc.pedales));
}

}  // namespace nava::inst
