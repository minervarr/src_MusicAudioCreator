// The digital piano in double for the preview (docs/26): the same formulas as instrumentos/piano/preciso, evaluated in 53 bits.
// Its own copy of the pedal lines (author's msg 115: nothing shared; the preview never calls into the precise piano either).
#include "instrumentos/piano/sin_precision/piano_rapido.hh"
#include "nava/fmath.hh"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace nava::inst {
namespace {

struct LineaR {
    struct P { double a, b, v0, v1; };
    std::vector<P> p;
    static double en(const P& q, double s) { return q.v0 + (q.v1 - q.v0) * ((s - q.a) / (q.b - q.a)); }
    const P* pieza(double s) const { for (const P& q : p) if (s >= q.a && s < q.b) return &q; return nullptr; }
    double valor(double s) const { const P* q = pieza(s); return q ? en(*q, s) : 0.0; }
    double formula(double x, double y, double s) const { const P* q = pieza(0.5 * (x + y)); return q ? en(*q, s) : 0.0; }
};

LineaR linea_r(const std::vector<TramoPedal>& ts, PedalTipo tipo, double f, const Rational* ca = nullptr, const Rational* cb = nullptr) {
    LineaR L;
    std::vector<const TramoPedal*> v;
    for (const TramoPedal& t : ts) {
        if (t.tipo != tipo || f < t.desde_hz || f > t.hasta_hz) continue;
        if (ca && (t.inicio < *ca || *cb < t.inicio)) continue;
        v.push_back(&t);
    }
    std::sort(v.begin(), v.end(), [](const TramoPedal* x, const TramoPedal* y) { return x->inicio < y->inicio; });
    for (const TramoPedal* t : v) {
        const double d = t->profundidad;
        const Rational a = t->inicio, a2 = t->inicio + t->subida, b2 = t->fin - t->bajada, b = t->fin;
        if (a < a2) L.p.push_back({to_double(a), to_double(a2), 0.0, d});
        if (a2 < b2) L.p.push_back({to_double(a2), to_double(b2), d, d});
        if (b2 < b) L.p.push_back({to_double(b2), to_double(b), d, 0.0});
    }
    return L;
}
void esq_r(const LineaR& L, std::vector<double>& o) { for (const auto& q : L.p) { o.push_back(q.a); o.push_back(q.b); } }

struct ApagadorR {
    double ts = 0;
    std::vector<double> bp, cum;
    const LineaR* p = nullptr;
    const LineaR* q = nullptr;
    double f(double x, double y, double s) const { return (1.0 - p->formula(x, y, s)) * (1.0 - q->formula(x, y, s)); }
    double simpson(double x, double y, double X, double Y) const {
        const double m = 0.5 * (X + Y);
        return (Y - X) / 6.0 * (f(x, y, X) + 4.0 * f(x, y, m) + f(x, y, Y));
    }
    void preparar(double t, const LineaR& P, const LineaR& Q) {
        ts = t; p = &P; q = &Q;
        std::vector<double> all;
        esq_r(P, all); esq_r(Q, all);
        std::sort(all.begin(), all.end());
        bp.assign(1, ts);
        for (double c : all) if (c > bp.back()) bp.push_back(c);
        cum.assign(1, 0.0);
        for (std::size_t i = 0; i + 1 < bp.size(); ++i) cum.push_back(cum[i] + simpson(bp[i], bp[i + 1], bp[i], bp[i + 1]));
    }
    double integral(double t) const {
        if (!(t > ts)) return 0.0;
        std::size_t i = 0;
        while (i + 1 < bp.size() && t >= bp[i + 1]) ++i;
        if (i + 1 == bp.size()) return cum[i] + (t - bp[i]);
        return cum[i] + simpson(bp[i], bp[i + 1], bp[i], t);
    }
};

struct HaloR {
    double t0 = 0, gamma = 4.0;
    std::vector<double> bp, h;
    const LineaR* p = nullptr;
    double en_tramo(std::size_t i, double s) const {
        const double a = bp[i], y = i + 1 < bp.size() ? bp[i + 1] : a + 1.0;
        const double pa = p->formula(a, y, a);
        const double m = i + 1 < bp.size() ? (p->formula(a, y, y) - pa) / (y - a) : 0.0;
        return pa + m * (s - a) - m / gamma + (h[i] - pa + m / gamma) * std::exp(-gamma * (s - a));
    }
    void preparar(double t, const LineaR& P) {
        t0 = t; p = &P;
        std::vector<double> all;
        esq_r(P, all);
        std::sort(all.begin(), all.end());
        bp.assign(1, t0);
        for (double c : all) if (c > bp.back()) bp.push_back(c);
        h.assign(1, 0.0);
        for (std::size_t i = 0; i + 1 < bp.size(); ++i) h.push_back(en_tramo(i, bp[i + 1]));
    }
    double valor(double t) const {
        if (t < t0) return 0.0;
        std::size_t i = 0;
        while (i + 1 < bp.size() && t >= bp[i + 1]) ++i;
        return en_tramo(i, t);
    }
};

class VozPianoR final : public VozRapida {
public:
    VozPianoR(const NotaPiano& n, const std::vector<TramoPedal>& pedales) {
        const double f = to_double(n.frecuencia);
        const Rational suelta = n.inicio + n.duracion;
        p_ = linea_r(pedales, PedalTipo::Derecho, f);
        q_ = linea_r(pedales, PedalTipo::Tonal, f, &n.inicio, &suelta);
        const LineaR s = linea_r(pedales, PedalTipo::Suave, f);
        t0_ = to_double(n.inicio); dur_ = to_double(n.duracion); f_ = f;
        const double u0 = s.valor(t0_), v = n.fuerza;
        rho0_ = (0.35 + 0.5 * v) * (1.0 - 0.25 * u0);
        const double norma = std::sqrt(1.0 - rho0_ * rho0_);
        const double g0 = std::pow(10.0, n.volumen_db / 20.0) * v * (1.0 - 0.3 * u0);
        const double th = (n.posicion + 1.0) * std::numbers::pi / 4.0;
        gl_ = g0 * norma * std::cos(th); gr_ = g0 * norma * std::sin(th);
        const double T = n.caida > 0.0 ? n.caida : 15.0 * fm::pow(261.6256 / f, 0.7);
        r_ = 3.0 * std::log(10.0) / T;
        d_ = 3.0 * std::log(10.0) / n.apagado;
        ch_ = 0.25 * (std::numbers::pi * std::numbers::pi / 6.0 - 1.0);
        ap_.preparar(to_double(suelta), p_, q_);
        halo_.preparar(t0_, p_);
        // the same declared end as the precise piano (first multiple of 1/1024 s below 1e-20, in nava::fm)
        const double K = std::fabs(g0) * norma * (1.0 / (1.0 - rho0_) + ch_ * 0.8 / (1.0 - 0.8 * rho0_));
        auto cota = [&](std::int64_t k) {
            const double tau = static_cast<double>(k) / 1024.0;
            const double D = tau < dur_ ? 1.0 : fm::exp(-d_ * ap_.integral(t0_ + tau));
            return K * fm::exp(-0.85 * r_ * tau) * D;
        };
        std::int64_t hi = 1;
        while (!(cota(hi) < 1e-20)) hi *= 2;
        std::int64_t lo = hi / 2;
        while (hi - lo > 1) { const std::int64_t m = (lo + hi) / 2; (cota(m) < 1e-20 ? hi : lo) = m; }
        inicio = n.inicio;
        fin = n.inicio + make_rational(hi, 1024);
    }
    void valor(double tau, double& l, double& r) const override {
        const double t = t0_ + tau;
        const double D = tau < dur_ ? 1.0 : std::exp(-d_ * ap_.integral(t));
        const double H = halo_.valor(t);
        double cyc = f_ * tau;
        cyc -= std::floor(cyc);
        const double s = std::sin(2.0 * std::numbers::pi * cyc), c = std::cos(2.0 * std::numbers::pi * cyc);
        double x = 0.0, el = 0.0, rl = 0.0;
        for (int k = 0; k < 2; ++k) {
            const double rk = k == 0 ? 5.0 * r_ : r_, w = k == 0 ? 0.6 : 0.4;
            const double E = std::exp(-0.85 * rk * tau), rho = rho0_ * std::exp(-0.15 * rk * tau);
            x += w * E * (rho / rho0_) * s / (1.0 - 2.0 * rho * c + rho * rho);
            if (k == 1) { el = E; rl = rho; }
        }
        if (H != 0.0) {
            const double rh = 0.8 * rl;
            x += ch_ * H * el * (rh / rho0_) * (c - rh) / (1.0 - 2.0 * rh * c + rh * rh);
        }
        x *= D;
        l = x * gl_; r = x * gr_;
    }
private:
    LineaR p_, q_;
    ApagadorR ap_;
    HaloR halo_;
    double t0_ = 0, dur_ = 0, f_ = 0, rho0_ = 0, gl_ = 0, gr_ = 0, r_ = 0, d_ = 0, ch_ = 0;
};
}  // namespace

void piano_voces_rapidas(const Document& doc, VocesRapidas& out) {
    for (const NotaPiano& n : doc.piano) out.push_back(std::make_unique<VozPianoR>(n, doc.pedales));
}
}  // namespace nava::inst
