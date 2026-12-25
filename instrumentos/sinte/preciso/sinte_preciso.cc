// The digital synthesizer in double-double (docs/28). Every copy of a note is one voice:
//   x = g_k e(tau) W(m_k Phi(tau) + o_k)
//   sawtooth  W = S(x) = (1/rho) atan2(rho sin 2 pi x, 1 - rho cos 2 pi x) = sum rho^(n-1) sin(2 pi n x) / n   (rho = 0: sin 2 pi x)
//   pulse     W = (S(x) - S(x - d)) / 2           (d = width; 1/2 is the square: only odd harmonics)
//   sine      W = sin 2 pi x                      (also the sub-oscillator, with m = 1/2)
// rho (the brightness, the "filter") and d are straight lines in time; e is the ADSR made of straight lines; Phi is the exact
// integral of the frequency (glide and vibrato, as the viola's, own copy). m_k = 2^(c_k/1200) (detune), o_k = k/N cycles.
// Infinite partials, no band, no rate: nothing here knows a sample rate (msg 75).
#include "instrumentos/sinte/preciso/sinte_preciso.hh"
#include "nava/fmath.hh"

#include <algorithm>
#include <cmath>

namespace nava::inst {

namespace {
Dd dd_rat(Rational r) { return Dd::from_int(r.num) / Dd::from_int(r.den); }
}  // namespace

Dd sinte_atan2_dd(const Dd& y, const Dd& x) {
    // angle = 2 atan(y / (r + x)), r = |(x, y)|; x > 0 so |t| < 1; two more halvings, then the Taylor series
    const Dd one(1.0);
    const Dd rr = dd_sqrt(x * x + y * y);
    Dd t = y / (rr + x);
    for (int h = 0; h < 2; ++h) t = t / (one + dd_sqrt(one + t * t));
    const Dd t2 = t * t;
    Dd term = t, sum = t;
    for (int k = 1; k < 60; ++k) {
        term = -(term * t2);
        const Dd add = term / Dd::from_int(2 * k + 1);
        sum = sum + add;
        if (std::fabs(add.hi) < 1e-36 * (std::fabs(sum.hi) + 1e-300)) break;
    }
    return Dd(8.0) * sum;
}

namespace {

struct Copia { Dd m, o; double pos = 0.0; Dd g; OndaSinte onda = OndaSinte::Sierra; double mmax = 1.0; };

class VozSinte final : public VozPrecisa {
public:
    VozSinte(const NotaSinte& n, const Copia& k) : onda_(k.onda), m_(k.m), o_(k.o) {
        inicio = n.inicio;
        fin = n.inicio + n.duracion + n.liberacion;
        dur_ = dd_rat(n.duracion); att_ = dd_rat(n.ataque); dec_ = dd_rat(n.caida); rel_ = dd_rat(n.liberacion);
        S_ = Dd(n.sostenido);
        dec_pos_ = n.caida.num > 0;
        // the level reached when the key is released (the release starts from it: no jump)
        if (n.duracion < n.ataque) suelta_ = dur_ / att_;
        else if (dec_pos_ && n.duracion < n.ataque + n.caida) suelta_ = Dd(1.0) - (Dd(1.0) - S_) * ((dur_ - att_) / dec_);
        else suelta_ = S_;
        b0_ = Dd(n.brillo0); b1_ = Dd(n.brillo1);
        Tb_ = n.brillo_tiempo.num > 0 ? dd_rat(n.brillo_tiempo) : dur_;
        d0_ = Dd(n.ancho0); d1_ = Dd(n.ancho1);
        const Dd cyc = (Dd(k.pos) + Dd(1.0)) / Dd(8.0);
        gl_ = k.g * dd_cos2pi(cyc);
        gr_ = k.g * dd_sin2pi(cyc);
        // ---- the phase of the note (before the copy's ratio): pieces at the glide end L and the vibrato ramp end R
        const Dd f = dd_rat(n.frecuencia);
        const bool glide = n.ligado.num > 0;
        const Dd L = glide ? dd_rat(n.ligado) : Dd(0.0);
        const Dd fd = glide ? dd_rat(n.desde) : f;
        const Dd dmax = n.vibrato_cents > 0.0 ? dd_exp2(Dd(n.vibrato_cents) / Dd(1200.0)) - Dd(1.0) : Dd(0.0);
        const bool ramp = n.vibrato_retraso.num > 0;
        const Dd R = ramp ? dd_rat(n.vibrato_retraso) : Dd(0.0);
        nu_ = Dd(n.vibrato_hz);
        std::vector<Rational> cortes{Rational{0, 1}};
        auto add = [&](Rational r) { if (Rational{0, 1} < r) cortes.push_back(r); };
        if (glide) add(n.ligado);
        if (ramp) add(n.vibrato_retraso);
        std::sort(cortes.begin(), cortes.end());
        cortes.erase(std::unique(cortes.begin(), cortes.end()), cortes.end());
        for (std::size_t i = 0; i < cortes.size(); ++i) {
            Pieza q;
            q.s0 = dd_rat(cortes[i]);
            const Dd mid = i + 1 < cortes.size() ? (q.s0 + dd_rat(cortes[i + 1])) * Dd(0.5) : q.s0 + Dd(1.0);
            if (glide && mid < L) { q.b1 = (f - fd) / L; q.b0 = fd; } else { q.b1 = Dd(0.0); q.b0 = f; }
            if (ramp && mid < R) { q.d1 = dmax / R; q.d0 = Dd(0.0); } else { q.d1 = Dd(0.0); q.d0 = dmax; }
            q.c0 = q.b0 * q.d0;
            q.c1 = q.b0 * q.d1 + q.b1 * q.d0;
            q.c2 = q.b1 * q.d1;
            piezas_.push_back(q);
        }
        vib_ = !(dmax.hi == 0.0 && dmax.lo == 0.0) && nu_.hi > 0.0;
        omega_ = Dd(2.0) * dd_pi() * nu_;
        Phi_.assign(1, Dd(0.0));
        for (std::size_t i = 0; i + 1 < piezas_.size(); ++i) Phi_.push_back(Phi_[i] + integral(i, piezas_[i + 1].s0));
        // ---- bounds: the closed form loses at most ~1/(1-rho)^2 of relative digits; the slope bounds the phase error
        const double rmax = onda_ == OndaSinte::Seno ? 0.0 : std::max(n.brillo0, n.brillo1);
        cond_ = 1.0 / ((1.0 - rmax) * (1.0 - rmax));
        const double fmax = std::max(to_double(n.frecuencia), glide ? to_double(n.desde) : 0.0) * (1.0 + dmax.to_double()) * k.mmax;
        slope_ = 2.0 * (std::fabs(gl_.hi) + std::fabs(gr_.hi)) * 6.2831853071795865 * fmax / (1.0 - rmax);
        // ---- the corners (exact): attack end, decay end, key release, end; brightness ramp end; glide and vibrato ramp ends
        const Rational life = n.duracion + n.liberacion;
        auto esq = [&](Rational tau) { if (Rational{0, 1} < tau && tau < life) esquinas.push_back(n.inicio + tau); };
        esquinas.push_back(n.inicio);
        esquinas.push_back(fin);
        esq(std::min(n.ataque, n.duracion));
        if (dec_pos_) esq(std::min(n.ataque + n.caida, n.duracion));
        esq(n.duracion);
        esq(n.brillo_tiempo.num > 0 ? n.brillo_tiempo : n.duracion);
        if (glide) esq(n.ligado);
        if (ramp) esq(n.vibrato_retraso);
    }
    void valor(const Dd& tau, Dd& l, Dd& r, double& cond, double& err) const override {
        const Dd one(1.0);
        Dd e;
        if (tau < dur_) {
            if (tau < att_) e = tau / att_;
            else if (dec_pos_ && tau < att_ + dec_) e = one - (one - S_) * ((tau - att_) / dec_);
            else e = S_;
        } else {
            const Dd k = one - (tau - dur_) / rel_;
            e = Dd(0.0) < k ? suelta_ * k : Dd(0.0);
        }
        if (e.hi == 0.0 && e.lo == 0.0) { l = r = Dd(0.0); return; }
        std::size_t i = 0;
        while (i + 1 < piezas_.size() && !(tau < piezas_[i + 1].s0)) ++i;
        const Dd x = m_ * (Phi_[i] + integral(i, tau)) + o_;
        Dd w;
        if (onda_ == OndaSinte::Seno) {
            w = dd_sin2pi(x - dd_floor(x));
        } else {
            const Dd rho = tau < Tb_ ? b0_ + (b1_ - b0_) * (tau / Tb_) : b1_;
            w = saw(x, rho);
            if (onda_ == OndaSinte::Pulso) {
                const Dd d = tau < dur_ ? d0_ + (d1_ - d0_) * (tau / dur_) : d1_;
                w = (w - saw(x - d, rho)) * Dd(0.5);
            }
        }
        const Dd v = w * e;
        l = v * gl_;
        r = v * gr_;
        cond = std::max(cond, cond_);
        err += slope_ * std::fabs(tau.hi) * 1e-31;
    }
private:
    static Dd saw(const Dd& x, const Dd& rho) {
        const Dd fr = x - dd_floor(x);
        Dd s, c;
        dd_sincos2pi(fr, s, c);
        if (rho.hi == 0.0 && rho.lo == 0.0) return s;
        return sinte_atan2_dd(rho * s, Dd(1.0) - rho * c) / rho;
    }
    struct Pieza { Dd s0, b0, b1, d0, d1, c0, c1, c2; };
    Dd integral(std::size_t i, const Dd& x) const {
        const Pieza& q = piezas_[i];
        const Dd a = q.s0;
        Dd out = q.b0 * (x - a) + q.b1 * (x * x - a * a) * Dd(0.5);
        if (vib_) {
            auto G = [&](const Dd& sv) {
                Dd sn, cs;
                dd_sincos2pi(nu_ * sv, sn, cs);
                const Dd qv = q.c0 + q.c1 * sv + q.c2 * sv * sv;
                const Dd qd = q.c1 + Dd(2.0) * q.c2 * sv;
                const Dd qdd = Dd(2.0) * q.c2;
                const Dd w = omega_;
                return -(qv * cs / w) + qd * sn / (w * w) + qdd * cs / (w * w * w);
            };
            out = out + (G(x) - G(a));
        }
        return out;
    }
    OndaSinte onda_;
    Dd m_, o_;
    std::vector<Pieza> piezas_;
    std::vector<Dd> Phi_;
    Dd dur_, att_, dec_, rel_, S_, suelta_, b0_, b1_, Tb_, d0_, d1_, gl_, gr_, nu_, omega_;
    bool dec_pos_ = false, vib_ = false;
    double cond_ = 1.0, slope_ = 0.0;
};

}  // namespace

void sinte_voces_precisas(const Document& doc, VocesPrecisas& out) {
    for (const NotaSinte& n : doc.sinte) {
        const int N = n.voces;
        const Dd g = dd_pow10_over20(n.volumen_db) / dd_sqrt(Dd::from_int(N));   // N copies: the same power as one
        const double mmax = N > 1 ? std::exp2(n.desafinar / 1200.0) * 1.0000001 : 1.0;   // only for the error bound
        for (int k = 0; k < N; ++k) {
            const double sp = N > 1 ? 2.0 * k / (N - 1) - 1.0 : 0.0;   // -1 .. 1
            Copia c;
            c.m = N > 1 ? dd_exp2(Dd(n.desafinar) * Dd(sp) / Dd(1200.0)) : Dd(1.0);
            c.o = Dd::from_int(k) / Dd::from_int(N);
            c.pos = std::clamp(n.posicion + n.abrir * sp, -1.0, 1.0);
            c.g = g;
            c.onda = n.onda;
            c.mmax = mmax;
            out.push_back(std::make_unique<VozSinte>(n, c));
        }
        if (n.sub) {
            Copia c;
            c.m = Dd(0.5);
            c.o = Dd(0.0);
            c.pos = n.posicion;
            c.g = dd_pow10_over20(n.volumen_db + n.sub_db);
            c.onda = OndaSinte::Seno;
            out.push_back(std::make_unique<VozSinte>(n, c));
        }
    }
}

}  // namespace nava::inst
