// The digital viola in double-double (docs/26, section "Viola"): the ideal string bowed by the ideal bow, no wood (msgs 122-123).
//   x = g e(tau) a(tau) (1/rho) atan2(rho sin(phi), 1 - rho cos(phi)),  rho = 0.3 + 0.6 p(tau)   (= sum rho^(n-1) sin(n phi) / n)
// phi = 2 pi Phi, Phi = integral of B(s) (1 + delta(s) sin(2 pi nu s)) ds in closed form (glide B and vibrato depth delta linear
// between exact corners, so the integrand is a quadratic times a sine). Nothing here knows a sample rate.
#include "instrumentos/viola/preciso/viola_preciso.hh"
#include "nava/fmath.hh"

#include <algorithm>
#include <cmath>

namespace nava::inst {

namespace {
Dd dd_rat(Rational r) { return Dd::from_int(r.num) / Dd::from_int(r.den); }
}  // namespace

Dd viola_atan2_dd(const Dd& y, const Dd& x) {
    // angle = 2 atan(y / (r + x)), r = |(x, y)|; x > 0 so |t| < 1
    const Dd one(1.0);
    const Dd rr = dd_sqrt(x * x + y * y);
    Dd t = y / (rr + x);
    for (int h = 0; h < 2; ++h) t = t / (one + dd_sqrt(one + t * t));   // two more halvings: |t| < tan(pi/16)
    const Dd t2 = t * t;
    Dd term = t, sum = t;
    for (int k = 1; k < 60; ++k) {
        term = -(term * t2);
        const Dd add = term / Dd::from_int(2 * k + 1);
        sum = sum + add;
        if (std::fabs(add.hi) < 1e-36 * (std::fabs(sum.hi) + 1e-300)) break;
    }
    return Dd(8.0) * sum;   // 2 * 2 * 2
}

namespace {

class VozViola final : public VozPrecisa {
public:
    explicit VozViola(const NotaViola& n) {
        inicio = n.inicio;
        fin = n.inicio + n.duracion + n.liberacion;
        dur_ = dd_rat(n.duracion);
        att_ = dd_rat(n.ataque);
        rel_ = dd_rat(n.liberacion);
        att_pos_ = n.ataque.num > 0;
        rel_pos_ = n.liberacion.num > 0;
        nivel_suelta_ = (att_pos_ && n.duracion < n.ataque) ? dur_ / att_ : Dd(1.0);
        p0_ = Dd(n.presion0); p1_ = Dd(n.presion1);
        a0_ = Dd(n.arco0); a1_ = Dd(n.arco1);
        const Dd g = dd_pow10_over20(n.volumen_db);
        const Dd cyc = (Dd(n.posicion) + Dd(1.0)) / Dd(8.0);
        gl_ = g * dd_cos2pi(cyc);
        gr_ = g * dd_sin2pi(cyc);
        // ---- the phase: pieces split at the glide end L and the vibrato ramp end R (tone time, exact)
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
        // on [s0, s1): B = b0 + b1 s, delta = d0 + d1 s (s = tone time)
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
        // bounds
        const double rmax = 0.3 + 0.6 * std::max(n.presion0, n.presion1);
        cond_ = 1.0 / ((1.0 - rmax) * (1.0 - rmax));
        const double fmax = std::max(to_double(n.frecuencia), glide ? to_double(n.desde) : 0.0) * (1.0 + dmax.to_double());
        slope_ = (std::fabs(gl_.hi) + std::fabs(gr_.hi)) * 6.2831853071795865 * fmax / (1.0 - rmax);
        for (const Rational& c : {n.inicio, n.inicio + std::min(n.ataque, n.duracion), n.inicio + n.duracion, fin}) esquinas.push_back(c);
        if (glide) esquinas.push_back(n.inicio + n.ligado);
        if (ramp && n.vibrato_retraso < n.duracion + n.liberacion) esquinas.push_back(n.inicio + n.vibrato_retraso);
    }
    void valor(const Dd& tau, Dd& l, Dd& r, double& cond, double& err) const override {
        Dd e;
        if (tau < dur_) e = (att_pos_ && tau < att_) ? tau / att_ : Dd(1.0);
        else if (rel_pos_) {
            const Dd k = Dd(1.0) - (tau - dur_) / rel_;
            e = Dd(0.0) < k ? nivel_suelta_ * k : Dd(0.0);
        } else e = Dd(0.0);
        if (e.hi == 0.0 && e.lo == 0.0) { l = r = Dd(0.0); return; }
        const Dd u = tau < dur_ ? tau / dur_ : Dd(1.0);
        const Dd p = p0_ + (p1_ - p0_) * u;
        const Dd a = a0_ + (a1_ - a0_) * u;
        const Dd rho = Dd(0.3) + Dd(0.6) * p;
        std::size_t i = 0;
        while (i + 1 < piezas_.size() && !(tau < piezas_[i + 1].s0)) ++i;
        const Dd Phi = Phi_[i] + integral(i, tau);
        Dd s, c;
        dd_sincos2pi(Phi, s, c);
        const Dd v = viola_atan2_dd(rho * s, Dd(1.0) - rho * c) / rho;
        const Dd x = v * e * a;
        l = x * gl_;
        r = x * gr_;
        cond = std::max(cond, cond_);
        err += slope_ * std::fabs(tau.hi) * 1e-31;
    }
private:
    struct Pieza { Dd s0, b0, b1, d0, d1, c0, c1, c2; };
    // integral of B(s)(1 + delta(s) sin(omega s)) over [s0 of piece i, x]
    Dd integral(std::size_t i, const Dd& x) const {
        const Pieza& q = piezas_[i];
        const Dd a = q.s0;
        Dd out = q.b0 * (x - a) + q.b1 * (x * x - a * a) * Dd(0.5);
        if (vib_) {
            // G(s) = -q(s) cos(ws)/w + q'(s) sin(ws)/w^2 + q''(s) cos(ws)/w^3, q = c0 + c1 s + c2 s^2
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
    std::vector<Pieza> piezas_;
    std::vector<Dd> Phi_;
    Dd dur_, att_, rel_, nivel_suelta_, p0_, p1_, a0_, a1_, gl_, gr_, nu_, omega_;
    bool att_pos_ = false, rel_pos_ = false, vib_ = false;
    double cond_ = 1.0, slope_ = 0.0;
};

}  // namespace

void viola_voces_precisas(const Document& doc, VocesPrecisas& out) {
    for (const NotaViola& n : doc.viola) out.push_back(std::make_unique<VozViola>(n));
}

}  // namespace nava::inst
