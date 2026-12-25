// The digital viola in double for the preview (docs/26): the same formulas as instrumentos/viola/preciso, evaluated in 53 bits.
#include "instrumentos/viola/sin_precision/viola_rapida.hh"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace nava::inst {
namespace {
class VozViolaR final : public VozRapida {
public:
    explicit VozViolaR(const NotaViola& n) {
        inicio = n.inicio;
        fin = n.inicio + n.duracion + n.liberacion;
        dur_ = to_double(n.duracion); att_ = to_double(n.ataque); rel_ = to_double(n.liberacion);
        nivel_ = (n.ataque.num > 0 && n.duracion < n.ataque) ? dur_ / att_ : 1.0;
        p0_ = n.presion0; p1_ = n.presion1; a0_ = n.arco0; a1_ = n.arco1;
        const double g = std::pow(10.0, n.volumen_db / 20.0), th = (n.posicion + 1.0) * std::numbers::pi / 4.0;
        gl_ = g * std::cos(th); gr_ = g * std::sin(th);
        const double f = to_double(n.frecuencia);
        const bool glide = n.ligado.num > 0;
        const double L = glide ? to_double(n.ligado) : 0.0, fd = glide ? to_double(n.desde) : f;
        const double dmax = n.vibrato_cents > 0.0 ? std::exp2(n.vibrato_cents / 1200.0) - 1.0 : 0.0;
        const bool ramp = n.vibrato_retraso.num > 0;
        const double R = ramp ? to_double(n.vibrato_retraso) : 0.0;
        nu_ = n.vibrato_hz;
        omega_ = 2.0 * std::numbers::pi * nu_;
        vib_ = dmax != 0.0 && nu_ > 0.0;
        std::vector<double> cortes{0.0};
        if (glide) cortes.push_back(L);
        if (ramp) cortes.push_back(R);
        std::sort(cortes.begin(), cortes.end());
        cortes.erase(std::unique(cortes.begin(), cortes.end()), cortes.end());
        for (std::size_t i = 0; i < cortes.size(); ++i) {
            P q;
            q.s0 = cortes[i];
            const double mid = i + 1 < cortes.size() ? 0.5 * (cortes[i] + cortes[i + 1]) : cortes[i] + 1.0;
            if (glide && mid < L) { q.b1 = (f - fd) / L; q.b0 = fd; } else { q.b1 = 0.0; q.b0 = f; }
            if (ramp && mid < R) { q.d1 = dmax / R; q.d0 = 0.0; } else { q.d1 = 0.0; q.d0 = dmax; }
            q.c0 = q.b0 * q.d0; q.c1 = q.b0 * q.d1 + q.b1 * q.d0; q.c2 = q.b1 * q.d1;
            ps_.push_back(q);
        }
        Phi_.assign(1, 0.0);
        for (std::size_t i = 0; i + 1 < ps_.size(); ++i) Phi_.push_back(Phi_[i] + integral(i, ps_[i + 1].s0));
    }
    void valor(double tau, double& l, double& r) const override {
        double e;
        if (tau < dur_) e = (att_ > 0.0 && tau < att_) ? tau / att_ : 1.0;
        else if (rel_ > 0.0) { const double k = 1.0 - (tau - dur_) / rel_; e = k > 0.0 ? nivel_ * k : 0.0; }
        else e = 0.0;
        if (e == 0.0) { l = r = 0.0; return; }
        const double u = tau < dur_ ? tau / dur_ : 1.0;
        const double rho = 0.3 + 0.6 * (p0_ + (p1_ - p0_) * u), a = a0_ + (a1_ - a0_) * u;
        std::size_t i = 0;
        while (i + 1 < ps_.size() && tau >= ps_[i + 1].s0) ++i;
        double Phi = Phi_[i] + integral(i, tau);
        Phi -= std::floor(Phi);
        const double s = std::sin(2.0 * std::numbers::pi * Phi), c = std::cos(2.0 * std::numbers::pi * Phi);
        const double x = std::atan2(rho * s, 1.0 - rho * c) / rho * e * a;
        l = x * gl_; r = x * gr_;
    }
private:
    struct P { double s0 = 0, b0 = 0, b1 = 0, d0 = 0, d1 = 0, c0 = 0, c1 = 0, c2 = 0; };
    double integral(std::size_t i, double x) const {
        const P& q = ps_[i];
        const double a = q.s0;
        double out = q.b0 * (x - a) + q.b1 * (x * x - a * a) * 0.5;
        if (vib_) {
            auto G = [&](double s) {
                const double sn = std::sin(omega_ * s), cs = std::cos(omega_ * s), w = omega_;
                return -(q.c0 + q.c1 * s + q.c2 * s * s) * cs / w + (q.c1 + 2.0 * q.c2 * s) * sn / (w * w) + 2.0 * q.c2 * cs / (w * w * w);
            };
            out += G(x) - G(a);
        }
        return out;
    }
    std::vector<P> ps_;
    std::vector<double> Phi_;
    double dur_ = 0, att_ = 0, rel_ = 0, nivel_ = 1, p0_ = 0, p1_ = 0, a0_ = 0, a1_ = 0, gl_ = 0, gr_ = 0, nu_ = 0, omega_ = 0;
    bool vib_ = false;
};
}  // namespace

void viola_voces_rapidas(const Document& doc, VocesRapidas& out) {
    for (const NotaViola& n : doc.viola) out.push_back(std::make_unique<VozViolaR>(n));
}
}  // namespace nava::inst
