// The digital synthesizer in double for the preview (docs/28): the same formulas as instrumentos/sinte/preciso, in 53 bits.
#include "instrumentos/sinte/sin_precision/sinte_rapido.hh"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace nava::inst {
namespace {
struct CopiaR { double m = 1, o = 0, pos = 0, g = 1; OndaSinte onda = OndaSinte::Sierra; };

class VozSinteR final : public VozRapida {
public:
    VozSinteR(const NotaSinte& n, const CopiaR& k) : onda_(k.onda), m_(k.m), o_(k.o) {
        inicio = n.inicio;
        fin = n.inicio + n.duracion + n.liberacion;
        dur_ = to_double(n.duracion); att_ = to_double(n.ataque); dec_ = to_double(n.caida); rel_ = to_double(n.liberacion);
        S_ = n.sostenido;
        dec_pos_ = n.caida.num > 0;
        if (n.duracion < n.ataque) suelta_ = dur_ / att_;
        else if (dec_pos_ && n.duracion < n.ataque + n.caida) suelta_ = 1.0 - (1.0 - S_) * ((dur_ - att_) / dec_);
        else suelta_ = S_;
        b0_ = n.brillo0; b1_ = n.brillo1;
        Tb_ = n.brillo_tiempo.num > 0 ? to_double(n.brillo_tiempo) : dur_;
        d0_ = n.ancho0; d1_ = n.ancho1;
        const double th = (k.pos + 1.0) * std::numbers::pi / 4.0;
        gl_ = k.g * std::cos(th); gr_ = k.g * std::sin(th);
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
        if (tau < dur_) {
            if (tau < att_) e = tau / att_;
            else if (dec_pos_ && tau < att_ + dec_) e = 1.0 - (1.0 - S_) * ((tau - att_) / dec_);
            else e = S_;
        } else {
            const double k = 1.0 - (tau - dur_) / rel_;
            e = k > 0.0 ? suelta_ * k : 0.0;
        }
        if (e == 0.0) { l = r = 0.0; return; }
        std::size_t i = 0;
        while (i + 1 < ps_.size() && tau >= ps_[i + 1].s0) ++i;
        const double x = m_ * (Phi_[i] + integral(i, tau)) + o_;
        double w;
        if (onda_ == OndaSinte::Seno) {
            w = std::sin(2.0 * std::numbers::pi * (x - std::floor(x)));
        } else {
            const double rho = tau < Tb_ ? b0_ + (b1_ - b0_) * (tau / Tb_) : b1_;
            w = saw(x, rho);
            if (onda_ == OndaSinte::Pulso) {
                const double d = tau < dur_ ? d0_ + (d1_ - d0_) * (tau / dur_) : d1_;
                w = (w - saw(x - d, rho)) * 0.5;
            }
        }
        l = w * e * gl_; r = w * e * gr_;
    }
private:
    static double saw(double x, double rho) {
        const double fr = x - std::floor(x);
        const double s = std::sin(2.0 * std::numbers::pi * fr), c = std::cos(2.0 * std::numbers::pi * fr);
        if (rho == 0.0) return s;
        return std::atan2(rho * s, 1.0 - rho * c) / rho;
    }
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
    OndaSinte onda_;
    double m_ = 1, o_ = 0;
    std::vector<P> ps_;
    std::vector<double> Phi_;
    double dur_ = 0, att_ = 0, dec_ = 0, rel_ = 0, S_ = 1, suelta_ = 1, b0_ = 0, b1_ = 0, Tb_ = 1, d0_ = 0.5, d1_ = 0.5;
    double gl_ = 0, gr_ = 0, nu_ = 0, omega_ = 0;
    bool dec_pos_ = false, vib_ = false;
};
}  // namespace

void sinte_voces_rapidas(const Document& doc, VocesRapidas& out) {
    for (const NotaSinte& n : doc.sinte) {
        const int N = n.voces;
        const double g = std::pow(10.0, n.volumen_db / 20.0) / std::sqrt(static_cast<double>(N));
        for (int k = 0; k < N; ++k) {
            const double sp = N > 1 ? 2.0 * k / (N - 1) - 1.0 : 0.0;
            CopiaR c;
            c.m = N > 1 ? std::exp2(n.desafinar * sp / 1200.0) : 1.0;
            c.o = static_cast<double>(k) / N;
            c.pos = std::clamp(n.posicion + n.abrir * sp, -1.0, 1.0);
            c.g = g;
            c.onda = n.onda;
            out.push_back(std::make_unique<VozSinteR>(n, c));
        }
        if (n.sub) {
            CopiaR c;
            c.m = 0.5; c.o = 0.0; c.pos = n.posicion; c.g = std::pow(10.0, (n.volumen_db + n.sub_db) / 20.0);
            c.onda = OndaSinte::Seno;
            out.push_back(std::make_unique<VozSinteR>(n, c));
        }
    }
}
}  // namespace nava::inst
