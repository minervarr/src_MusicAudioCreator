// The digital organ in double for the preview (docs/26): the same formulas as instrumentos/organo/preciso, evaluated in 53 bits.
#include "instrumentos/organo/sin_precision/organo_rapido.hh"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace nava::inst {
namespace {
double nivel_r(bool sonido, double db) { return sonido ? std::pow(10.0, db / 20.0) : 0.0; }
double rho_r(RegistroTipo t) {
    switch (t) {
        case RegistroTipo::Flauta: return 0.3;
        case RegistroTipo::Tapada: return 0.5;
        case RegistroTipo::Principal: return 0.6;
        case RegistroTipo::Lengueta: return 0.85;
    }
    return 0.6;
}
struct CajaR { double t0, t1, a0, a1; };

class VozOrganoR final : public VozRapida {
public:
    VozOrganoR(const NotaOrgano& n, const std::vector<CajaR>& caja) : caja_(caja) {
        inicio = n.inicio;
        fin = n.inicio + n.duracion + n.liberacion;
        t0_ = to_double(n.inicio); dur_ = to_double(n.duracion); att_ = to_double(n.ataque); rel_ = to_double(n.liberacion);
        nivel_ = (n.ataque.num > 0 && n.duracion < n.ataque) ? dur_ / att_ : 1.0;
        const double g = std::pow(10.0, n.volumen_db / 20.0), th = (n.posicion + 1.0) * std::numbers::pi / 4.0;
        gl_ = g * std::cos(th); gr_ = g * std::sin(th);
        for (const Registro& r : n.registros) {
            Reg q;
            q.impares = r.tipo == RegistroTipo::Tapada;
            q.rho = r.brillo >= 0.0 ? r.brillo : rho_r(r.tipo);
            q.norma = std::sqrt(1.0 - q.rho * q.rho);
            q.fnum = n.frecuencia.num * 8; q.fden = n.frecuencia.den;   // f * 8 / pies, kept as num/den for the phase
            q.pn = r.pies.num; q.pd = r.pies.den;
            q.f = to_double(n.frecuencia) * 8.0 * static_cast<double>(r.pies.den) / static_cast<double>(r.pies.num);
            q.a0 = nivel_r(r.sonido0, r.db0); q.a1 = nivel_r(r.sonido1, r.db1);
            regs_.push_back(q);
        }
    }
    void valor(double tau, double& l, double& r) const override {
        double e;
        if (tau < dur_) e = (att_ > 0.0 && tau < att_) ? tau / att_ : 1.0;
        else if (rel_ > 0.0) { const double k = 1.0 - (tau - dur_) / rel_; e = k > 0.0 ? nivel_ * k : 0.0; }
        else e = 0.0;
        if (e == 0.0) { l = r = 0.0; return; }
        const double t = t0_ + tau;
        double caja = 1.0;   // continuous: same rule as the precise path (first level before, last after, lines in the gaps)
        if (!caja_.empty()) {
            if (t < caja_.front().t0) caja = caja_.front().a0;
            else if (t >= caja_.back().t1) caja = caja_.back().a1;
            else {
                auto it = std::upper_bound(caja_.begin(), caja_.end(), t, [](double x, const CajaR& c) { return x < c.t0; });
                const CajaR& c = *(it - 1);
                if (t < c.t1) caja = c.a0 + (c.a1 - c.a0) * ((t - c.t0) / (c.t1 - c.t0));
            }
        }
        const double u = tau < dur_ ? tau / dur_ : 1.0;
        double x = 0.0;
        for (const Reg& q : regs_) {
            const double a = q.a0 + (q.a1 - q.a0) * u;
            if (a == 0.0) continue;
            double cyc = q.f * tau;
            cyc -= std::floor(cyc);
            const double s = std::sin(2.0 * std::numbers::pi * cyc), c = std::cos(2.0 * std::numbers::pi * cyc);
            const double k = q.impares ? q.norma * (1.0 + q.rho) * s / (1.0 - 2.0 * q.rho * (c * c - s * s) + q.rho * q.rho)
                                       : q.norma * s / (1.0 - 2.0 * q.rho * c + q.rho * q.rho);
            x += a * k;
        }
        x *= e * caja;
        l = x * gl_; r = x * gr_;
    }
private:
    struct Reg { bool impares = false; double rho = 0, norma = 0, f = 0, a0 = 0, a1 = 0; std::int64_t fnum = 0, fden = 1, pn = 1, pd = 1; };
    std::vector<Reg> regs_;
    std::vector<CajaR> caja_;
    double t0_ = 0, dur_ = 0, att_ = 0, rel_ = 0, nivel_ = 1, gl_ = 0, gr_ = 0;
};
}  // namespace

void organo_voces_rapidas(const Document& doc, VocesRapidas& out) {
    std::vector<TramoExpresion> orden(doc.expresion.begin(), doc.expresion.end());
    std::sort(orden.begin(), orden.end(), [](const TramoExpresion& a, const TramoExpresion& b) { return a.inicio < b.inicio; });
    std::vector<CajaR> caja;
    for (std::size_t i = 0; i < orden.size(); ++i) {
        const TramoExpresion& t = orden[i];
        if (i > 0 && orden[i - 1].fin < t.inicio)
            caja.push_back({to_double(orden[i - 1].fin), to_double(t.inicio), nivel_r(orden[i - 1].sonido1, orden[i - 1].db1),
                            nivel_r(t.sonido0, t.db0)});
        caja.push_back({to_double(t.inicio), to_double(t.fin), nivel_r(t.sonido0, t.db0), nivel_r(t.sonido1, t.db1)});
    }
    for (const NotaOrgano& n : doc.organo) out.push_back(std::make_unique<VozOrganoR>(n, caja));
}
}  // namespace nava::inst
