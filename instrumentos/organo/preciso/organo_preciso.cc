// The digital organ in double-double (docs/26, section "Organo"). Each stop is an infinite harmonic series written in closed form:
//   all harmonics (rho^(n-1)):  sqrt(1 - rho^2) sin(phi) / (1 - 2 rho cos(phi) + rho^2)
//   odd harmonics (stopped pipe): sqrt(1 - rho^2) (1 + rho) sin(phi) / (1 - 2 rho cos(2 phi) + rho^2)
// at frequency (8 / feet) * f, exact rational; the level of each stop goes linearly (in amplitude) from its first to its second value
// during the note; envelope and swell box are linear between exact rational corners. Nothing here knows a sample rate.
#include "instrumentos/organo/preciso/organo_preciso.hh"
#include "nava/fmath.hh"

#include <algorithm>
#include <cmath>

namespace nava::inst {

namespace {

Dd dd_rat(Rational r) { return Dd::from_int(r.num) / Dd::from_int(r.den); }
Dd nivel(bool sonido, double db) { return sonido ? dd_pow10_over20(db) : Dd(0.0); }

double rho_de(RegistroTipo t) {
    switch (t) {
        case RegistroTipo::Flauta: return 0.3;
        case RegistroTipo::Tapada: return 0.5;
        case RegistroTipo::Principal: return 0.6;
        case RegistroTipo::Lengueta: return 0.85;
    }
    return 0.6;
}

struct TramoE { Dd t0, t1, a0, a1; };   // absolute seconds, amplitudes

class VozOrgano final : public VozPrecisa {
public:
    VozOrgano(const NotaOrgano& n, const std::vector<TramoE>& caja, const std::vector<Rational>& esq_caja) : caja_(caja) {
        inicio = n.inicio;
        fin = n.inicio + n.duracion + n.liberacion;
        t0_ = dd_rat(n.inicio);
        dur_ = dd_rat(n.duracion);
        att_ = dd_rat(n.ataque);
        rel_ = dd_rat(n.liberacion);
        att_pos_ = n.ataque.num > 0;
        rel_pos_ = n.liberacion.num > 0;
        // level reached at the release: the attack may be longer than the note
        nivel_suelta_ = (att_pos_ && n.duracion < n.ataque) ? dur_ / att_ : Dd(1.0);
        const Dd g = dd_pow10_over20(n.volumen_db);
        const Dd cyc = (Dd(n.posicion) + Dd(1.0)) / Dd(8.0);
        gl_ = g * dd_cos2pi(cyc);
        gr_ = g * dd_sin2pi(cyc);
        double fmax = 0.0, rmax = 0.0;
        for (const Registro& r : n.registros) {
            Reg q;
            q.impares = r.tipo == RegistroTipo::Tapada;
            const double rho = r.brillo >= 0.0 ? r.brillo : rho_de(r.tipo);
            q.rho = Dd(rho);
            q.norma = dd_sqrt(Dd(1.0) - q.rho * q.rho);
            const Rational fm_r = n.frecuencia * Rational{8, 1} / r.pies;   // exact frequency of the stop
            q.f = dd_rat(fm_r);
            q.a0 = nivel(r.sonido0, r.db0);
            q.a1 = nivel(r.sonido1, r.db1);
            regs_.push_back(q);
            fmax = std::max(fmax, to_double(fm_r) * (q.impares ? 2.0 : 1.0));
            rmax = std::max(rmax, rho);
        }
        cond_ = 1.0 / ((1.0 - rmax) * (1.0 - rmax));
        // |d x / d phase| <= sum of n rho^(n-1) per stop = 1 / (1 - rho)^2 (times levels <= 1 and the gain)
        slope_ = (std::fabs(gl_.hi) + std::fabs(gr_.hi)) * static_cast<double>(regs_.size()) * cond_ * 6.2831853071795865 * fmax;
        for (const Rational& c : {n.inicio, n.inicio + std::min(n.ataque, n.duracion), n.inicio + n.duracion, fin}) esquinas.push_back(c);
        for (const Rational& c : esq_caja) if (inicio < c && c < fin) esquinas.push_back(c);
    }
    void valor(const Dd& tau, Dd& l, Dd& r, double& cond, double& err) const override {
        // envelope
        Dd e;
        if (tau < dur_) e = (att_pos_ && tau < att_) ? tau / att_ : Dd(1.0);
        else if (rel_pos_) {
            const Dd k = Dd(1.0) - (tau - dur_) / rel_;
            e = Dd(0.0) < k ? nivel_suelta_ * k : Dd(0.0);
        } else e = Dd(0.0);
        if (e.hi == 0.0 && e.lo == 0.0) { l = r = Dd(0.0); return; }
        // swell box at the absolute time
        const Dd t = t0_ + tau;
        // continuous everywhere (docs/26): the first level before the first stretch, the last after the last one, and a
        // straight line across each gap between stretches (the gaps are already stretches of caja_, see below)
        Dd caja(1.0);
        if (!caja_.empty()) {
            if (t < caja_.front().t0) caja = caja_.front().a0;
            else if (!(t < caja_.back().t1)) caja = caja_.back().a1;
            else {   // the stretches are sorted and disjoint: the last one starting at or before t is the only candidate
                auto it = std::upper_bound(caja_.begin(), caja_.end(), t, [](const Dd& x, const TramoE& c) { return x < c.t0; });
                const TramoE& c = *(it - 1);
                if (t < c.t1) caja = c.a0 + (c.a1 - c.a0) * ((t - c.t0) / (c.t1 - c.t0));
            }
        }
        const Dd u = tau < dur_ ? tau / dur_ : Dd(1.0);   // progress of the stop levels
        Dd x(0.0);
        for (const Reg& q : regs_) {
            const Dd a = q.a0 + (q.a1 - q.a0) * u;
            if (a.hi == 0.0 && a.lo == 0.0) continue;
            Dd s, c;
            dd_sincos2pi(q.f * tau, s, c);
            const Dd one(1.0), two(2.0);
            Dd k;
            if (q.impares) {
                const Dd c2 = c * c - s * s;
                k = q.norma * (one + q.rho) * s / (one - two * q.rho * c2 + q.rho * q.rho);
            } else {
                k = q.norma * s / (one - two * q.rho * c + q.rho * q.rho);
            }
            x = x + a * k;
        }
        x = x * e * caja;
        l = x * gl_;
        r = x * gr_;
        cond = std::max(cond, cond_);
        err += slope_ * std::fabs(tau.hi) * 1e-31;
    }
private:
    struct Reg { bool impares = false; Dd rho, norma, f, a0, a1; };
    std::vector<Reg> regs_;
    std::vector<TramoE> caja_;
    Dd t0_, dur_, att_, rel_, nivel_suelta_, gl_, gr_;
    bool att_pos_ = false, rel_pos_ = false;
    double cond_ = 1.0, slope_ = 0.0;
};

}  // namespace

void organo_voces_precisas(const Document& doc, VocesPrecisas& out) {
    std::vector<TramoExpresion> orden(doc.expresion.begin(), doc.expresion.end());
    std::sort(orden.begin(), orden.end(), [](const TramoExpresion& a, const TramoExpresion& b) { return a.inicio < b.inicio; });
    std::vector<TramoE> caja;
    std::vector<Rational> esq;
    for (std::size_t i = 0; i < orden.size(); ++i) {
        const TramoExpresion& t = orden[i];
        if (i > 0 && orden[i - 1].fin < t.inicio)   // a gap: a straight line from the last level to the next one
            caja.push_back({dd_rat(orden[i - 1].fin), dd_rat(t.inicio), nivel(orden[i - 1].sonido1, orden[i - 1].db1),
                            nivel(t.sonido0, t.db0)});
        caja.push_back({dd_rat(t.inicio), dd_rat(t.fin), nivel(t.sonido0, t.db0), nivel(t.sonido1, t.db1)});
        esq.push_back(t.inicio);
        esq.push_back(t.fin);
    }
    for (const NotaOrgano& n : doc.organo) out.push_back(std::make_unique<VozOrgano>(n, caja, esq));
}

}  // namespace nava::inst
