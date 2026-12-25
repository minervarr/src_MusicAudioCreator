// Continuous synthesis blocks in double-double (docs/20, "doble-doble"): the SAME definition as SynthTone::osc at kernel 0,
// evaluated with ~1e-32 error, for PCM wider than 53 bits (author's msgs 75, 76, 78: no ceiling on precision, only time).
//
// Differences from the 53-bit version that matter for the DEFINITION (not for the result, which agrees to its tolerance):
//  - the phase of a pitch-modulated tone is the exact integral of the instantaneous frequency, solved on panels of an own
//    time grid by Chebyshev interpolation of the integrand; every panel is checked at test points and split until the
//    interpolation error is below kTol. (The 53-bit version uses a cubic Hermite grid with error ~1e-12.)
//  - the phase offsets of the unison copies are frac(c (sqrt(5) - 1) / 2), the exact golden fraction (the 53-bit version
//    types it with 16 digits; the difference, 5e-17 cycles per copy, is below that version's own tolerance).
//  - the detune of each copy is the exact rational -d + 2 d c / (U - 1) cents.
// Nothing here rounds to 53 bits: times are exact rationals converted once, the constants come from precision.hh.
#include "synthesis.hh"
#include "nava/fmath.hh"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "detail.hh"

namespace nava::detail {
namespace {

constexpr int kN = 24;          // Chebyshev nodes (degree kN - 1) per panel
constexpr double kTol = 3e-30;  // declared: error of the interpolated integrand on a panel (absolute; the integrand is ~1)

struct ChebTables {
    Dd node_u[kN];              // u_j = cos(pi (j + 1/2) / N)
    Dd cosm[kN][kN];            // T_m(u_j) = cos(pi m (j + 1/2) / N)
    Dd ap[kN + 1], am[kN + 1];  // 1 / (2 (m + 1)), 1 / (2 (m - 1)): the antiderivative of T_m
    Dd two_over_n;
};
const ChebTables& cheb() {
    static const ChebTables t = [] {
        ChebTables c;
        for (int j = 0; j < kN; ++j) {
            c.node_u[j] = dd_cos2pi(Dd::from_int(2 * j + 1) / Dd::from_int(4 * kN));
            for (int m = 0; m < kN; ++m) {
                const std::int64_t num = (static_cast<std::int64_t>(m) * (2 * j + 1)) % (4 * kN);
                c.cosm[j][m] = dd_cos2pi(Dd::from_int(num) / Dd::from_int(4 * kN));
            }
        }
        for (int m = 0; m <= kN; ++m) {
            c.ap[m] = Dd(1.0) / Dd::from_int(2 * (m + 1));
            c.am[m] = m >= 2 ? Dd(1.0) / Dd::from_int(2 * (m - 1)) : Dd(0.0);
        }
        c.two_over_n = Dd(2.0) / Dd::from_int(kN);
        return c;
    }();
    return t;
}

struct CD { Dd re, im; };
inline CD cmul(const CD& a, const CD& b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }

Dd lfo_value_dd(LfoShape s, Dd phase) {
    if (s == LfoShape::Sine) return dd_sin2pi(phase);
    const Dd p = phase - dd_floor(phase);
    switch (s) {
        case LfoShape::Triangle: { Dd d = p - Dd(0.5); if (d < Dd(0.0)) d = -d; return Dd(4.0) * d - Dd(1.0); }
        case LfoShape::Square: return p < Dd(0.5) ? Dd(1.0) : Dd(-1.0);
        case LfoShape::Saw: return Dd(2.0) * p - Dd(1.0);
        default: return Dd(0.0);
    }
}

// sum c_m T_m(u)
Dd cheb_series(const Dd* c, Dd u) {
    Dd t0(1.0), t1 = u, s = c[0] + c[1] * u;
    for (int m = 2; m < kN; ++m) {
        const Dd t2 = Dd(2.0) * u * t1 - t0;
        s = s + c[m] * t2;
        t0 = t1; t1 = t2;
    }
    return s;
}

// F(u) = sum c_m A_m(u), A_m the antiderivative of T_m (A_0 = T_1, A_1 = T_2 / 4, A_m = (T_{m+1} / (m + 1) - T_{m-1} / (m - 1)) / 2)
Dd cheb_primitive(const Dd* c, Dd u) {
    const ChebTables& ct = cheb();
    Dd T[kN + 1];
    T[0] = Dd(1.0); T[1] = u;
    for (int k = 1; k < kN; ++k) T[k + 1] = Dd(2.0) * u * T[k] - T[k - 1];
    Dd s = c[0] * T[1] + c[1] * T[2] * Dd(0.25);
    for (int m = 2; m < kN; ++m) s = s + c[m] * (T[m + 1] * ct.ap[m] - T[m - 1] * ct.am[m]);
    return s;
}

struct Panel {
    Dd x0, x1;      // time span (s, relative to the tone start)
    Dd c[kN];       // Chebyshev coefficients of the integrand 2^(P(x)/1200) in u in [-1, 1]
    Dd base;        // integral from 0 to x0
    Dd k0;          // primitive at u = -1
};
}  // namespace

struct SynthTone::DdTables {
    Dd f0, gain0, norm, c2_pi, c8_pi2, two_pi, kappa, ln10_20, pan_l, pan_r, end;
    std::vector<Dd> ratio, off;   // per unison copy: 2^(cents / 1200) and the phase offset (cycles)
    std::vector<Panel> panels;
    std::vector<double> starts;   // panels[i].x0.hi, for the search
};

Dd SynthTone::mod_sum_dd(Dest d, Dd tau) const {
    Dd v(0.0);
    for (const Modulator& m : s_.mods) {
        if (m.dest != d) continue;
        const Dd lv = m.is_lfo ? lfo_value_dd(m.shape, Dd(m.frequency) * tau)
                               : envelope_level_dd(m.env, tau, dd_from_rational(tone_.duration));
        v = v + Dd(m.depth) * lv;
    }
    return v;
}

const SynthTone::DdTables& SynthTone::dd_tables() const {
    std::call_once(dd_once_, [this] {
        auto T = std::make_shared<DdTables>();
        const Dd one(1.0);
        T->f0 = dd_from_rational(tone_.frequency);
        T->gain0 = dd_pow10_over20(tone_.volume_db);
        T->two_pi = Dd(2.0) * dd_pi();
        T->c2_pi = Dd(2.0) / dd_pi();
        T->c8_pi2 = Dd(8.0) / (dd_pi() * dd_pi());
        T->kappa = dd_ln2() / Dd(1200.0);
        T->ln10_20 = dd_ln10() / Dd(20.0);
        const Dd cyc = (Dd(tone_.position) + one) / Dd(8.0);
        T->pan_l = dd_cos2pi(cyc); T->pan_r = dd_sin2pi(cyc);
        const Dd dur = dd_from_rational(tone_.duration);
        T->end = dur + dd_from_rational(tone_.envelope.release);
        const int U = std::max(1, s_.unison);
        T->norm = one / dd_sqrt(Dd::from_int(U));
        const Dd golden = (dd_sqrt(Dd(5.0)) - one) * Dd(0.5);   // exact golden fraction, 0.6180339887498948482...
        for (int c = 0; c < U; ++c) {
            const Dd cents = U == 1 ? Dd(0.0) : Dd(-s_.detune_cents) + Dd(2.0 * s_.detune_cents) * Dd::from_int(c) / Dd::from_int(U - 1);
            T->ratio.push_back(dd_exp2(cents / Dd(1200.0)));
            const Dd x = c == 0 ? Dd(0.0) : Dd::from_int(c) * golden;
            T->off.push_back(x - dd_floor(x));
        }
        if (has_pitch_) {
            // breakpoints where a pitch modulator is not smooth, exactly; between them panels no longer than half an LFO period
            std::vector<Dd> cuts{Dd(0.0), T->end};
            double hmax = 0.5;
            for (const Modulator& m : s_.mods) {
                if (m.dest != Dest::Pitch) continue;
                if (m.is_lfo) {
                    if (m.frequency > 0) hmax = std::min(hmax, 0.5 / m.frequency);
                    if (m.shape != LfoShape::Sine && m.frequency > 0) {
                        const Dd half = Dd(0.5) / Dd(m.frequency);
                        for (std::int64_t k = 1; Dd::from_int(k) * half < T->end; ++k) cuts.push_back(Dd::from_int(k) * half);
                    }
                } else {
                    const Dd a = dd_from_rational(m.env.attack), d = dd_from_rational(m.env.decay);
                    auto mn = [](Dd x, Dd y) { return x < y ? x : y; };
                    for (const Dd& x : {mn(a, dur), mn(a + d, dur), dur}) cuts.push_back(x);
                }
            }
            std::sort(cuts.begin(), cuts.end(), [](const Dd& x, const Dd& y) { return x < y; });
            const ChebTables& ct = cheb();
            auto g = [&](Dd x) { return dd_exp(T->kappa * mod_sum_dd(Dest::Pitch, x)); };
            // one panel on [a, b]; returns false if the interpolation is not within tolerance
            auto fit = [&](Dd a, Dd b, Panel& p) {
                p.x0 = a; p.x1 = b;
                const Dd mid = (a + b) * Dd(0.5), hw = (b - a) * Dd(0.5);
                Dd gv[kN];
                for (int j = 0; j < kN; ++j) gv[j] = g(mid + hw * ct.node_u[j]);
                for (int m = 0; m < kN; ++m) {
                    Dd s(0.0);
                    for (int j = 0; j < kN; ++j) s = s + gv[j] * ct.cosm[j][m];
                    p.c[m] = s * ct.two_over_n;
                }
                p.c[0] = p.c[0] * Dd(0.5);
                for (double ut : {0.999, -0.999, 0.01, 0.37}) {
                    const Dd u(ut);
                    const double err = std::fabs((cheb_series(p.c, u) - g(mid + hw * u)).to_double());
                    if (err > kTol) return false;
                }
                return true;
            };
            std::vector<Panel> out;
            auto build = [&](auto&& self, Dd a, Dd b, int depth) -> void {
                Panel p;
                if (fit(a, b, p)) { out.push_back(p); return; }
                if (depth >= 40) throw std::runtime_error("SynthTone: la integral de la altura no converge a 3e-30");
                const Dd m = (a + b) * Dd(0.5);
                self(self, a, m, depth + 1);
                self(self, m, b, depth + 1);
            };
            for (std::size_t i = 0; i + 1 < cuts.size(); ++i) {
                if (!(cuts[i] < cuts[i + 1])) continue;
                const Dd len = cuts[i + 1] - cuts[i];
                const std::int64_t nsub = std::max<std::int64_t>(1, static_cast<std::int64_t>(std::ceil(len.hi / hmax)));
                for (std::int64_t k = 0; k < nsub; ++k) {
                    const Dd a = cuts[i] + len * Dd::from_int(k) / Dd::from_int(nsub);
                    const Dd b = k + 1 == nsub ? cuts[i + 1] : cuts[i] + len * Dd::from_int(k + 1) / Dd::from_int(nsub);
                    build(build, a, b, 0);
                }
            }
            Dd acc(0.0);
            for (Panel& p : out) {
                p.k0 = cheb_primitive(p.c, Dd(-1.0));
                p.base = acc;
                acc = acc + (p.x1 - p.x0) * Dd(0.5) * (cheb_primitive(p.c, Dd(1.0)) - p.k0);
                T->starts.push_back(p.x0.hi);
            }
            T->panels = std::move(out);
        }
        dd_ = T;
    });
    return *dd_;
}

std::size_t SynthTone::dd_panels() const { return dd_tables().panels.size(); }

Dd SynthTone::phase_cycles_dd(Dd tau) const {
    const DdTables& T = dd_tables();
    if (!has_pitch_) return T.f0 * tau;
    std::size_t i = static_cast<std::size_t>(std::upper_bound(T.starts.begin(), T.starts.end(), tau.hi) - T.starts.begin());
    i = i == 0 ? 0 : i - 1;
    const Panel& p = T.panels[i];
    const Dd hw = (p.x1 - p.x0) * Dd(0.5), mid = (p.x0 + p.x1) * Dd(0.5);
    const Dd u = (tau - mid) / hw;
    return T.f0 * (p.base + hw * (cheb_primitive(p.c, u) - p.k0));
}

Dd SynthTone::gain_dd(Dd tau) const {
    const DdTables& T = dd_tables();
    if (!has_vol_) return T.gain0;
    return T.gain0 * dd_exp(mod_sum_dd(Dest::Volume, tau) * T.ln10_20);
}

void SynthTone::pan_dd(Dd tau, Dd& gl, Dd& gr) const {
    const DdTables& T = dd_tables();
    if (!has_pan_) { gl = T.pan_l; gr = T.pan_r; return; }
    Dd pos = Dd(tone_.position) + mod_sum_dd(Dest::Position, tau);
    if (pos < Dd(-1.0)) pos = Dd(-1.0); else if (Dd(1.0) < pos) pos = Dd(1.0);
    const Dd cyc = (pos + Dd(1.0)) / Dd(8.0);
    dd_sincos2pi(cyc, gr, gl);
}

Dd SynthTone::value_dd(Dd tau, double band_hz, Dd e) const {
    const DdTables& T = dd_tables();
    const Dd one(1.0), zero(0.0);
    Dd pr = one;
    if (has_pitch_) pr = dd_exp2(mod_sum_dd(Dest::Pitch, tau) / Dd(1200.0));
    Dd fc(s_.cutoff_hz);
    if (has_cut_) fc = fc * dd_exp2(mod_sum_dd(Dest::Cutoff, tau));
    if (fc < Dd(5.0)) fc = Dd(5.0); else if (Dd(1e9) < fc) fc = Dd(1e9);
    const Dd w0 = T.two_pi * fc, q(std::max(s_.resonance, 0.5));
    const Dd w02 = w0 * w0, w0q = w0 / q;
    Dd width(s_.width);
    if (has_width_) {
        width = Dd(s_.width) + mod_sum_dd(Dest::Width, tau);
        if (width < Dd(0.05)) width = Dd(0.05); else if (Dd(0.95) < width) width = Dd(0.95);
    }
    const Dd phase0 = phase_cycles_dd(tau);
    const int U = std::max(1, s_.unison);
    const bool filt = s_.filter != FilterKind::None;

    // H(i w; fc, Q) times the weight e, as (re, im). The same second-order responses as the 53-bit version.
    auto coef = [&](Dd w) -> CD {
        if (!filt) return {e, zero};
        const Dd dr = w02 - w * w, di = w * w0q;
        const Dd inv = one / (dr * dr + di * di);
        CD h;
        switch (s_.filter) {
            case FilterKind::LowPass: h = {w02 * dr * inv, -(w02 * di) * inv}; break;
            case FilterKind::HighPass: { const Dd m = -(w * w); h = {m * dr * inv, -(m * di) * inv}; break; }
            case FilterKind::BandPass: { const Dd b = w * w0q; h = {b * di * inv, b * dr * inv}; break; }
            default: h = {one, zero};
        }
        return {h.re * e, h.im * e};
    };

    Dd total(0.0);
    for (int c = 0; c < U; ++c) {
        const Dd cyc = T.ratio[c] * phase0 + T.off[c];
        const Dd ph = cyc - dd_floor(cyc);
        const Dd fi = T.f0 * T.ratio[c] * pr;   // instantaneous fundamental of this copy
        double nmax = std::floor((band_hz - 1e-9) / fi.hi);
        if (s_.wave == Wave::Sine) nmax = std::min(nmax, 1.0);
        const long nmx = static_cast<long>(std::clamp(nmax, 0.0, 4.0e6));
        CD z1, z, wd, wz;
        dd_sincos2pi(ph, z1.im, z1.re);
        z = z1;
        if (s_.wave == Wave::Square) { dd_sincos2pi(width, wd.im, wd.re); wz = wd; }
        const Dd wi = T.two_pi * fi;
        Dd part(0.0);
        for (long n = 1; n <= nmx; ++n) {
            const Dd dn(static_cast<double>(n));
            if ((n & 63) == 0) {  // re-seed the recurrences: the error stays at ~1e-32 times 64 for any number of harmonics
                Dd x = dn * ph; x = x - dd_floor(x);
                dd_sincos2pi(x, z.im, z.re);
                if (s_.wave == Wave::Square) { Dd y = dn * width; y = y - dd_floor(y); dd_sincos2pi(y, wz.im, wz.re); }
            }
            Dd A(0.0), B(0.0);
            bool any = true;
            switch (s_.wave) {
                case Wave::Sine: B = one; break;
                case Wave::Saw: B = -(T.c2_pi / dn); break;
                case Wave::Square: { const Dd k = T.c2_pi / dn; A = k * wz.im; B = k * (one - wz.re); break; }
                case Wave::Triangle:
                    if (n & 1) A = T.c8_pi2 / (dn * dn); else any = false;
                    break;
            }
            if (any) {
                const CD ce = coef(wi * dn);
                const Dd tr = B * ce.re - A * ce.im, ti = B * ce.im + A * ce.re;   // (B + iA) * ce
                part = part + tr * z.im + ti * z.re;                               // Im[(B + iA) ce z]
            }
            z = cmul(z, z1);
            if (s_.wave == Wave::Square) wz = cmul(wz, wd);
        }
        if (s_.wave == Wave::Square) part = part + (Dd(2.0) * width - one) * coef(zero).re;  // constant term 2d - 1
        total = total + part * T.norm;
    }
    if (s_.sub > 0.0) {
        const Dd fsub = Dd(0.5) * T.f0 * pr;
        if (fsub.hi < band_hz) {
            const Dd cyc = Dd(0.5) * phase0;
            const Dd ph = cyc - dd_floor(cyc);
            Dd sn, cs; dd_sincos2pi(ph, sn, cs);
            const CD ce = coef(T.two_pi * fsub);
            total = total + Dd(s_.sub) * (ce.re * sn + ce.im * cs);
        }
    }
    return total;
}



// =====================================================================================================================================
// The COMPLETE function (docs/21, point 1): every harmonic, no band, in double-double, by closed form.
//
// For one unison copy at an instant tau the series  sum_{n>=1} Im[(B_n + i A_n) H(i n w) e^{i 2 pi n phi}]  (+ the constant term) is the
// periodic steady state of the filter H driven by the wave as drawn (the same series without H):
//   saw       u(psi) = 2 psi - 1                       (B_n = -2 / (pi n))
//   square    u(psi) = +1 for psi < d, -1 otherwise    (A_n, B_n of the width d, constant term 2d - 1)
//   triangle  u(psi) = 1 - 4 psi on [0, 1/2], 4 psi - 3 on [1/2, 1)   (A_n = 8 / (pi^2 n^2), odd n)
// with psi the phase in cycles. H(s) = N(s) / ((s - p1)(s - p2)) is split in partial fractions; the steady state of 1 / (s - p) for a
// period T = 1 / f is  int_0^inf e^{p t'} u(t - t') dt' = (1/f) S0 / (1 - e^a),  a = p / f,  S0 = int_0^1 e^{a s} u(phi - s) ds,
// and for a double pole (resonance exactly 0.5)  int_0^inf t' e^{p t'} u(t - t') dt' = (1/f^2) (S1 / (1 - e^a) + S0 e^a / (1 - e^a)^2),
// S1 = int_0^1 s e^{a s} u(phi - s) ds. u is a polynomial on each piece between the wave's corners, so S0 and S1 are exact
// (antiderivative e^{a s} sum_k (-1)^k P^(k)(s) / a^(k+1)). Checked against an independent oracle (tools/oraculo_referencia.py).
// =====================================================================================================================================
namespace {
struct Cz { Dd re, im; };
inline Cz operator+(const Cz& a, const Cz& b) { return {a.re + b.re, a.im + b.im}; }
inline Cz operator-(const Cz& a, const Cz& b) { return {a.re - b.re, a.im - b.im}; }
inline Cz operator*(const Cz& a, const Cz& b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
inline Cz cscale(const Cz& a, const Dd& s) { return {a.re * s, a.im * s}; }
inline Cz cdiv(const Cz& a, const Cz& b) {
    const Dd n = b.re * b.re + b.im * b.im;
    return {(a.re * b.re + a.im * b.im) / n, (a.im * b.re - a.re * b.im) / n};
}
inline Dd dabs(const Dd& x) { return x.hi < 0.0 ? -x : x; }
Cz cexp(const Cz& a, const Dd& two_pi) {
    const Dd m = dd_exp(a.re);
    Dd s, c;
    dd_sincos2pi(a.im / two_pi, s, c);
    return {m * c, m * s};
}

// the wave as drawn, at phase psi in [0, 1)
Dd wave_value(Wave w, const Dd& psi, const Dd& d) {
    switch (w) {
        case Wave::Saw: return Dd(2.0) * psi - Dd(1.0);
        case Wave::Square: return psi < d ? Dd(1.0) : Dd(-1.0);
        case Wave::Triangle: return psi < Dd(0.5) ? Dd(1.0) - Dd(4.0) * psi : Dd(4.0) * psi - Dd(3.0);
        default: return Dd(0.0);
    }
}

// antiderivative of s^pw (c0 + c1 s) e^{a s} at s, given e^{a s} and 1/a
Cz prim(const Dd& c0, const Dd& c1, int pw, const Dd& s, const Cz& eas, const Cz& inva) {
    Dd p0, p1, p2(0.0);
    if (pw == 0) { p0 = c0 + c1 * s; p1 = c1; }
    else { p0 = s * (c0 + c1 * s); p1 = c0 + Dd(2.0) * c1 * s; p2 = Dd(2.0) * c1; }
    const Cz i2 = inva * inva, i3 = i2 * inva;
    return eas * (cscale(inva, p0) - cscale(i2, p1) + cscale(i3, p2));
}

// S0 (and S1 if want1) of the wave at phase phi in [0, 1) for exponent a; E = e^a on return
void wave_integrals(Wave w, const Dd& phi, const Dd& d, const Cz& a, const Dd& two_pi, bool want1, Cz& S0, Cz& S1, Cz& E) {
    const Dd zero(0.0), one(1.0);
    Dd knots[2];
    int nk = 0;
    knots[nk++] = zero;
    if (w == Wave::Square) knots[nk++] = d;
    else if (w == Wave::Triangle) knots[nk++] = Dd(0.5);
    Dd sg[4];
    int ns = 0;
    sg[ns++] = zero;
    for (int i = 0; i < nk; ++i) {
        Dd s = phi - knots[i];
        if (s < zero) s = s + one;
        if (zero < s && s < one) sg[ns++] = s;
    }
    sg[ns++] = one;
    for (int i = 1; i < ns && i < 4; ++i)          // at most 4 entries: insertion sort
        for (int j = i; j > 0 && sg[j] < sg[j - 1]; --j) std::swap(sg[j], sg[j - 1]);
    E = cexp(a, two_pi);
    const Cz inva = cdiv({one, zero}, a);
    S0 = {zero, zero};
    S1 = {zero, zero};
    Cz ea{one, zero};
    for (int i = 0; i + 1 < ns; ++i) {
        const Dd sa = sg[i], sb = sg[i + 1];
        if (!(sa < sb)) continue;
        const Cz eb = (i + 2 == ns) ? E : cexp({a.re * sb, a.im * sb}, two_pi);
        const Dd mid = (sa + sb) * Dd(0.5);
        Dd psi = phi - mid;
        psi = psi - dd_floor(psi);
        const Dd base = psi + mid;                  // psi(s) = base - s on this piece (base = phi + an integer)
        Dd c0, c1;
        switch (w) {
            case Wave::Saw: c0 = Dd(2.0) * base - one; c1 = Dd(-2.0); break;
            case Wave::Square: c0 = psi < d ? one : Dd(-1.0); c1 = zero; break;
            case Wave::Triangle:
                if (psi < Dd(0.5)) { c0 = one - Dd(4.0) * base; c1 = Dd(4.0); }
                else { c0 = Dd(4.0) * base - Dd(3.0); c1 = Dd(-4.0); }
                break;
            default: c0 = zero; c1 = zero;
        }
        S0 = S0 + prim(c0, c1, 0, sb, eb, inva) - prim(c0, c1, 0, sa, ea, inva);
        if (want1) S1 = S1 + prim(c0, c1, 1, sb, eb, inva) - prim(c0, c1, 1, sa, ea, inva);
        ea = eb;
    }
}
}  // namespace

Dd SynthTone::complete_dd(Dd tau, Dd e, double* cond, double* phase_err) const {
    const DdTables& T = dd_tables();
    const Dd one(1.0), zero(0.0);
    Dd pr = one;
    if (has_pitch_) pr = dd_exp2(mod_sum_dd(Dest::Pitch, tau) / Dd(1200.0));
    Dd fc(s_.cutoff_hz);
    if (has_cut_) fc = fc * dd_exp2(mod_sum_dd(Dest::Cutoff, tau));
    if (fc < Dd(5.0)) fc = Dd(5.0); else if (Dd(1e9) < fc) fc = Dd(1e9);
    const Dd w0 = T.two_pi * fc, q(std::max(s_.resonance, 0.5));
    Dd width(s_.width);
    if (has_width_) {
        width = Dd(s_.width) + mod_sum_dd(Dest::Width, tau);
        if (width < Dd(0.05)) width = Dd(0.05); else if (Dd(0.95) < width) width = Dd(0.95);
    }
    const Dd phase0 = phase_cycles_dd(tau);
    const int U = std::max(1, s_.unison);
    const FilterKind fk = s_.filter;
    double cnd = 1.0, perr = 0.0;
    // the phase is known to ~3e-30 cycles (pitch integral) plus a few units of double-double of its size
    auto phase_unc = [](const Dd& cyc) { return 3e-30 + std::fabs(cyc.hi) * 2.5e-31; };
    const double qd = q.hi, w0d = w0.hi;

    // H(i w) for the sine and the sub-oscillator (a single harmonic: no series)
    auto H = [&](const Dd& w) -> Cz {
        if (fk == FilterKind::None) return {one, zero};
        const Cz den{w0 * w0 - w * w, w * w0 / q};
        switch (fk) {
            case FilterKind::LowPass: return cdiv({w0 * w0, zero}, den);
            case FilterKind::HighPass: return cdiv({-(w * w), zero}, den);
            case FilterKind::BandPass: return cdiv({zero, w * w0 / q}, den);
            default: return {one, zero};
        }
    };
    // poles and residues of the second-order section
    const bool dbl = fk != FilterKind::None && !(Dd(0.5) < q);
    Cz p1{zero, zero}, r1{zero, zero};
    if (fk != FilterKind::None && !dbl) {
        const Dd sq = dd_sqrt(one - one / (Dd(4.0) * q * q));
        p1 = {-(w0 / (Dd(2.0) * q)), w0 * sq};
        const Cz diff{zero, Dd(2.0) * w0 * sq};                 // p1 - p2 (p2 = conj p1)
        switch (fk) {
            case FilterKind::LowPass: r1 = cdiv({w0 * w0, zero}, diff); break;
            case FilterKind::HighPass: r1 = cdiv(p1 * p1, diff); break;
            case FilterKind::BandPass: r1 = cdiv(cscale(p1, w0 / q), diff); break;
            default: break;
        }
        cnd = std::max(cnd, 1.0 / std::max(sq.hi, 1e-300));     // residues grow as the poles meet
    }

    Dd total(0.0);
    for (int c = 0; c < U; ++c) {
        const Dd cyc = T.ratio[c] * phase0 + T.off[c];
        const Dd phi = cyc - dd_floor(cyc);
        const Dd fi = T.f0 * T.ratio[c] * pr;
        {
            // |dy/dphase|: the wave's slope (saw 2, triangle 4) plus its jumps seen through the filter, bounded generously
            const double fid = fi.hi;
            double sens = s_.wave == Wave::Sine ? 6.3 * (1.0 + 2.0 * qd) : 8.0;
            if (fk != FilterKind::None) sens *= (1.0 + 2.0 * qd) * (1.0 + w0d / fid);
            else if (s_.wave == Wave::Square || s_.wave == Wave::Saw) sens = 8.0;
            perr += T.norm.hi * sens * phase_unc(cyc);
        }
        Dd y;
        if (s_.wave == Wave::Sine) {
            Dd sn, cs; dd_sincos2pi(phi, sn, cs);
            const Cz h = H(T.two_pi * fi);
            y = h.re * sn + h.im * cs;
        } else if (fk == FilterKind::None) {
            y = wave_value(s_.wave, phi, width);
        } else {
            const Dd inv_f = one / fi;
            if (!dbl) {
                const Cz a = cscale(p1, inv_f);
                Cz S0, S1, E;
                wave_integrals(s_.wave, phi, width, a, T.two_pi, false, S0, S1, E);
                const Cz R1 = cscale(cdiv(S0, Cz{one, zero} - E), inv_f);
                y = Dd(2.0) * (r1 * R1).re;
                if (fk == FilterKind::HighPass) y = y + wave_value(s_.wave, phi, width);
                const double am = std::sqrt(a.re.hi * a.re.hi + a.im.hi * a.im.hi);
                cnd = std::max(cnd, fm::pow(1.0 / std::min(am, 1.0), 3.0));
            } else {
                const Dd p = -w0;
                const Cz a{p * inv_f, zero};
                Cz S0, S1, E;
                wave_integrals(s_.wave, phi, width, a, T.two_pi, true, S0, S1, E);
                const Cz omE = Cz{one, zero} - E;
                const Dd R1 = cdiv(S0, omE).re * inv_f;
                const Dd K = (cdiv(S1, omE).re + cdiv(S0 * E, omE * omE).re) * inv_f * inv_f;
                switch (fk) {
                    case FilterKind::LowPass: y = w0 * w0 * K; break;
                    case FilterKind::HighPass: y = wave_value(s_.wave, phi, width) + Dd(2.0) * p * R1 + p * p * K; break;
                    case FilterKind::BandPass: y = (w0 / q) * (R1 + p * K); break;
                    default: y = zero;
                }
                const double am = std::fabs(a.re.hi);
                cnd = std::max(cnd, fm::pow(1.0 / std::min(am, 1.0), 4.0));
            }
        }
        total = total + y * T.norm;
    }
    if (s_.sub > 0.0) {
        const Dd fsub = Dd(0.5) * T.f0 * pr;
        const Dd cyc = Dd(0.5) * phase0;
        const Dd ph = cyc - dd_floor(cyc);
        Dd sn, cs; dd_sincos2pi(ph, sn, cs);
        const Cz h = H(T.two_pi * fsub);
        total = total + Dd(s_.sub) * (h.re * sn + h.im * cs);
        perr += s_.sub * 6.3 * (1.0 + 2.0 * qd) * phase_unc(cyc);
    }
    if (cond) *cond = cnd;
    if (phase_err) *phase_err = perr * std::fabs(e.hi);
    return total * e;
}

const std::vector<Dd>& SynthTone::specials_dd() const {
    std::call_once(specials_once_, [this] {
        const Dd dur = dd_from_rational(tone_.duration);
        const Dd end = dur + dd_from_rational(tone_.envelope.release);
        std::vector<Dd> v;
        for (const Modulator& m : s_.mods) {
            if (m.is_lfo) {
                if (m.shape == LfoShape::Sine || !(m.frequency > 0)) continue;
                const Dd half = Dd(0.5) / Dd(m.frequency);
                for (std::int64_t k = 1; Dd::from_int(k) * half < end; ++k) v.push_back(Dd::from_int(k) * half);
            } else {
                const Dd a = dd_from_rational(m.env.attack), d = dd_from_rational(m.env.decay), r = dd_from_rational(m.env.release);
                auto mn = [](const Dd& x, const Dd& y) { return x < y ? x : y; };
                for (const Dd& x : {mn(a, dur), mn(a + d, dur), dur, dur + r}) v.push_back(x);
            }
        }
        std::sort(v.begin(), v.end(), [](const Dd& x, const Dd& y) { return x < y; });
        specials_dd_ = std::move(v);
    });
    return specials_dd_;
}

double SynthTone::jump_size() const {
    const bool jumps = s_.wave == Wave::Saw || s_.wave == Wave::Square;
    const bool passes = s_.filter == FilterKind::None || s_.filter == FilterKind::HighPass;
    return jumps && passes ? 2.0 / std::sqrt(static_cast<double>(std::max(1, s_.unison))) : 0.0;
}

void SynthTone::wave_breaks_dd(Dd base, Dd inv_fs, Dd th0, Dd th1, std::vector<Dd>& out, std::vector<double>* unc) const {
    if (s_.wave == Wave::Sine) return;
    const DdTables& T = dd_tables();
    const int U = std::max(1, s_.unison);
    auto tau_of = [&](const Dd& th) { return base + th * inv_fs; };
    auto width_at = [&](const Dd& tau) {
        if (!has_width_) return Dd(s_.width);
        Dd w = Dd(s_.width) + mod_sum_dd(Dest::Width, tau);
        if (w < Dd(0.05)) w = Dd(0.05); else if (Dd(0.95) < w) w = Dd(0.95);
        return w;
    };
    // knot families of the wave: 0 for all; d (square) or 1/2 (triangle)
    const int fams = s_.wave == Wave::Saw ? 1 : 2;
    for (int c = 0; c < U; ++c) {
        auto Phi = [&](const Dd& th) { return T.ratio[c] * phase_cycles_dd(tau_of(th)) + T.off[c]; };
        for (int fam = 0; fam < fams; ++fam) {
            auto g = [&](const Dd& th) {
                Dd v = Phi(th);
                if (fam == 1) v = v - (s_.wave == Wave::Square ? width_at(tau_of(th)) : Dd(0.5));
                return v;
            };
            const Dd g0 = g(th0), g1 = g(th1);
            const Dd j0 = dd_floor(g0) + Dd(1.0), j1 = dd_floor(g1);
            for (Dd j = j0; !(j1 < j); j = j + Dd(1.0)) {
                // root of g(th) = j in (th0, th1]: g is increasing (the phase runs much faster than any width modulator)
                Dd lo = th0, hi = th1, glo = g0 - j, ghi = g1 - j;
                Dd th = lo + (hi - lo) * (-glo) / (ghi - glo);
                for (int it = 0; it < 200; ++it) {
                    const Dd gv = g(th) - j;
                    if (gv.hi == 0.0 && gv.lo == 0.0) break;
                    if (gv < Dd(0.0)) { lo = th; glo = gv; } else { hi = th; ghi = gv; }
                    // secant inside the bracket (falls back to the midpoint if it would leave it)
                    Dd nt = lo + (hi - lo) * (-glo) / (ghi - glo);
                    if (!(lo < nt && nt < hi)) nt = (lo + hi) * Dd(0.5);
                    const Dd step = dabs(nt - th);
                    th = nt;
                    if (step.hi < 1e-31 || !((hi - lo).hi > 1e-31)) break;
                }
                out.push_back(th);
                if (unc) {
                    // the phase's speed (cycles per unit of th) over the window, and what is left of g - j at the returned break
                    const double slope = std::fabs((g1 - g0).to_double() / std::max((th1 - th0).to_double(), 1e-300));
                    const double resid = std::fabs((g(th) - j).to_double());
                    const double dphi = 3e-30 + std::fabs(j.hi) * 2.5e-31;
                    unc->push_back((resid + dphi) / std::max(slope, 1e-300));
                }
            }
        }
    }
}

}  // namespace nava::detail
