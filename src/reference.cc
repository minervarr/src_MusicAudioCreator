// The faithful reference of the DSD input: see include/nava/reference.hh (docs/21, point 1).
#include "nava/reference.hh"
#include "nava/fmath.hh"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "detail.hh"
#include "synthesis.hh"
#include "instrumento.hh"

namespace nava {
using namespace detail;

namespace {

// Gauss-Legendre nodes and weights on [-1, 1] in double-double (Newton on the Legendre recurrence, from the double guess).
struct Gl { std::vector<Dd> x, w; };
Gl gauss_legendre_dd(int n) {
    Gl g;
    for (int i = 1; i <= n; ++i) {
        Dd x(fm::cos(3.14159265358979323846 * (i - 0.25) / (n + 0.5)));
        Dd dp;
        for (int it = 0; it < 12; ++it) {
            Dd p0(1.0), p1 = x;
            for (int k = 2; k <= n; ++k) {
                const Dd p2 = (Dd::from_int(2 * k - 1) * x * p1 - Dd::from_int(k - 1) * p0) / Dd::from_int(k);
                p0 = p1; p1 = p2;
            }
            dp = Dd::from_int(n) * (x * p1 - p0) / (x * x - Dd(1.0));
            const Dd dx = p1 / dp;
            x = x - dx;
            if (std::fabs(dx.hi) < 1e-33) break;
        }
        Dd p0(1.0), p1 = x;
        for (int k = 2; k <= n; ++k) {
            const Dd p2 = (Dd::from_int(2 * k - 1) * x * p1 - Dd::from_int(k - 1) * p0) / Dd::from_int(k);
            p0 = p1; p1 = p2;
        }
        dp = Dd::from_int(n) * (x * p1 - p0) / (x * x - Dd(1.0));
        g.x.push_back(x);
        g.w.push_back(Dd(2.0) / ((Dd(1.0) - x * x) * dp * dp));
    }
    return g;
}
const Gl& gl16() { static const Gl g = gauss_legendre_dd(16); return g; }
const Gl& gl11() { static const Gl g = gauss_legendre_dd(11); return g; }

// Cardinal B-spline of order k (support [0, k], area 1) in double-double.
// The binomial coefficients and the factorial do not depend on x: they are computed once per order with exactly the operations the
// loop used to repeat on every call (stage O of docs/24: same values, so the same bits).
struct BsplineConsts { Dd binom[10]; Dd fact; };
const BsplineConsts& bspline_consts(int k) {
    static const auto tables = [] {
        std::vector<BsplineConsts> t(9);
        for (int kk = 1; kk <= 8; ++kk) {
            Dd binom(1.0);
            for (int j = 0; j <= kk; ++j) {
                t[kk].binom[j] = binom;
                binom = binom * Dd::from_int(kk - j) / Dd::from_int(j + 1);
            }
            std::int64_t fact = 1;
            for (int i = 2; i < kk; ++i) fact *= i;
            t[kk].fact = Dd::from_int(fact);
        }
        return t;
    }();
    return tables[static_cast<std::size_t>(k)];
}
Dd bspline_dd(int k, const Dd& x) {
    if (!(Dd(0.0) < x) || !(x < Dd::from_int(k))) return Dd(0.0);
    const BsplineConsts& bc = bspline_consts(k);
    Dd sum(0.0);
    for (int j = 0; j <= k; ++j) {
        const Dd d = x - Dd::from_int(j);
        if (!(Dd(0.0) < d)) break;
        Dd pw(1.0);
        for (int e = 0; e < k - 1; ++e) pw = pw * d;
        sum = (j & 1) ? sum - bc.binom[j] * pw : sum + bc.binom[j] * pw;
    }
    return sum / bc.fact;
}

inline bool dd_less(const Dd& a, const Dd& b) { return a < b; }

struct RTone {
    i128 snum = 0, sden = 1;                  // start time (s), exact
    Dd end_rel;                               // duration + release (s), tone time
    Dd dur;
    Envelope env;
    std::int64_t bit_lo = 0, bit_hi = 0;      // bits [lo, hi] touched by the tone
    std::vector<Rational> corners_abs;        // absolute times (s) of the envelope corners
    // classic harmonic tone
    struct H { i128 pn; Dd amp; Dd pnd; };    // pnd = Dd::from_int(pn) (constant: computed once)
    std::vector<H> hs;
    i128 modulus = 1;                         // frequency denominator * fs
    Dd dm;                                    // Dd::from_int(modulus)
    Dd gl, gr;                                // pan times volume
    std::shared_ptr<const SynthTone> syn;
};

// What does not depend on the position inside interval i, per tone: its start offset and each harmonic's phase at bit i. Computed on
// first use with exactly the expressions tone_value used to repeat at every point (stage O: same values, same bits).
struct ICache {
    std::vector<char> ready;
    std::vector<Dd> tau0;
    std::vector<std::vector<Dd>> frac;
    void reset(std::size_t ntones) {
        ready.assign(ntones, 0);
        tau0.resize(ntones);
        frac.resize(ntones);
    }
};

}  // namespace

struct ReferenceDsd::Impl {
    std::uint32_t fs = 0;
    int k = 3;
    Dd c0;                                    // interval i spans bits [i + c0, i + c0 + 1]
    Dd inv_fs;
    std::vector<RTone> tones;
    std::uint64_t frames = 0;
    // digital instruments (docs/26): each voice gives its value, its exact corners and its exact span
    inst::VocesPrecisas voces;
    struct VInfo { i128 snum = 0, sden = 1; Dd end_rel; std::int64_t bit_lo = 0, bit_hi = 0; };
    std::vector<VInfo> vinfo;
    Dd vtau(const VInfo& v, std::int64_t i) const {   // voice time (s) at absolute bit i
        return Dd::from_int(static_cast<i128>(i) * v.sden - v.snum * fs) / Dd::from_int(v.sden * fs);
    }

    Dd tau0(const RTone& t, std::int64_t i) const {   // tone time (s) at absolute bit i
        return Dd::from_int(static_cast<i128>(i) * t.sden - t.snum * fs) / Dd::from_int(t.sden * fs);
    }
    // point value of one tone at bit i + th (tone time tau); returns false if silent there
    bool tone_value(const RTone& t, std::size_t ti, std::int64_t i, const Dd& th, Dd& l, Dd& r, double& cond, double& perr,
                    ICache* ic) const {
        if (ic && !ic->ready[ti]) {
            ic->tau0[ti] = tau0(t, i);
            auto& fr = ic->frac[ti];
            fr.clear();
            for (const RTone::H& h : t.hs) {
                i128 ph = (h.pn * static_cast<i128>(i)) % t.modulus;
                if (ph < 0) ph += t.modulus;
                fr.push_back(Dd::from_int(ph) / t.dm);
            }
            ic->ready[ti] = 1;
        }
        const Dd tau = (ic ? ic->tau0[ti] : tau0(t, i)) + th * inv_fs;
        if (tau < Dd(0.0) || !(tau < t.end_rel)) return false;
        const Dd env = envelope_level_dd(t.env, tau, t.dur);
        if (dd_is_zero(env)) return false;
        if (t.syn) {
            double c = 1.0, pe = 0.0;
            const Dd v = t.syn->complete_dd(tau, env * t.syn->gain_dd(tau), &c, &pe);
            Dd gl, gr;
            t.syn->pan_dd(tau, gl, gr);
            l = v * gl; r = v * gr;
            cond = std::max(cond, c);
            perr += pe * std::max(std::fabs(gl.hi), std::fabs(gr.hi));
            return true;
        }
        Dd s(0.0);
        for (std::size_t hi = 0; hi < t.hs.size(); ++hi) {
            const RTone::H& h = t.hs[hi];
            Dd frac;
            if (ic) frac = ic->frac[ti][hi];
            else {
                i128 ph = (h.pn * static_cast<i128>(i)) % t.modulus;
                if (ph < 0) ph += t.modulus;
                frac = Dd::from_int(ph) / t.dm;
            }
            const Dd cyc = frac + h.pnd * th / t.dm;
            s = s + h.amp * dd_sin2pi(cyc);
        }
        s = s * env;
        l = s * t.gl; r = s * t.gr;
        return true;
    }
    // The cuts of interval i ([i + c0, i + c0 + 1], offsets from bit i): its ends and, strictly inside, every envelope corner,
    // modulator corner and wave jump of the tones active there. jump_err: the area a wave jump placed at the edge of its uncertainty
    // would move. Returns false if no tone touches the interval. breaks, wb, wu: scratch.
    bool cuts(std::int64_t i, std::vector<Dd>& out, double& jump_err, std::vector<Dd>& breaks, std::vector<Dd>& wb,
              std::vector<double>& wu) const {
        const double pos_lo = static_cast<double>(i) + c0.hi, pos_hi = pos_lo + 1.0;
        // breaks of every tone active here (offsets th from i, strictly inside (c0, c0 + 1))
        breaks.clear();
        jump_err = 0.0;
        bool active = false;
        for (const RTone& t : tones) {
            if (pos_hi < static_cast<double>(t.bit_lo) - 1.0 || pos_lo > static_cast<double>(t.bit_hi) + 1.0) continue;
            active = true;
            auto add = [&](const Dd& th) { if (c0 < th && th < c0 + Dd(1.0)) breaks.push_back(th); };
            for (const Rational& c : t.corners_abs) {
                const i128 num = static_cast<i128>(c.num) * fs - static_cast<i128>(i) * c.den;
                add(Dd::from_int(num) / Dd::from_int(c.den));
            }
            if (t.syn) {
                const Dd base = tau0(t, i);
                const Dd fsd(static_cast<double>(fs));
                for (const Dd& s : t.syn->specials_dd()) add((s - base) * fsd);
                // the waves' jumps, only where the tone sounds
                Dd ta = c0, tb = c0 + Dd(1.0);
                const Dd ts = -(base * fsd), te = (t.end_rel - base) * fsd;   // offsets of the tone's start and end
                if (ta < ts) ta = ts;
                if (te < tb) tb = te;
                if (ta < tb) {
                    wb.clear(); wu.clear();
                    t.syn->wave_breaks_dd(base, inv_fs, ta, tb, wb, &wu);
                    const double js = t.syn->jump_size();
                    for (std::size_t m = 0; m < wb.size(); ++m) {
                        add(wb[m]);
                        // a jump placed dth off moves |jump| * dth of area between the bits that share the window (B-spline <= 1)
                        if (js > 0.0) {
                            const Dd tau = base + wb[m] * inv_fs;
                            jump_err += js * std::fabs(t.syn->gain_dd(tau).hi) * wu[m];
                        }
                    }
                }
            }
        }
        for (std::size_t vi = 0; vi < voces.size(); ++vi) {
            const VInfo& v = vinfo[vi];
            if (pos_hi < static_cast<double>(v.bit_lo) - 1.0 || pos_lo > static_cast<double>(v.bit_hi) + 1.0) continue;
            active = true;
            for (const Rational& c : voces[vi]->esquinas) {
                const i128 num = static_cast<i128>(c.num) * fs - static_cast<i128>(i) * c.den;
                const Dd th = Dd::from_int(num) / Dd::from_int(c.den);
                if (c0 < th && th < c0 + Dd(1.0)) breaks.push_back(th);
            }
        }
        if (!active) return false;
        std::sort(breaks.begin(), breaks.end(), dd_less);
        out.assign(1, c0);
        for (const Dd& b : breaks) if (out.back() < b) out.push_back(b);
        out.push_back(c0 + Dd(1.0));
        return true;
    }
    void value(std::int64_t i, const Dd& th, Dd& l, Dd& r, double& cond, double& perr, ICache* ic = nullptr) const {
        l = Dd(0.0); r = Dd(0.0);
        const double pos = static_cast<double>(i) + th.hi;
        for (std::size_t ti = 0; ti < tones.size(); ++ti) {
            const RTone& t = tones[ti];
            if (pos < static_cast<double>(t.bit_lo) - 2.0 || pos > static_cast<double>(t.bit_hi) + 2.0) continue;
            Dd a, b;
            if (tone_value(t, ti, i, th, a, b, cond, perr, ic)) { l = l + a; r = r + b; }
        }
        for (std::size_t vi = 0; vi < voces.size(); ++vi) {
            const VInfo& v = vinfo[vi];
            if (pos < static_cast<double>(v.bit_lo) - 2.0 || pos > static_cast<double>(v.bit_hi) + 2.0) continue;
            const Dd tau = vtau(v, i) + th * inv_fs;
            if (tau < Dd(0.0) || !(tau < v.end_rel)) continue;
            Dd a, b;
            voces[vi]->valor(tau, a, b, cond, perr);
            l = l + a; r = r + b;
        }
    }
};

ReferenceDsd::ReferenceDsd(const Document& doc, std::uint32_t fs, int kernel) : p_(new Impl) {
    if (fs == 0) throw std::invalid_argument("tasa 0");
    if (kernel < 1 || kernel > 8) throw std::invalid_argument("la referencia DSD necesita un nucleo de orden 1..8");
    p_->fs = fs;
    p_->k = kernel;
    p_->c0 = (kernel & 1) ? Dd(-0.5) : Dd(0.0);
    p_->inv_fs = Dd(1.0) / Dd(static_cast<double>(fs));
    std::int64_t last = 0;
    for (const Tone& t : doc.tones) {
        const Rational end = t.start + t.duration + t.envelope.release;
        last = std::max(last, ceil_frames(end, fs));
        RTone rt;
        rt.snum = t.start.num; rt.sden = t.start.den;
        rt.dur = dd_from_rational(t.duration);
        rt.end_rel = dd_from_rational(t.duration + t.envelope.release);
        rt.env = t.envelope;
        rt.bit_lo = floor_frames(t.start, fs);
        rt.bit_hi = ceil_frames(end, fs);
        const Rational zero{0, 1};
        auto clampd = [&](Rational r) { return r > t.duration ? t.duration : r; };
        for (Rational c : {zero, clampd(t.envelope.attack), clampd(t.envelope.attack + t.envelope.decay), t.duration,
                           t.duration + t.envelope.release})
            rt.corners_abs.push_back(t.start + c);
        if (t.synth.active) {
            rt.syn = std::make_shared<SynthTone>(t, to_double(t.duration));
        } else {
            rt.modulus = static_cast<i128>(t.frequency.den) * fs;
            for (const Harmonic& h : t.harmonics) {
                const i128 pn = static_cast<i128>(t.frequency.num) * h.n;
                rt.hs.push_back({pn, Dd(h.amplitude), Dd::from_int(pn)});
            }
            rt.dm = Dd::from_int(rt.modulus);
            const Dd g = dd_pow10_over20(t.volume_db);
            const Dd cyc = (Dd(t.position) + Dd(1.0)) / Dd(8.0);
            rt.gl = g * dd_cos2pi(cyc);
            rt.gr = g * dd_sin2pi(cyc);
        }
        p_->tones.push_back(std::move(rt));
    }
    p_->voces = inst::voces_precisas(doc);
    for (const auto& v : p_->voces) {
        Impl::VInfo vi;
        vi.snum = v->inicio.num; vi.sden = v->inicio.den;
        vi.end_rel = dd_from_rational(v->fin - v->inicio);
        vi.bit_lo = floor_frames(v->inicio, fs);
        vi.bit_hi = ceil_frames(v->fin, fs);
        last = std::max(last, vi.bit_hi);
        p_->vinfo.push_back(vi);
    }
    p_->frames = static_cast<std::uint64_t>(last) + static_cast<std::uint64_t>(kernel / 2 + 1);
}
ReferenceDsd::~ReferenceDsd() = default;
std::uint32_t ReferenceDsd::rate() const { return p_->fs; }
std::uint64_t ReferenceDsd::frames() const { return p_->frames; }

void ReferenceDsd::value_at(std::int64_t i, Dd th, Dd& left, Dd& right) const {
    double c = 1.0, pe = 0.0;
    p_->value(i, th, left, right, c, pe);
}

void ReferenceDsd::moments(std::int64_t lo, std::int64_t hi, int D, double tol, Dd* ml, Dd* mr, double* err, double* mass,
                           ReferenceStats* stats) const {
    const Impl& P = *p_;
    if (P.k != 1) throw std::logic_error("moments: la referencia debe ser de nucleo 1 (intervalos centrados en cada muestra)");
    const std::size_t nd = static_cast<std::size_t>(D) + 1;
    const std::size_t n = static_cast<std::size_t>(hi - lo + 1);
    for (std::size_t j = 0; j < n * nd; ++j) ml[j] = mr[j] = Dd(0.0);
    for (std::size_t j = 0; j < n; ++j) err[j] = mass[j] = 0.0;
    const Gl& g16 = gl16();
    const Gl& g11 = gl11();
    ReferenceStats st;
    std::vector<Dd> breaks, wb, cuts, pw(nd);
    std::vector<double> wu;
    std::vector<Dd> q(4 * nd);   // [rule][channel][d]
    ICache ic;
    for (std::int64_t i = lo; i <= hi; ++i) {
        double jump_err = 0.0;
        if (!P.cuts(i, cuts, jump_err, breaks, wb, wu)) continue;
        ic.reset(P.tones.size());
        Dd* ol = ml + static_cast<std::size_t>(i - lo) * nd;
        Dd* orr = mr + static_cast<std::size_t>(i - lo) * nd;
        double& oe = err[i - lo];
        double& om = mass[i - lo];
        auto piece = [&](auto&& self, const Dd& a, const Dd& b, int depth) -> void {
            const Dd mid = (a + b) * Dd(0.5), hw = (b - a) * Dd(0.5);
            std::fill(q.begin(), q.end(), Dd(0.0));
            double cond = 1.0, absum = 0.0, perr_sum = 0.0;
            for (int rule = 0; rule < 2; ++rule) {
                const Gl& g = rule == 0 ? g16 : g11;
                Dd* ql = q.data() + (2 * rule) * nd;
                Dd* qr = q.data() + (2 * rule + 1) * nd;
                for (std::size_t m = 0; m < g.x.size(); ++m) {
                    const Dd th = mid + hw * g.x[m];
                    Dd l, r;
                    double perr = 0.0;
                    P.value(i, th, l, r, cond, perr, &ic);
                    if (dd_is_zero(l) && dd_is_zero(r)) continue;
                    const Dd w = hw * g.w[m];
                    Dd hl = w * l, hr = w * r;
                    if (rule == 0) { absum += std::fabs(w.hi) * (std::fabs(l.hi) + std::fabs(r.hi)); perr_sum += std::fabs(w.hi) * perr; }
                    for (std::size_t d = 0; d < nd; ++d) {   // th^d by repeated products, |th| <= 1/2
                        ql[d] = ql[d] + hl;
                        qr[d] = qr[d] + hr;
                        hl = hl * th; hr = hr * th;
                    }
                }
            }
            double diff = 0.0;
            for (std::size_t j = 0; j < 2 * nd; ++j) diff = std::max(diff, std::fabs((q[j] - q[2 * nd + j]).to_double()));
            if (diff > tol && depth < 40 && hw.hi > 1e-25) {
                ++st.halvings;
                self(self, a, mid, depth + 1);
                self(self, mid, b, depth + 1);
                return;
            }
            ++st.pieces;
            for (std::size_t d = 0; d < nd; ++d) { ol[d] = ol[d] + q[d]; orr[d] = orr[d] + q[nd + d]; }
            oe += diff + 1e-30 * cond * (absum + 1e-300) + perr_sum;
            om += absum;
        };
        for (std::size_t c = 0; c + 1 < cuts.size(); ++c) piece(piece, cuts[c], cuts[c + 1], 0);
        oe += jump_err;
        st.worst_bound = std::max(st.worst_bound, oe);
    }
    if (stats) {
        stats->pieces += st.pieces; stats->halvings += st.halvings;
        stats->worst_bound = std::max(stats->worst_bound, st.worst_bound);
    }
}

void ReferenceDsd::integrate(std::int64_t lo, std::int64_t hi, std::size_t count,
                             const std::function<void(std::int64_t, double, double*)>& weights, double tol, Dd* left, Dd* right,
                             ReferenceStats* stats) const {
    const Impl& P = *p_;
    for (std::size_t j = 0; j < count; ++j) left[j] = right[j] = Dd(0.0);
    const Gl& g16 = gl16();
    const Gl& g11 = gl11();
    ReferenceStats st;
    std::vector<Dd> breaks, wb, cuts;
    std::vector<double> wu, w(count);
    std::vector<Dd> q(4 * count);   // [rule][channel][j]
    ICache ic;
    for (std::int64_t i = lo; i <= hi; ++i) {
        double jump_err = 0.0;
        if (!P.cuts(i, cuts, jump_err, breaks, wb, wu)) continue;
        ic.reset(P.tones.size());
        auto piece = [&](auto&& self, const Dd& a, const Dd& b, int depth) -> void {
            const Dd mid = (a + b) * Dd(0.5), hw = (b - a) * Dd(0.5);
            std::fill(q.begin(), q.end(), Dd(0.0));
            double cond = 1.0;
            for (int rule = 0; rule < 2; ++rule) {
                const Gl& g = rule == 0 ? g16 : g11;
                Dd* ql = q.data() + (2 * rule) * count;
                Dd* qr = q.data() + (2 * rule + 1) * count;
                for (std::size_t m = 0; m < g.x.size(); ++m) {
                    const Dd th = mid + hw * g.x[m];
                    Dd l, r;
                    double perr = 0.0;
                    P.value(i, th, l, r, cond, perr, &ic);
                    if (dd_is_zero(l) && dd_is_zero(r)) continue;
                    const Dd hl = hw * g.w[m] * l, hr = hw * g.w[m] * r;
                    weights(i, th.hi + th.lo, w.data());
                    for (std::size_t j = 0; j < count; ++j) {
                        ql[j] = ql[j] + hl * w[j];
                        qr[j] = qr[j] + hr * w[j];
                    }
                }
            }
            double diff = 0.0;
            for (std::size_t j = 0; j < 2 * count; ++j) diff = std::max(diff, std::fabs((q[j] - q[2 * count + j]).to_double()));
            if (diff > tol && depth < 60 && hw.hi > 1e-25) {
                ++st.halvings;
                self(self, a, mid, depth + 1);
                self(self, mid, b, depth + 1);
                return;
            }
            ++st.pieces;
            st.worst_bound = std::max(st.worst_bound, diff);
            for (std::size_t j = 0; j < count; ++j) { left[j] = left[j] + q[j]; right[j] = right[j] + q[count + j]; }
        };
        for (std::size_t c = 0; c + 1 < cuts.size(); ++c) piece(piece, cuts[c], cuts[c + 1], 0);
    }
    if (stats) {
        stats->pieces += st.pieces; stats->halvings += st.halvings;
        stats->worst_bound = std::max(stats->worst_bound, st.worst_bound);
    }
}

void ReferenceDsd::eval_dd(std::uint64_t first, std::uint64_t count, double tol, Dd* left, Dd* right, double* bound_l,
                           double* bound_r, ReferenceStats* stats) const {
    const Impl& P = *p_;
    const int k = P.k;
    const std::int64_t n0 = static_cast<std::int64_t>(first), n1 = n0 + static_cast<std::int64_t>(count);   // bits [n0, n1)
    for (std::uint64_t j = 0; j < count; ++j) { left[j] = right[j] = Dd(0.0); bound_l[j] = bound_r[j] = 0.0; }
    const Gl& g16 = gl16();
    const Gl& g11 = gl11();
    const Dd half_k = Dd::from_int(k) * Dd(0.5);
    const double c0d = P.c0.hi;
    ReferenceStats st;
    // interval i spans [i + c0, i + c0 + 1]; bit n uses it when the B-spline argument i + c0 + 1/2 - n + k/2 is inside (0, k)
    const std::int64_t i_lo = n0 - k - 1, i_hi = n1 + k + 1;
    std::vector<Dd> breaks, wb;
    std::vector<double> wu;
    ICache ic;
    for (std::int64_t i = i_lo; i <= i_hi; ++i) {
        // bits of the requested range that use this interval
        std::int64_t bl = 0, bh = -1;
        {
            bool any = false;
            for (std::int64_t n = i - k - 1; n <= i + k + 1; ++n) {
                const double xm = static_cast<double>(i - n) + c0d + 0.5 + k * 0.5;
                if (xm <= 0.0 || xm >= k || n < n0 || n >= n1) continue;
                if (!any) { bl = n; any = true; }
                bh = n;
            }
            if (!any) continue;
        }
        std::vector<Dd> cuts;
        double jump_err = 0.0;
        if (!P.cuts(i, cuts, jump_err, breaks, wb, wu)) continue;
        ic.reset(P.tones.size());

        const int nb = static_cast<int>(bh - bl + 1);
        // B-spline argument of bit n at offset th: i + th - n + k/2
        auto integrate = [&](auto&& self, const Dd& a, const Dd& b, int depth) -> void {
            const Dd mid = (a + b) * Dd(0.5), hw = (b - a) * Dd(0.5);
            Dd q16[2][9], q11[2][9];
            double absw[9] = {}, absp[9] = {}, cond = 1.0;
            for (int j = 0; j < nb; ++j) { q16[0][j] = q16[1][j] = q11[0][j] = q11[1][j] = Dd(0.0); }
            auto run = [&](const Gl& g, Dd (*q)[9], bool track) {
                for (std::size_t m = 0; m < g.x.size(); ++m) {
                    const Dd th = mid + hw * g.x[m];
                    Dd l, r;
                    double perr = 0.0;
                    P.value(i, th, l, r, cond, perr, &ic);
                    if (dd_is_zero(l) && dd_is_zero(r)) continue;
                    for (int j = 0; j < nb; ++j) {
                        const Dd x = Dd::from_int(i - (bl + j)) + th + half_k;
                        const Dd w = hw * g.w[m] * bspline_dd(k, x);
                        q[0][j] = q[0][j] + w * l;
                        q[1][j] = q[1][j] + w * r;
                        if (track) {
                            absw[j] += std::fabs(w.hi) * (std::fabs(l.hi) + std::fabs(r.hi));
                            absp[j] += std::fabs(w.hi) * perr;
                        }
                    }
                }
            };
            run(g16, q16, true);
            run(g11, q11, false);
            double diff = 0.0;
            for (int j = 0; j < nb; ++j)
                for (int ch = 0; ch < 2; ++ch) diff = std::max(diff, std::fabs((q16[ch][j] - q11[ch][j]).to_double()));
            if (diff > tol && depth < 60 && hw.hi > 1e-25) {
                ++st.halvings;
                self(self, a, mid, depth + 1);
                self(self, mid, b, depth + 1);
                return;
            }
            ++st.pieces;
            for (int j = 0; j < nb; ++j) {
                const std::size_t o = static_cast<std::size_t>(bl + j - n0);
                left[o] = left[o] + q16[0][j];
                right[o] = right[o] + q16[1][j];
                const double arith = 1e-30 * cond * (absw[j] + 1e-300);   // ~10 ulp of double-double per term, times the conditioning
                bound_l[o] += std::fabs((q16[0][j] - q11[0][j]).to_double()) + arith + absp[j];
                bound_r[o] += std::fabs((q16[1][j] - q11[1][j]).to_double()) + arith + absp[j];
            }
        };
        for (std::size_t c = 0; c + 1 < cuts.size(); ++c) integrate(integrate, cuts[c], cuts[c + 1], 0);
        if (jump_err > 0.0)
            for (std::int64_t n = bl; n <= bh; ++n) {
                bound_l[n - n0] += jump_err;
                bound_r[n - n0] += jump_err;
            }
    }
    for (std::uint64_t j = 0; j < count; ++j) st.worst_bound = std::max({st.worst_bound, bound_l[j], bound_r[j]});
    if (stats) {
        stats->pieces += st.pieces; stats->halvings += st.halvings;
        stats->worst_bound = std::max(stats->worst_bound, st.worst_bound);
    }
}

namespace {
// The double nearest to v, if the bound leaves no doubt about it.
bool certified(const Dd& v, double bound, double& out) {
    const double d = v.hi + v.lo;
    const double r = (v - Dd(d)).to_double();          // exact remainder (to ~1e-32)
    const double up = (std::nextafter(d, INFINITY) - d) * 0.5 - r;
    const double down = (d - std::nextafter(d, -INFINITY)) * 0.5 + r;
    out = d;
    if (r == 0.0 && bound == 0.0) return true;            // exactly a double (silence is exactly 0): nothing to decide
    return up > bound && down > bound;
}
}  // namespace

void ReferenceDsd::eval(std::uint64_t first, std::uint64_t count, double* left, double* right, ReferenceStats* stats) const {
    constexpr double kTol = 1e-26, kFine = 1e-31;
    std::vector<Dd> l(count), r(count);
    std::vector<double> bl(count), br(count);
    eval_dd(first, count, kTol, l.data(), r.data(), bl.data(), br.data(), stats);
    for (std::uint64_t j = 0; j < count; ++j) {
        const bool ok = certified(l[j], bl[j], left[j]) && certified(r[j], br[j], right[j]);
        if (ok) continue;
        Dd a, b; double ea, eb;
        eval_dd(first + j, 1, kFine, &a, &b, &ea, &eb, stats);
        if (stats) ++stats->retried;
        const bool okl = certified(a, ea, left[j]), okr = certified(b, eb, right[j]);
        // Still uncertain: the exact integral lies within its bound of a midpoint between two doubles, or is exactly 0 by symmetry
        // (a window centred on a zero crossing). No finite precision decides that. The value is then this function's own result at
        // the fine tolerance, for this bit alone: deterministic (a faster path reproduces it by calling this code for that bit) and
        // within its bound of the exact integral. Counted and declared, never hidden.
        if (!okl || !okr) {
            if (stats) { ++stats->uncertain; stats->uncertain_gap = std::max({stats->uncertain_gap, ea, eb}); }
            if (!okl) left[j] = a.hi + a.lo;
            if (!okr) right[j] = b.hi + b.lo;
        }
    }
}

}  // namespace nava
