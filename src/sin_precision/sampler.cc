#include "nava/sampler.hh"
#include "nava/fmath.hh"

#include "../detail.hh"
#include "../synthesis.hh"

#include <algorithm>
#include <memory>
#include <cstring>
#include <cmath>
#include <numbers>
#include <set>
#include <stdexcept>

namespace nava {
using namespace detail;

double bspline(int k, double x) {
    if (k < 1 || x <= 0.0 || x >= k) return 0.0;
    double sum = 0.0, binom = 1.0, fact = 1.0;
    for (int i = 2; i < k; ++i) fact *= i;
    for (int j = 0; j <= k; ++j) {
        const double d = x - j;
        if (d <= 0.0) break;
        sum += ((j & 1) ? -binom : binom) * fm::pow(d, k - 1);
        binom = binom * (k - j) / (j + 1);
    }
    return sum / fact;
}

namespace {
const double kTwoPi = 2.0 * std::numbers::pi;
constexpr double kEps = 1e-6;  // bits: windows closer than this to an envelope corner go to the quadrature

double sinc(double x) { return x == 0.0 ? 1.0 : fm::sin(std::numbers::pi * x) / (std::numbers::pi * x); }
double dsinc(double x) {  // d sinc / dx
    const double px = std::numbers::pi * x;
    if (std::fabs(px) < 1e-2) return -std::numbers::pi * px / 3.0 + std::numbers::pi * px * px * px / 30.0;
    return (px * fm::cos(px) - fm::sin(px)) / (std::numbers::pi * x * x);
}

// 8-point Gauss-Legendre on [-1, 1]
const double kGlX[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
const double kGlW[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};

struct Harm { i128 pn, step; double amp, omega_b, S, dS; };
struct Seg { long double p0, p1; double e_left, beta_b; };  // bit coordinates; envelope = e_left + beta_b (x - p0)
struct ToneP {
    std::vector<Harm> hs;
    std::vector<Seg> segs;
    long double pstart = 0, pend = 0;
    double gl = 0, gr = 0, omega_max = 0;
    i128 modulus = 1;
    Rational start;
    Envelope env;
    double dur = 0;
    std::int64_t k0_a = 0, k0_b = 0;  // kernel 0 frame range (as render())
    Dd gl_dd, gr_dd, dur_dd;          // pan gains and duration in double-double (eval_precise)
    std::shared_ptr<const SynthTone> syn;  // continuous synthesis chain (format version 1)
    std::vector<long double> specials;     // bit positions where a modulator is not smooth
};
}  // namespace

struct Sampler::Impl {
    std::uint32_t fs = 0;
    int kernel = 0;
    double band = 0.0;  // Hz: harmonics at or above are left out of this export
    std::vector<ToneP> tones;
    std::vector<std::string> warnings;
    std::uint64_t frames = 0;
};

namespace {
long double pos_bits(Rational r, std::uint32_t fs) {
    return static_cast<long double>(r.num) * static_cast<long double>(fs) / static_cast<long double>(r.den);
}
}  // namespace

Sampler::Sampler(const Document& doc, std::uint32_t fs, const SamplerOptions& opts) : p_(new Impl) {
    if (fs == 0) throw std::invalid_argument("tasa 0");
    if (opts.kernel < 0 || opts.kernel > 8) throw std::invalid_argument("orden del nucleo fuera de 0..8");
    p_->fs = fs;
    p_->kernel = opts.kernel;
    p_->band = opts.band_hz > 0.0 ? opts.band_hz : fs / 2.0;
    std::set<std::string> warned;
    std::int64_t last = 0;
    for (size_t ti = 0; ti < doc.tones.size(); ++ti) {
        const Tone& t = doc.tones[ti];
        last = std::max(last, ceil_frames(t.start + t.duration + t.envelope.release, fs));
        ToneP tp;
        tp.start = t.start;
        tp.env = t.envelope;
        tp.dur = to_double(t.duration);
        const double gain = fm::pow(10.0, t.volume_db / 20.0);
        const double theta = (t.position + 1.0) * std::numbers::pi / 4.0;
        tp.gl = gain * fm::cos(theta);
        tp.gr = gain * fm::sin(theta);
        {   // the same in double-double: gain 10^(dB/20), constant-power pan angle (position + 1) pi / 4 = 2 pi (position + 1) / 8
            const Dd g = dd_pow10_over20(t.volume_db);
            const Dd cyc = (Dd(t.position) + Dd(1.0)) / Dd(8.0);
            tp.gl_dd = g * dd_cos2pi(cyc);
            tp.gr_dd = g * dd_sin2pi(cyc);
            tp.dur_dd = dd_from_rational(t.duration);
        }
        tp.modulus = static_cast<i128>(t.frequency.den) * fs;
        const Rational end = t.start + t.duration + t.envelope.release;
        tp.k0_a = floor_frames(t.start, fs);
        tp.k0_b = ceil_frames(end, fs);
        for (const Harmonic& h : t.synth.active ? std::vector<Harmonic>{} : t.harmonics) {
            const i128 pn = static_cast<i128>(t.frequency.num) * h.n;
            const double f_hz = static_cast<double>(pn) / static_cast<double>(t.frequency.den);
            const bool beyond = opts.band_hz > 0.0 ? f_hz >= opts.band_hz : 2 * pn >= tp.modulus;
            if (beyond) {
                if (warned.insert("n" + std::to_string(ti) + ":" + std::to_string(h.n)).second)
                    p_->warnings.push_back("tono " + std::to_string(ti + 1) + ", armonico " + std::to_string(h.n) +
                                           " fuera de la banda de esta exportacion (" + std::to_string(opts.band_hz > 0.0 ? opts.band_hz : fs / 2.0) + " Hz); el maestro lo conserva");
                continue;
            }
            Harm hm;
            hm.pn = pn;
            hm.step = pn % tp.modulus;
            hm.amp = h.amplitude;
            const double x = f_hz / fs;  // cycles per bit
            hm.omega_b = kTwoPi * x;
            if (opts.kernel > 0) {
                hm.S = fm::pow(sinc(x), opts.kernel);
                hm.dS = opts.kernel * fm::pow(sinc(x), opts.kernel - 1) * dsinc(x) / kTwoPi;
            } else { hm.S = 1.0; hm.dS = 0.0; }
            tp.omega_max = std::max(tp.omega_max, hm.omega_b);
            tp.hs.push_back(hm);
        }
        if (t.synth.active && t.synth.wave != Wave::Sine && warned.insert("series").second)
            p_->warnings.push_back("las ondas sierra, cuadrada y triangular son series de Fourier infinitas: en esta exportacion se cortan en " +
                                   std::to_string(p_->band) + " Hz (el maestro las conserva enteras; otra banda las recupera)");
        if (tp.hs.empty() && !t.synth.active) continue;
        // envelope: linear stretches between exact rational corners
        const Rational zero{0, 1};
        std::vector<Rational> corners{zero};
        auto add = [&](Rational r) {
            if (r > t.duration) r = t.duration;
            if (r > corners.back()) corners.push_back(r);
        };
        add(t.envelope.attack);
        add(t.envelope.attack + t.envelope.decay);
        add(t.duration);
        if (t.envelope.release > zero) corners.push_back(t.duration + t.envelope.release);
        for (size_t c = 0; c + 1 < corners.size(); ++c) {
            const double a = to_double(corners[c]), b = to_double(corners[c + 1]);
            const double q1 = a + 0.25 * (b - a), q3 = a + 0.75 * (b - a);
            const double e1 = envelope_level(t.envelope, q1, tp.dur), e3 = envelope_level(t.envelope, q3, tp.dur);
            const double beta_s = (e3 - e1) / (0.5 * (b - a));
            Seg s;
            s.p0 = pos_bits(t.start + corners[c], fs);
            s.p1 = pos_bits(t.start + corners[c + 1], fs);
            s.e_left = e1 - beta_s * 0.25 * (b - a);
            s.beta_b = beta_s / fs;
            tp.segs.push_back(s);
        }
        if (t.synth.active) {
            auto syn = std::make_shared<SynthTone>(t, tp.dur);
            tp.syn = syn;
            for (double sp : tp.syn->specials()) tp.specials.push_back(pos_bits(t.start, fs) + static_cast<long double>(sp) * fs);
            std::sort(tp.specials.begin(), tp.specials.end());
            tp.gl = tp.gr = 0.0;
        }
        tp.pstart = tp.segs.front().p0;
        tp.pend = tp.segs.back().p1;
        p_->tones.push_back(std::move(tp));
    }
    p_->frames = static_cast<std::uint64_t>(last) + static_cast<std::uint64_t>(opts.kernel / 2 + 1);
}
Sampler::~Sampler() = default;
std::uint32_t Sampler::rate() const { return p_->fs; }
std::uint64_t Sampler::frames() const { return p_->frames; }
const std::vector<std::string>& Sampler::warnings() const { return p_->warnings; }

namespace {
// Integral of the tone (all harmonics) against the kernel around bit n, by quadrature on the smooth pieces.
double window_numeric(const ToneP& t, int k, std::int64_t n) {
    const double h = k / 2.0;
    std::vector<double> cuts;
    for (int m = 0; m <= k; ++m) cuts.push_back(-h + m);
    for (const Seg& s : t.segs) {
        for (long double p : {s.p0, s.p1}) {
            const double off = static_cast<double>(p - static_cast<long double>(n));
            if (off > -h && off < h) cuts.push_back(off);
        }
    }
    std::sort(cuts.begin(), cuts.end());
    std::vector<double> phi0(t.hs.size());
    for (size_t i = 0; i < t.hs.size(); ++i)
        phi0[i] = kTwoPi * (static_cast<double>((t.hs[i].pn * n) % t.modulus) / static_cast<double>(t.modulus));
    double total = 0.0;
    for (size_t c = 0; c + 1 < cuts.size(); ++c) {
        const double c0 = cuts[c], c1 = cuts[c + 1];
        if (c1 - c0 < 1e-12) continue;
        const double mid = 0.5 * (c0 + c1);
        const long double xm = static_cast<long double>(n) + mid;
        const Seg* seg = nullptr;
        for (const Seg& s : t.segs) if (xm >= s.p0 && xm <= s.p1) { seg = &s; break; }
        if (!seg) continue;  // envelope is zero here
        const int div = std::max(1, static_cast<int>(std::ceil(t.omega_max * (c1 - c0) / 3.0)));
        const double sub = (c1 - c0) / div;
        for (int d = 0; d < div; ++d) {
            const double a = c0 + d * sub, b = a + sub;
            const double ctr = 0.5 * (a + b), hw = 0.5 * (b - a);
            for (int q = 0; q < 8; ++q) {
                const double xg = q < 4 ? -kGlX[3 - q] : kGlX[q - 4];
                const double wg = q < 4 ? kGlW[3 - q] : kGlW[q - 4];
                const double th = ctr + hw * xg;
                const double e = seg->e_left + seg->beta_b * static_cast<double>(static_cast<long double>(n) + th - seg->p0);
                const double kv = bspline(k, th + h);
                double sum = 0.0;
                for (size_t i = 0; i < t.hs.size(); ++i) sum += t.hs[i].amp * fm::sin(phi0[i] + t.hs[i].omega_b * th);
                total += hw * wg * e * kv * sum;
            }
        }
    }
    return total;
}
}  // namespace

namespace {
// Integral of a continuous-synthesis tone against the kernel around bit n (windows that touch a corner).
double window_numeric_synth(const ToneP& t, int k, std::int64_t n, std::uint32_t fs, double band) {
    const double h = k / 2.0;
    std::vector<double> cuts;
    for (int m = 0; m <= k; ++m) cuts.push_back(-h + m);
    auto add = [&](long double p) {
        const double off = static_cast<double>(p - static_cast<long double>(n));
        if (off > -h && off < h) cuts.push_back(off);
    };
    for (const Seg& s : t.segs) { add(s.p0); add(s.p1); }
    for (long double sp : t.specials) add(sp);
    std::sort(cuts.begin(), cuts.end());
    double total = 0.0;
    const double rad_per_bit = kTwoPi * band / fs;
    for (std::size_t c = 0; c + 1 < cuts.size(); ++c) {
        const double c0 = cuts[c], c1 = cuts[c + 1];
        if (c1 - c0 < 1e-12) continue;
        const int div = std::max(1, static_cast<int>(std::ceil(rad_per_bit * (c1 - c0) / 3.0)));
        const double sub = (c1 - c0) / div;
        for (int d = 0; d < div; ++d) {
            const double a = c0 + d * sub, ctr = a + 0.5 * sub, hw = 0.5 * sub;
            for (int q = 0; q < 8; ++q) {
                const double xg = q < 4 ? -kGlX[3 - q] : kGlX[q - 4];
                const double wg = q < 4 ? kGlW[3 - q] : kGlW[q - 4];
                const double th = ctr + hw * xg;
                const long double xb = static_cast<long double>(n) + th;
                const Seg* seg = nullptr;
                for (const Seg& s : t.segs) if (xb >= s.p0 && xb <= s.p1) { seg = &s; break; }
                if (!seg) continue;
                const double tau = static_cast<double>((xb - t.pstart) / fs);
                const double e = seg->e_left + seg->beta_b * static_cast<double>(xb - seg->p0);
                total += hw * wg * bspline(k, th + h) * e * t.syn->gain(tau) * t.syn->osc(tau, band, 0, 1.0 / fs, 1.0, 0.0);
            }
        }
    }
    return total;
}
}  // namespace

// A synthesis tone's contribution (value times its pan) added to the two channels.
static void accumulate_synth(const ToneP& t, std::uint32_t fs, std::int64_t lo_all, std::int64_t lo, std::int64_t hi,
                             const std::vector<double>& val, double* left, double* right) {
    if (!t.syn->pan_mod()) {   // constant pan: no time needed per bit
        double gl, gr;
        t.syn->pan(0.0, gl, gr);
        for (std::int64_t n = lo; n < hi; ++n) {
            const std::size_t i = static_cast<std::size_t>(n - lo);
            if (val[i] == 0.0) continue;
            const std::size_t o = static_cast<std::size_t>(n - lo_all);
            left[o] += val[i] * gl;
            right[o] += val[i] * gr;
        }
        return;
    }
    for (std::int64_t n = lo; n < hi; ++n) {
        const std::size_t i = static_cast<std::size_t>(n - lo);
        if (val[i] == 0.0) continue;
        i128 numd = static_cast<i128>(n) * t.start.den - static_cast<i128>(t.start.num) * fs;
        const double tau = static_cast<double>(numd) / (static_cast<double>(t.start.den) * fs);
        double gl, gr;
        t.syn->pan(tau, gl, gr);
        const std::size_t o = static_cast<std::size_t>(n - lo_all);
        left[o] += val[i] * gl;
        right[o] += val[i] * gr;
    }
}

// The result of eval_begin; eval_end copies it out (the two-step form is kept for callers, everything is computed in begin).
struct Sampler::Pending {
    std::int64_t lo_all = 0;
    std::vector<double> left, right;
};

void Sampler::eval(std::uint64_t first, std::uint64_t count, double* left, double* right) const {
    eval_end(eval_begin(first, count), left, right);
}

bool Sampler::supports_precise() const {
    return p_->kernel == 0;   // classic tones and continuous synthesis (SynthTone::value_dd); a kernel above 0 is not covered
}

void Sampler::eval_precise(std::uint64_t first, std::uint64_t count, Dd* left, Dd* right) const {
    if (!supports_precise()) throw std::logic_error("eval_precise: solo nucleo 0");
    std::fill(left, left + count, Dd(0.0));
    std::fill(right, right + count, Dd(0.0));
    const std::int64_t lo_all = static_cast<std::int64_t>(first);
    const std::int64_t hi_all = lo_all + static_cast<std::int64_t>(count);
    const std::uint32_t fs = p_->fs;
    std::vector<Dd> A;
    for (const ToneP& t : p_->tones) {
        const std::int64_t lo = std::max(lo_all, t.k0_a), hi = std::min(hi_all, t.k0_b);
        if (lo >= hi) continue;
        const std::size_t nb = static_cast<std::size_t>(hi - lo);
        if (t.syn) {   // continuous synthesis: the same definition as osc(), value at exact times, in double-double
            const Dd dfs(static_cast<double>(fs)), dden = Dd::from_int(t.start.den);
            for (std::size_t i = 0; i < nb; ++i) {
                const std::int64_t n = lo + static_cast<std::int64_t>(i);
                const i128 num = static_cast<i128>(n) * t.start.den - static_cast<i128>(t.start.num) * fs;
                const Dd tau = Dd::from_int(num) / (dden * dfs);
                const Dd env = envelope_level_dd(t.env, tau, t.dur_dd);
                if (dd_is_zero(env)) continue;
                const Dd v = t.syn->value_dd(tau, p_->band, env * t.syn->gain_dd(tau));
                Dd gl, gr;
                t.syn->pan_dd(tau, gl, gr);
                const std::size_t o = static_cast<std::size_t>(n - lo_all);
                left[o] = left[o] + v * gl;
                right[o] = right[o] + v * gr;
            }
            continue;
        }
        A.assign(nb, Dd(0.0));
        const Dd dmod = Dd::from_int(t.modulus);
        for (const Harm& hm : t.hs) {
            i128 ph = (hm.pn * lo) % t.modulus;
            const Dd amp(hm.amp);   // the amplitude stored in the document is taken as exact
            for (std::size_t i = 0; i < nb; ++i) {
                A[i] = A[i] + amp * dd_sin2pi(Dd::from_int(ph) / dmod);   // the phase is an exact fraction of a cycle
                ph += hm.step;
                if (ph >= t.modulus) ph -= t.modulus;
            }
        }
        const Dd dfs(static_cast<double>(fs)), dden = Dd::from_int(t.start.den);
        for (std::size_t i = 0; i < nb; ++i) {
            const std::int64_t n = lo + static_cast<std::int64_t>(i);
            const i128 num = static_cast<i128>(n) * t.start.den - static_cast<i128>(t.start.num) * fs;
            const Dd env = envelope_level_dd(t.env, Dd::from_int(num) / (dden * dfs), t.dur_dd);
            if (dd_is_zero(env)) continue;
            const Dd s = A[i] * env;
            const std::size_t o = static_cast<std::size_t>(n - lo_all);
            left[o] = left[o] + s * t.gl_dd;
            right[o] = right[o] + s * t.gr_dd;
        }
    }
}

void Sampler::eval_end(const std::shared_ptr<Pending>& pend, double* left, double* right) const {
    std::memcpy(left, pend->left.data(), pend->left.size() * sizeof(double));
    std::memcpy(right, pend->right.data(), pend->right.size() * sizeof(double));
}

std::shared_ptr<Sampler::Pending> Sampler::eval_begin(std::uint64_t first, std::uint64_t count) const {
    auto pend = std::make_shared<Pending>();
    pend->left.assign(count, 0.0);
    pend->right.assign(count, 0.0);
    double* left = pend->left.data();
    double* right = pend->right.data();
    const std::int64_t lo_all = static_cast<std::int64_t>(first);
    const std::int64_t hi_all = lo_all + static_cast<std::int64_t>(count);
    const int k = p_->kernel;
    const double h = k / 2.0;
    const std::uint32_t fs = p_->fs;
    std::vector<double> A, B;
    pend->lo_all = lo_all;
    for (const ToneP& t : p_->tones) {
        std::int64_t lo, hi;
        if (k == 0) { lo = std::max(lo_all, t.k0_a); hi = std::min(hi_all, t.k0_b); }
        else {
            lo = std::max(lo_all, static_cast<std::int64_t>(std::floor(static_cast<double>(t.pstart) - h)));
            hi = std::min(hi_all, static_cast<std::int64_t>(std::ceil(static_cast<double>(t.pend) + h)) + 1);
        }
        if (lo >= hi) continue;
        if (t.syn) {
            const double band = p_->band, T = 1.0 / fs;
            const double eps = 1e-6;
            const std::size_t nb = static_cast<std::size_t>(hi - lo);
            std::vector<double> val(nb, 0.0);
            if (k == 0) {
                for (std::int64_t n = lo; n < hi; ++n) {
                    const i128 num = static_cast<i128>(n) * t.start.den - static_cast<i128>(t.start.num) * fs;
                    const double tau = static_cast<double>(num) / (static_cast<double>(t.start.den) * fs);
                    const double env = envelope_level(t.env, tau, t.dur);
                    if (env == 0.0) continue;
                    val[static_cast<std::size_t>(n - lo)] = t.syn->osc(tau, band, 0, T, env * t.syn->gain(tau), 0.0);
                }
            } else {
                std::vector<double> ev(nb, 0.0), bv(nb, 0.0);
                std::vector<char> closed(nb, 0);
                for (std::int64_t n = lo; n < hi; ++n) {
                    const std::size_t i = static_cast<std::size_t>(n - lo);
                    const long double wl = static_cast<long double>(n) - h, wr = static_cast<long double>(n) + h;
                    if (wr <= t.pstart || wl >= t.pend) continue;
                    auto sp = std::lower_bound(t.specials.begin(), t.specials.end(), wl - eps);
                    const bool near_special = sp != t.specials.end() && *sp <= wr + eps;
                    std::size_t j = 0;
                    while (j + 1 < t.segs.size() && t.segs[j].p1 <= wl) ++j;
                    const Seg& sg = t.segs[j];
                    const double tau = static_cast<double>((static_cast<long double>(n) - t.pstart) / fs);
                    if (!near_special && wl >= sg.p0 + eps && wr <= sg.p1 - eps) {
                        const double g = t.syn->gain(tau);
                        const double env = sg.e_left + sg.beta_b * static_cast<double>(static_cast<long double>(n) - sg.p0);
                        // slope of env * gain: both vary slowly inside the window (first-order term of the integral)
                        ev[i] = env * g;
                        bv[i] = sg.beta_b * fs * g + env * t.syn->gain_slope(tau);
                        closed[i] = 1;
                    } else {
                        val[i] = window_numeric_synth(t, k, n, fs, band);
                    }
                }
                // the direct evaluation at every bit (the interpolated anchor tables and the GPU were removed: they gave other
                // bits, msg 90; record in archivo_retirado/gpu_doble_simple/)
                for (std::size_t i = 0; i < nb; ++i) {
                    if (!closed[i]) continue;
                    const double tau = static_cast<double>((static_cast<long double>(lo + static_cast<std::int64_t>(i)) - t.pstart) / fs);
                    val[i] = t.syn->osc(tau, band, k, T, ev[i], bv[i]);
                }
            }
            accumulate_synth(t, fs, lo_all, lo, hi, val, left, right);
            continue;
        }
        const std::size_t nb = static_cast<std::size_t>(hi - lo);
        A.assign(nb, 0.0);
        if (k > 0) B.assign(nb, 0.0);
        for (const Harm& hm : t.hs) {
            i128 ph = (hm.pn * lo) % t.modulus;
            const double inv = 1.0 / static_cast<double>(t.modulus);
            const double as = hm.amp * hm.S, bs = hm.amp * hm.dS;
            for (std::size_t i = 0; i < nb; ++i) {
                const double th = kTwoPi * (static_cast<double>(ph) * inv);
                A[i] += as * fm::sin(th);
                if (k > 0) B[i] += bs * fm::cos(th);
                ph += hm.step;
                if (ph >= t.modulus) ph -= t.modulus;
            }
        }
        std::size_t jseg = 0;
        for (std::size_t i = 0; i < nb; ++i) {
            const std::int64_t n = lo + static_cast<std::int64_t>(i);
            double s;
            if (k == 0) {
                const i128 num = static_cast<i128>(n) * t.start.den - static_cast<i128>(t.start.num) * fs;
                const double trel = static_cast<double>(num) / (static_cast<double>(t.start.den) * fs);
                const double env = envelope_level(t.env, trel, t.dur);
                if (env == 0.0) continue;
                s = A[i] * env;
            } else {
                const long double wl = static_cast<long double>(n) - h, wr = static_cast<long double>(n) + h;
                if (wr <= t.pstart || wl >= t.pend) continue;
                while (jseg > 0 && t.segs[jseg].p0 > wl) --jseg;
                while (jseg + 1 < t.segs.size() && t.segs[jseg].p1 <= wl) ++jseg;
                const Seg& sg = t.segs[jseg];
                if (wl >= sg.p0 + kEps && wr <= sg.p1 - kEps) {
                    const double e = sg.e_left + sg.beta_b * static_cast<double>(static_cast<long double>(n) - sg.p0);
                    s = e * A[i] - sg.beta_b * B[i];
                } else {
                    s = window_numeric(t, k, n);
                }
            }
            const std::size_t o = static_cast<std::size_t>(n - lo_all);
            left[o] += s * t.gl;
            right[o] += s * t.gr;
        }
    }
    return pend;
}

}  // namespace nava
