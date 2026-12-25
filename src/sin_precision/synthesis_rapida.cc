// SIN PRECISION (the fast preview path): the 53-bit evaluation of the continuous synthesis blocks, used ONLY by the Sampler and
// the preview renderer (`nava renderizar --sin-precision`). The precise path (src/, library nava_preciso) never links this file:
// the build makes a shared copy of nava_preciso with -Wl,--no-undefined, so a call from the precise path into anything defined here
// stops the build (the wall, docs/25).
#include "../synthesis.hh"
#include "nava/fmath.hh"
#include "../detail.hh"

#include <algorithm>
#include <stdexcept>
#include <cmath>
#include <complex>
#include <numbers>

namespace nava::detail {
namespace {
std::complex<double> polar1(double a) { double sn, cs; fm::sincos(a, sn, cs); return {cs, sn}; }   // own sin/cos (docs/24, B2)
const double kPi = std::numbers::pi;
const double kTwoPi = 2.0 * std::numbers::pi;
using Cx = std::complex<double>;

double lfo_value(LfoShape s, double phase) {
    const double p = phase - std::floor(phase);
    switch (s) {
        case LfoShape::Sine: return fm::sin(kTwoPi * p);
        case LfoShape::Triangle: return 4.0 * std::fabs(p - 0.5) - 1.0;
        case LfoShape::Square: return p < 0.5 ? 1.0 : -1.0;
        case LfoShape::Saw: return 2.0 * p - 1.0;
    }
    return 0.0;
}

double sinc(double x) { return x == 0.0 ? 1.0 : fm::sin(kPi * x) / (kPi * x); }
double dsinc(double x) {
    const double px = kPi * x;
    if (std::fabs(px) < 1e-2) return -kPi * px / 3.0 + kPi * px * px * px / 30.0;
    return (px * fm::cos(px) - fm::sin(px)) / (kPi * x * x);
}

const double kGlX[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
const double kGlW[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};

// Second-order response at angular frequency w (rad/s), cutoff w0, quality q.
Cx response(FilterKind k, double w, double w0, double q) {
    if (k == FilterKind::None) return Cx(1.0, 0.0);
    const Cx den(w0 * w0 - w * w, w * w0 / q);
    switch (k) {
        case FilterKind::LowPass: return Cx(w0 * w0, 0.0) / den;
        case FilterKind::HighPass: return Cx(-w * w, 0.0) / den;
        case FilterKind::BandPass: return Cx(0.0, w * w0 / q) / den;
        default: return Cx(1.0, 0.0);
    }
}
}  // namespace

struct SynthTone::Fast {
    double gain0 = 1.0, pan_l = 0.0, pan_r = 0.0;
    std::vector<double> specials;
    double grid = 0.0;                 // anchor spacing (s) of the pitch integral
    std::vector<double> j, g;          // integral and integrand at the anchors
};

const SynthTone::Fast& SynthTone::fast() const {
    std::call_once(fast_once_, [this] {
        auto F = std::make_shared<Fast>();
        const Tone& t = tone_;

    F->gain0 = fm::pow(10.0, t.volume_db / 20.0);
    F->pan_l = fm::cos((t.position + 1.0) * kPi / 4.0); F->pan_r = fm::sin((t.position + 1.0) * kPi / 4.0);
    const double end = dur_ + to_double(t.envelope.release);
    double lfo_max = 0.0;
    for (const Modulator& m : s_.mods) {
        if (m.is_lfo) {
            if (m.shape != LfoShape::Sine && m.frequency > 0)
                for (double x = 0.0; x <= end; x += 0.5 / m.frequency) F->specials.push_back(x);
            lfo_max = std::max(lfo_max, m.frequency);
        } else {
            const double a = to_double(m.env.attack), d = to_double(m.env.decay), r = to_double(m.env.release);
            for (double x : {0.0, std::min(a, dur_), std::min(a + d, dur_), dur_, dur_ + r}) F->specials.push_back(x);
        }
    }
    std::sort(F->specials.begin(), F->specials.end());
    if (has_pitch_) {
        // own grid in TIME (never the export rate): fine enough that a cubic Hermite of the integral is exact to ~1e-17
        F->grid = std::ldexp(1.0, -14);
        while (lfo_max * F->grid > 0.02) F->grid /= 2.0;
        const std::size_t n = static_cast<std::size_t>(end / F->grid) + 3;
        F->j.assign(n + 1, 0.0); F->g.assign(n + 1, 0.0);
        auto g = [&](double x) { return fm::exp2(mod_sum(Dest::Pitch, x) / 1200.0); };
        for (std::size_t i = 0; i <= n; ++i) F->g[i] = g(static_cast<double>(i) * F->grid);
        for (std::size_t i = 0; i < n; ++i) {
            const double a = static_cast<double>(i) * F->grid, b = a + F->grid;
            std::vector<double> cuts{a};
            for (double sp : F->specials) if (sp > a && sp < b) cuts.push_back(sp);
            cuts.push_back(b);
            double acc = 0.0;
            for (std::size_t c = 0; c + 1 < cuts.size(); ++c) {
                const double ctr = 0.5 * (cuts[c] + cuts[c + 1]), hw = 0.5 * (cuts[c + 1] - cuts[c]);
                // sub-intervals so that a fast LFO is resolved by the 8-point rule
                const int div = std::max(1, static_cast<int>(std::ceil(lfo_max * 2 * kPi * (2 * hw) / 2.0)));
                const double sh = hw / div;
                for (int dv = 0; dv < div; ++dv) {
                    const double cc = ctr - hw + (2 * dv + 1) * sh;
                    for (int q = 0; q < 4; ++q) acc += sh * kGlW[q] * (g(cc - sh * kGlX[q]) + g(cc + sh * kGlX[q]));
                }
            }
            F->j[i + 1] = F->j[i] + acc;
        }
    }
        fast_ = F;
    });
    return *fast_;
}

const std::vector<double>& SynthTone::specials() const { return fast().specials; }

double SynthTone::mod_sum(Dest d, double tau) const {
    double v = 0.0;
    for (const Modulator& m : s_.mods) {
        if (m.dest != d) continue;
        v += m.depth * (m.is_lfo ? lfo_value(m.shape, m.frequency * tau) : envelope_level(m.env, tau, dur_));
    }
    return v;
}

double SynthTone::phase_cycles(double tau) const {
    const double f0 = to_double(tone_.frequency);
    if (!has_pitch_) return f0 * tau;
    const double x = tau / fast().grid;
    std::size_t i = static_cast<std::size_t>(std::max(0.0, std::floor(x)));
    if (i + 1 >= fast().j.size()) i = fast().j.size() - 2;
    const double s = x - static_cast<double>(i);
    const double h00 = (1 + 2 * s) * (1 - s) * (1 - s), h10 = s * (1 - s) * (1 - s), h01 = s * s * (3 - 2 * s), h11 = s * s * (s - 1);
    return f0 * (h00 * fast().j[i] + h10 * fast().grid * fast().g[i] + h01 * fast().j[i + 1] + h11 * fast().grid * fast().g[i + 1]);
}

double SynthTone::gain(double tau) const { return has_vol_ ? fast().gain0 * fm::pow(10.0, mod_sum(Dest::Volume, tau) / 20.0) : fast().gain0; }

double SynthTone::gain_slope(double tau) const {
    if (!has_vol_) return 0.0;
    const double d = 1e-7;
    return (gain(tau + d) - gain(tau - d)) / (2.0 * d);
}

void SynthTone::pan(double tau, double& gl, double& gr) const {
    if (!has_pan_) { gl = fast().pan_l; gr = fast().pan_r; return; }
    const double pos = std::clamp(tone_.position + mod_sum(Dest::Position, tau), -1.0, 1.0);
    const double th = (pos + 1.0) * kPi / 4.0;
    gl = fm::cos(th); gr = fm::sin(th);
}

double SynthTone::osc(double tau, double band_hz, int k, double T, double e, double beta) const {
    const double f0 = to_double(tone_.frequency);
    const double pr = has_pitch_ ? fm::exp2(mod_sum(Dest::Pitch, tau) / 1200.0) : 1.0;
    const double fc = has_cut_ ? s_.cutoff_hz * fm::exp2(mod_sum(Dest::Cutoff, tau)) : s_.cutoff_hz;
    const double q = std::max(s_.resonance, 0.5);
    const double w0 = kTwoPi * std::clamp(fc, 5.0, 1e9);
    const double width = has_width_ ? std::clamp(s_.width + mod_sum(Dest::Width, tau), 0.05, 0.95) : s_.width;
    const double phase0 = phase_cycles(tau);
    const int U = std::max(1, s_.unison);
    const double norm = 1.0 / std::sqrt(static_cast<double>(U));
    const bool filt = s_.filter != FilterKind::None;

    // first-order integral of a slowly varying coefficient C(t) = e(t) H(t) against the symmetric kernel:
    //   C S(f) - i S'(f) (beta H + e H')   (S = sinc^k, S' its derivative in omega); k = 0 is just e H.
    const bool sweep = has_cut_ && k > 0 && filt;
    const double dt_h = 1e-7;
    const double w0p = sweep ? kTwoPi * std::clamp(s_.cutoff_hz * fm::exp2(mod_sum(Dest::Cutoff, tau + dt_h)), 5.0, 1e9) : 0.0;
    const double w0m = sweep ? kTwoPi * std::clamp(s_.cutoff_hz * fm::exp2(mod_sum(Dest::Cutoff, tau - dt_h)), 5.0, 1e9) : 0.0;
    auto coefficient = [&](double f) {
        const Cx H = filt ? response(s_.filter, kTwoPi * f, w0, q) : Cx(1.0, 0.0);
        if (k == 0) return H * e;
        const double x = f * T;
        const double sc = sinc(x);
        const double S = fm::pow(sc, k);
        const double dS = k * fm::pow(sc, k - 1) * dsinc(x) * T / kTwoPi;
        Cx dH(0.0, 0.0);
        if (sweep) dH = (response(s_.filter, kTwoPi * f, w0p, q) - response(s_.filter, kTwoPi * f, w0m, q)) / (2.0 * dt_h);
        return H * (e * S) + Cx(0.0, -dS) * (H * beta + dH * e);
    };

    double total = 0.0;
    for (int c = 0; c < U; ++c) {
        const double cents = U == 1 ? 0.0 : -s_.detune_cents + 2.0 * s_.detune_cents * c / (U - 1);
        const double ratio = fm::exp2(cents / 1200.0);
        const double off = c == 0 ? 0.0 : std::fmod(c * 0.6180339887498949, 1.0);
        const long double cyc = static_cast<long double>(ratio) * phase0 + off;
        const double ph = static_cast<double>(cyc - std::floor(cyc));
        const double fi = f0 * ratio * pr;  // instantaneous fundamental of this copy
        double nmax = std::floor((band_hz - 1e-9) / fi);
        if (s_.wave == Wave::Sine) nmax = std::min(nmax, 1.0);
        const long nmx = static_cast<long>(std::clamp(nmax, 0.0, 4.0e6));
        const Cx z1 = polar1(kTwoPi * ph);
        Cx z = z1, wd = polar1(kTwoPi * width), wz = wd;
        double part = 0.0;
        for (long n = 1; n <= nmx; ++n) {
            if ((n & 31) == 0) {  // re-seed the recurrences: error stays at a few ulp for any number of harmonics
                z = polar1(kTwoPi * std::fmod(static_cast<double>(n) * ph, 1.0));
                wz = polar1(kTwoPi * std::fmod(static_cast<double>(n) * width, 1.0));
            }
            double A = 0.0, B = 0.0;
            switch (s_.wave) {
                case Wave::Sine: B = 1.0; break;
                case Wave::Saw: B = -2.0 / (kPi * static_cast<double>(n)); break;
                case Wave::Square:
                    A = 2.0 * wz.imag() / (kPi * static_cast<double>(n));
                    B = 2.0 * (1.0 - wz.real()) / (kPi * static_cast<double>(n));
                    break;
                case Wave::Triangle:
                    if (n & 1) A = 8.0 / (kPi * kPi * static_cast<double>(n) * static_cast<double>(n));
                    break;
            }
            if (A != 0.0 || B != 0.0) {
                const double f = fi * static_cast<double>(n);
                part += std::imag(Cx(B, A) * coefficient(f) * z);
            }
            z *= z1; wz *= wd;
        }
        if (s_.wave == Wave::Square) {  // the series has a constant term 2d - 1; it only passes a low-pass
            part += (2.0 * width - 1.0) * coefficient(0.0).real();
        }
        total += part * norm;
    }
    if (s_.sub > 0.0) {
        const double fsub = 0.5 * f0 * pr;
        if (fsub < band_hz) {
            const long double cyc = 0.5L * phase0;
            const double ph = static_cast<double>(cyc - std::floor(cyc));
            total += s_.sub * std::imag(coefficient(fsub) * polar1(kTwoPi * ph));
        }
    }
    return total;
}


std::vector<std::pair<double, double>> SynthTone::band_steps(double band_hz) const {
    std::vector<std::pair<double, double>> out;
    if (!has_pitch_) return out;   // constant pitch: a constant number of harmonics
    const int U = std::max(1, s_.unison);
    const double f0 = to_double(tone_.frequency);
    std::vector<double> ratio(U);
    for (int c = 0; c < U; ++c) ratio[c] = fm::exp2((U == 1 ? 0.0 : -s_.detune_cents + 2.0 * s_.detune_cents * c / (U - 1)) / 1200.0);
    auto harmonics = [&](double fi) {   // the same rule as nlimit in osc_block_begin
        double nm = std::floor((band_hz - 1e-9) / fi);
        if (s_.wave == Wave::Sine) nm = std::min(nm, 1.0);
        return static_cast<long>(std::clamp(nm, 0.0, 4.0e6));
    };
    const double end = dur_ + to_double(tone_.envelope.release), dt = 0.5 * fast().grid;
    std::vector<long> prev(static_cast<std::size_t>(U) + 1), cur(prev.size());
    for (std::size_t k = 0;; ++k) {
        const double tau = static_cast<double>(k) * dt;
        const double pr = fm::exp2(mod_sum(Dest::Pitch, tau) / 1200.0);
        for (int c = 0; c < U; ++c) cur[static_cast<std::size_t>(c)] = harmonics(f0 * ratio[static_cast<std::size_t>(c)] * pr);
        cur[static_cast<std::size_t>(U)] = (s_.sub > 0.0 && 0.5 * f0 * pr < band_hz) ? 1 : 0;
        if (k > 0 && cur != prev) {
            const double a = tau - dt;
            if (!out.empty() && a <= out.back().second) out.back().second = tau; else out.emplace_back(a, tau);
        }
        prev = cur;
        if (tau > end) break;
    }
    return out;
}

}  // namespace nava::detail
