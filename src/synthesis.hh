// Continuous synthesis blocks (format version 1), phase 3 of docs/18. EVERY block is a function of time:
//   x(t) = gain(t) * env(t) * 1/sqrt(U) * sum_copies sum_n  Im[ c_n H(n f(t); fc(t)) e^{ i 2 pi n Phi_c(t) } ]  (+ sub)
// - wave: the COMPLETE Fourier series of saw / square(width) / triangle / sine (infinite); the export cuts at its band.
// - unison: U copies detuned linearly from -d to +d cents, each 1/sqrt(U); sub: sine one octave below.
// - pitch modulators: the phase is the exact integral of the instantaneous frequency (own grid in time, Hermite).
// - filter: the 2nd-order response H(i w; fc, Q) evaluated at each harmonic's instantaneous frequency (instant response;
//   no transient, no state, no sample grid). Cutoff moves with lfo / curve (octaves).
// Nothing here knows a sample rate: the caller asks for a time.
#pragma once
#include <cstddef>
#include <vector>

#include <memory>
#include <mutex>
#include <vector>
#include "nava/document.hh"
#include "nava/precision.hh"

namespace nava::detail {


// TWO PATHS, ONE DEFINITION (docs/25). The constructor and the *_dd members (synthesis.cc, synthesis_dd.cc) belong to the PRECISE
// library. The 53-bit members (osc, band_steps, gain, gain_slope, pan, specials, mod_sum, phase_cycles and their tables) are defined
// ONLY in sin_precision/synthesis_rapida.cc, library nava_sin_precision: the precise code cannot call them (the build checks it).
class SynthTone {
public:
    SynthTone(const Tone& t, double tone_dur);
    // Sum of the oscillator block at relative time tau (s), weighted by w = e*S - i*beta*dS/dw per harmonic
    // (exact integral against a symmetric kernel of width k/fs for slowly varying e; k = 0 is the plain value).
    // `band_hz`: harmonics whose instantaneous frequency is at or above it are left out of this export.
    double osc(double tau, double band_hz, int k, double T, double e, double beta) const;
    // Intervals of the tone's own time (seconds) in which the number of harmonics kept under `band_hz` changes (some voice or the sub-oscillator
    // crosses the export band while the pitch moves). The harmonic count is a step in time, so the own-grid mode must not interpolate across them.
    // The pitch is sampled on half the tone's own pitch grid (fine enough that it cannot cross and come back inside one step, to ~1 cent).
    std::vector<std::pair<double, double>> band_steps(double band_hz) const;
    double gain(double tau) const;                 // gain0 * 10^(volume mods / 20)
    double gain_slope(double tau) const;           // d gain / d tau
    void pan(double tau, double& gl, double& gr) const;
    // Times (s, relative to the tone start) where a modulator is not smooth: windows touching them are integrated.
    const std::vector<double>& specials() const;
    bool pitch_mod() const { return has_pitch_; }
    bool pan_mod() const { return has_pan_; }      // false: the pan does not depend on time (pan() ignores tau)

    // ---- The SAME definition at kernel 0 (the plain value of the function) in double-double, ~1e-32 (docs/20, section "doble-doble").
    // Used for PCM wider than 53 bits. tau is exact (a rational of seconds converted once); nothing here rounds to 53 bits.
    // The pitch integral is solved on panels of an own time grid (never the export rate) by Chebyshev interpolation of the
    // integrand, each panel checked at test points and split until the error is below 3e-30.
    Dd value_dd(Dd tau, double band_hz, Dd e) const;   // osc(tau, band, k = 0, e) with weight e per harmonic
    Dd gain_dd(Dd tau) const;
    void pan_dd(Dd tau, Dd& gl, Dd& gr) const;
    Dd phase_cycles_dd(Dd tau) const;                  // f0 * integral_0^tau 2^(P(s)/1200) ds, to ~1e-30 cycles
    Dd mod_sum_dd(Dest d, Dd tau) const;
    std::size_t dd_panels() const;                     // number of panels of the pitch integral (diagnostics, tests)

    // ---- The COMPLETE function (every harmonic, no band; docs/21 point 1), in double-double, by closed form (src/synthesis_complete.cc).
    // The infinite series sum_n Im[c_n H(n w) e^{i 2 pi n phi}] of a copy is, at each instant, the periodic steady state of the second-order
    // filter H driven by the wave drawn as it is (a ramp that jumps, a step, a zigzag): an exact integral of exponentials times polynomials
    // over one period, written in closed form. Nothing is summed harmonic by harmonic and nothing is cut.
    // Returns the mono value (before the pan) with weight e (envelope times gain), like value_dd(tau, infinite band, e).
    // `cond` (optional) receives a bound of the relative loss of digits of the closed form (1 when well conditioned).
    // `phase_err` (optional) receives a bound of the error caused by the phase being known only to double-double (~1e-32 cycles times
    // its size): |dx/dphase| times that uncertainty, already multiplied by |e|.
    Dd complete_dd(Dd tau, Dd e, double* cond = nullptr, double* phase_err = nullptr) const;
    // Times (tone time, s) in (tau0, tau1] where some copy's wave jumps or bends (phase crossing the wave's corners): the function
    // is smooth between them. Found by Newton on the exact phase, to the precision of the time itself.
    // In bit-offset coordinates: tau = base + th * inv_fs for th in (th0, th1]; returns the th of each break (precision of th itself).
    // `unc` (optional) receives, per break, how far (in th units) the true break may be from the returned one: the phase is known to
    // double-double only, so the instant where it crosses a corner is known to that uncertainty divided by the phase's speed.
    void wave_breaks_dd(Dd base, Dd inv_fs, Dd th0, Dd th1, std::vector<Dd>& out, std::vector<double>* unc = nullptr) const;
    // Size of the jump of the function at one wave break, per unit of weight e (2 / sqrt(U) for a saw or square heard unfiltered or
    // through a high-pass, whose high frequencies pass whole; 0 where the output only bends).
    double jump_size() const;
    // Times (tone time, s) where a modulator is not smooth (non-sine LFO half periods, curve corners), exact in double-double.
    const std::vector<Dd>& specials_dd() const;
private:
    struct DdTables;
    const DdTables& dd_tables() const;
    mutable std::once_flag dd_once_;
    mutable std::shared_ptr<DdTables> dd_;
    mutable std::once_flag specials_once_;
    mutable std::vector<Dd> specials_dd_;
    // ---- sin precision only (sin_precision/synthesis_rapida.cc), built on first use
    struct Fast;
    const Fast& fast() const;
    mutable std::once_flag fast_once_;
    mutable std::shared_ptr<const Fast> fast_;
    double mod_sum(Dest d, double tau) const;
    double phase_cycles(double tau) const;         // f0 * integral_0^tau 2^(P(s)/1200) ds
    // ---- the definition (both paths)
    Tone tone_;
    Synth s_;
    double dur_;
    bool has_pitch_ = false, has_cut_ = false, has_width_ = false, has_vol_ = false, has_pan_ = false;
};

}  // namespace nava::detail
