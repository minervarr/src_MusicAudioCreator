// Stream of the master's value for an export: "give me the input u_n of frames n..m" for ANY rate.
//
// u_n = integral of x(t) K(t - n/fs) dt, with K the cardinal B-spline of order `kernel` (width kernel/fs, area 1).
// kernel = 0 is the point value x(n/fs) (the plain sample of the function, no droop, same numbers as render()).
// kernel >= 1 integrates the function exactly over the window, so nothing above the rate is folded back into the
// band (docs/16 sec. 4.1). Inside one linear stretch of an envelope the integral has a closed form
// (sinc^k and its derivative); windows that touch an envelope corner are integrated by Gauss-Legendre on each smooth
// piece. Phase is exact (integers) for any time. No state: any range, any order, safe to call from many threads.
#pragma once
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "nava/document.hh"
#include "nava/precision.hh"

namespace nava {

struct SamplerOptions {
    int kernel = 0;        // B-spline order, 0..8
    double band_hz = 0.0;  // harmonics at or above are left out of THIS export (0: rate / 2), with a warning
};

class Sampler {
public:
    Sampler(const Document& doc, std::uint32_t rate, const SamplerOptions& opts = {});
    ~Sampler();
    std::uint32_t rate() const;
    // Frames until the last tone (with its release) has ended, plus the half window of the kernel.
    std::uint64_t frames() const;
    const std::vector<std::string>& warnings() const;
    // Overwrites left[0..count) and right[0..count) with u_n of frames first..first+count-1.
    void eval(std::uint64_t first, std::uint64_t count, double* left, double* right) const;
    // Double-double evaluation (~106 bits, ~1e-32) for integer PCM wider than 53 bits (docs/18, precision ladder). It covers the
    // function's own value (kernel 0): classic harmonic tones and the continuous synthesis blocks (SynthTone::value_dd, checked
    // against an independent 90-digit oracle in tests/synth_dd_test.cc). Kernel >= 1 is not covered and supports_precise() says so
    // (the exporter then falls back to double and warns).
    bool supports_precise() const;
    void eval_precise(std::uint64_t first, std::uint64_t count, Dd* left, Dd* right) const;
    // The same in two steps (begin computes, end copies the result out).
    struct Pending;
    std::shared_ptr<Pending> eval_begin(std::uint64_t first, std::uint64_t count) const;
    void eval_end(const std::shared_ptr<Pending>& p, double* left, double* right) const;
private:
    struct Impl;
    std::unique_ptr<Impl> p_;
};

// Value of the cardinal B-spline of order k (support [0, k], area 1). Exposed for the tests.
double bspline(int k, double x);

}  // namespace nava
