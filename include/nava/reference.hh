// The faithful reference of the DSD input (docs/21, point 1; author's msgs 89-90).
//
// u_n = integral of x(t) B_k(t - n + k/2) dt   (t in bits, B_k the cardinal B-spline of order k, area 1)
// where x is the COMPLETE function of the .nava: every listed harmonic of a classic tone and, for the continuous synthesis, the whole
// series in closed form (SynthTone::complete_dd), with no band of any format. Everything is computed in double-double:
//  - the window of each bit is cut exactly where the function jumps or bends (envelope corners as exact rationals, modulator corners,
//    the instants where a wave jumps, found on the exact phase);
//  - each smooth piece is integrated by Gauss-Legendre with 16 nodes and checked against 11 nodes; a piece whose two results differ by
//    more than the tolerance is halved again (the difference is kept as the error bound of that piece);
//  - the value handed to the modulator is the double NEAREST to the exact integral, and only if the error bound leaves no doubt about
//    which double that is (certified rounding). If it cannot be certain even at the finest tolerance (the exact value within its bound
//    of a midpoint between two doubles, or exactly 0 by symmetry), the value is this code's own result for that bit alone at the
//    finest tolerance: deterministic, within its bound, and counted (ReferenceStats::uncertain) so the export declares it.
// The time it takes is not limited (msg 90): this is the file every faster path must reproduce bit for bit.
#pragma once
#include <cstdint>
#include <functional>
#include <memory>
#include <vector>

#include "nava/document.hh"
#include "nava/precision.hh"

namespace nava {

struct ReferenceStats {
    std::uint64_t pieces = 0;       // smooth pieces integrated
    std::uint64_t halvings = 0;     // pieces halved because the two rules disagreed
    std::uint64_t retried = 0;      // values recomputed at the finest tolerance to certify their rounding
    double worst_bound = 0.0;       // largest error bound of a value (absolute)
    std::uint64_t uncertain = 0;    // values whose rounding could not be certified even at the finest tolerance (see eval())
    double uncertain_gap = 0.0;     // their largest error bound (absolute)
};

class ReferenceDsd {
public:
    // kernel: B-spline order, 1..8 (DSD uses 3).
    ReferenceDsd(const Document& doc, std::uint32_t fs, int kernel);
    ~ReferenceDsd();
    std::uint32_t rate() const;
    std::uint64_t frames() const;   // the same count as Sampler::frames()
    // Certified doubles of u_n for frames first .. first + count - 1 (see the header comment for the rare uncertain ones).
    void eval(std::uint64_t first, std::uint64_t count, double* left, double* right, ReferenceStats* stats = nullptr) const;
    // The double-double values and their error bounds at tolerance `tol` (absolute, per piece). For tests and for eval().
    void eval_dd(std::uint64_t first, std::uint64_t count, double tol, Dd* left, Dd* right, double* bound_l, double* bound_r,
                 ReferenceStats* stats = nullptr) const;
    // Brute-force weighted integral of the complete function (phase 2 of docs/21: the ideal curve through a perfect low-pass, docs/23).
    // For outputs j = 0 .. count-1: out_j = sum over intervals i = lo .. hi of the integral over [i + c0, i + c0 + 1] (t in bits) of
    // x(t) w_j(t) dt, where weights(i, th, w) writes w_0 .. w_{count-1} at position i + th (th a small offset, so the caller keeps the
    // integer part exact). The same exact cuts as eval_dd; Gauss-Legendre 16 against 11 on each piece, halved while any output of
    // the piece differs by more than tol. Accumulated in double-double. Slow on purpose: a measuring tool, not an export path.
    void integrate(std::int64_t lo, std::int64_t hi, std::size_t count,
                   const std::function<void(std::int64_t i, double th, double* w)>& weights, double tol, Dd* left, Dd* right,
                   ReferenceStats* stats = nullptr) const;
    // Taylor moments of the complete function on each interval (kernel 1 only: interval i spans [i - 1/2, i + 1/2]):
    // m[(i - lo) * (D + 1) + d] = integral over th in [-1/2, 1/2] of x(i + th) th^d dth, d = 0..D, for i = lo .. hi, with the same exact
    // cuts as eval_dd and Gauss-Legendre 16 against 11 (halved while any moment of a piece differs by more than tol). err[i - lo]
    // bounds the error of every moment of interval i (rule difference plus double-double arithmetic); mass[i - lo] is the integral of
    // |left| + |right| over it (for the truncation bound of the caller). Used by ReferencePcm.
    void moments(std::int64_t lo, std::int64_t hi, int D, double tol, Dd* ml, Dd* mr, double* err, double* mass,
                 ReferenceStats* stats = nullptr) const;
    // The point value of the complete function at absolute bit position i + th (tests; th is an offset in bits).
    void value_at(std::int64_t i, Dd th, Dd& left, Dd& right) const;
private:
    struct Impl;
    std::unique_ptr<Impl> p_;
};

// The faithful PCM (docs/21 point 2; docs/23). Sample n of a PCM at rate fs is
//   y(n) = integral of x(t) h(n - t) dt      (t in samples)
// where x is the COMPLETE function (as in ReferenceDsd) and h the low-pass at fs/2 chosen by MEASURING against brute force
// (tools/medidas/borde_de_banda.cc): the sinc of fs/2 times a Kaiser window, h(s) = sinc(s) (I0(beta sqrt(1 - (s/N)^2)) - 1) /
// (I0(beta) - 1), beta = 30, N = 20000 samples, at any rate. The window is the entire function written above (its series), and it
// covers whole intervals: interval i (= [i - 1/2, i + 1/2]) counts for sample n when |n - i| <= N.
// Computed exactly: on each interval the Taylor moments of x (ReferenceDsd::moments, double-double), times the exact Taylor
// coefficients of h(n - i - th) in th, to degree kDegree; the truncation is bounded ((pi + beta/N)/2)^(D+1)/(D+1)!, about 1e-33 per
// unit of the function's mass). Every sample comes with an error bound, so the exporter rounds it to the format's grid with
// certainty. The output starts N samples BEFORE the .nava's time 0 and ends N samples after its last sound: the pre- and
// post-echoes of the perfect low-pass are kept (nothing is lost).
class ReferencePcm {
public:
    static constexpr int kHalfWidth = 20000;
    static constexpr double kBeta = 30.0;
    static constexpr int kDegree = 34;
    ReferencePcm(const Document& doc, std::uint32_t fs);
    ~ReferencePcm();
    std::uint32_t rate() const;
    std::int64_t first_sample() const;   // -kHalfWidth: the file's frame 0 is this sample
    std::uint64_t frames() const;        // samples first_sample() .. last sample whose window touches a sound
    // y and its error bound for samples n0 .. n0 + count - 1 (absolute sample numbers; frame f is sample first_sample() + f).
    // Thread-safe; it computes the moments it needs (count + 2N intervals): call it with large counts, or split the moments with
    // moments_for() + combine().
    void eval(std::int64_t n0, std::size_t count, Dd* left, Dd* right, double* bound, ReferenceStats* stats = nullptr) const;
    // The two steps of eval, for an exporter that shares the moments of a large block between threads.
    struct Moments { std::int64_t lo = 0; std::size_t n = 0; std::vector<Dd> l, r; std::vector<double> err, mass; };
    void moments_for(std::int64_t lo, std::int64_t hi, Moments& m, ReferenceStats* stats = nullptr) const;   // intervals lo .. hi
    // The same in parts: allocate for intervals lo .. hi, then fill sub-ranges (from different threads: they do not overlap).
    void moments_alloc(std::int64_t lo, std::int64_t hi, Moments& m) const;
    // tol: Gauss-Legendre tolerance per piece (1e-27 for the first pass; 1e-31 to refine samples whose bound is too wide for the f64 grid)
    void moments_part(std::int64_t a, std::int64_t b, Moments& m, ReferenceStats* stats = nullptr, double tol = 1e-27) const;
    void combine(const Moments& m, std::int64_t n0, std::size_t count, Dd* left, Dd* right, double* bound) const;
    // h(k - th) from the stored Taylor coefficients, |k| <= N, |th| <= 1/2 (tests).
    Dd kernel(std::int64_t k, double th) const;
    // The whole row h(k - th), k = -N .. N, into out[0 .. 2N] (|th| <= 1/2); each value is within kernel_truncation() of the exact h.
    // Used to rebuild the function BETWEEN certified samples (the inter-sample peak of an integer export, docs/25).
    void kernel_row(double th, Dd* out) const;
    double kernel_truncation() const;
private:
    struct Impl;
    std::unique_ptr<Impl> p_;
};

}  // namespace nava

