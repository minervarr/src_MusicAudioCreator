// Native DSD: noise-shaping loop design (own derivation, docs/16), the 1-bit modulator and the DSF writer.
// The input of the loop is ALWAYS a value computed from the continuous function (never a PCM file, msg 37).
// Precision of the loop arithmetic is a parameter (T = double or long double), never a fixed ceiling (msg 75).
#pragma once
#include <cmath>
#include <complex>
#include <cstdint>
#include <ostream>
#include <span>
#include <string>
#include <vector>

namespace nava {

// One biquad of the noise transfer function H = prod (1 + b1 z^-1 + b2 z^-2) / (1 + a1 z^-1 + a2 z^-2).
// An order-1 section has b2 = a2 = 0.
template <class T> struct Section { T b1, b2, a1, a2; };

template <class T> struct LoopDesign {
    std::vector<Section<T>> sections;
    std::vector<T> a, b;     // expanded polynomials (monic in z^-1), only for tests and the direct form
    T cutoff = 0;            // rad/sample of the Butterworth poles that gives max|H| = h_inf
    T h_inf_real = 0;        // max|H| measured on the design grid
    int order = 0;
};

// order: 1..15 (7 default). zeros_band_hz = 0 puts every zero at DC; > 0 spreads them over [0, band] (Legendre roots,
// minimum integrated noise in that band). h_inf: the max|H| the design aims at (default 1.4, decided by the author).
// Throws std::invalid_argument on impossible input.
template <class T> LoopDesign<T> design_loop(int order, double fs, double zeros_band_hz, double h_inf = 1.4);

// |H(e^{j theta})| of a design (for reports and tests).
template <class T> double loop_gain(const LoopDesign<T>& d, double theta);

// The 1-bit modulator in cascade form (transposed direct form II). Streaming: feed u_n, get the bit.
// The loop is unstable above |s| = limit; then step() reports it and the caller decides (nothing is reset silently).
// alignas(64) and inline state: the left and right channels of one candidate are modulated by DIFFERENT threads, and states that
// shared a cache line (adjacent members, consecutive small heap blocks) made every step ping-pong the line between cores.
template <class T> class alignas(64) SigmaDelta {
public:
    // python_sum: sum the states like CPython >= 3.12 `sum()` (Neumaier compensation), ONLY to prove bit-for-bit
    // equality with tools/modulador/modular.py; production uses the plain sum.
    explicit SigmaDelta(const LoopDesign<T>& d, double s_limit = 60.0, bool python_sum = false);
    // Returns the bit (true = +1). If |s| > limit, sets unstable() and returns false without changing the state.
    inline bool step(double u);
    bool unstable() const { return unstable_; }
    double max_s() const { return max_s_; }
    std::uint64_t steps() const { return n_; }
private:
    static constexpr std::size_t kMaxSections = 8;   // order 15 -> 8 sections
    Section<T> sec_[kMaxSections];
    std::size_t ns_ = 0;
    T python_sum_states() const;   // CPython-compatible sum of the states (only to prove bit equality with the Python model)
    T z1_[kMaxSections] = {}, z2_[kMaxSections] = {};
    double limit_, max_s_ = 0.0;
    bool unstable_ = false, py_sum_ = false;
    std::uint64_t n_ = 0;
};

// Same loop in direct form (docs/16, modular.py `modular`): only used to prove bit-for-bit equality with the Python model.
template <class T> class SigmaDeltaDirect {
public:
    explicit SigmaDeltaDirect(const LoopDesign<T>& d, double s_limit = 60.0, bool python_sum = false);
    bool step(double u);
    bool unstable() const { return unstable_; }
private:
    std::vector<T> c_, ak_, eh_, sh_;
    double limit_;
    bool unstable_ = false, py_sum_ = false;
};

// Packed bit stream, bit 0 of byte 0 = first bit (DSF order, LSB first).
class alignas(64) BitStream {
public:
    void push(bool one) {
        if ((n_ & 7) == 0) bytes_.push_back(0);
        if (one) bytes_.back() |= static_cast<std::uint8_t>(1u << (n_ & 7));
        ++n_;
    }
    std::uint64_t size() const { return n_; }
    bool operator[](std::uint64_t i) const { return (bytes_[i >> 3] >> (i & 7)) & 1; }
    const std::vector<std::uint8_t>& bytes() const { return bytes_; }
    void clear() { bytes_.clear(); n_ = 0; }
    void reserve_bits(std::uint64_t n) { bytes_.reserve((n + 7) / 8); }
private:
    std::vector<std::uint8_t> bytes_;
    std::uint64_t n_ = 0;
};

// DSF (Sony DSD stream file) stereo: both channels with the same number of bits (a multiple of 8 is padded with zeros
// in the file; the sample count field is authoritative). Throws std::invalid_argument if lengths differ.
void write_dsf(std::ostream& os, const BitStream& left, const BitStream& right, std::uint32_t dsd_rate_hz);
// DSDIFF (.dff, Philips DSD Interchange File Format 1.5) stereo, uncompressed: the SAME bits as write_dsf in another container
// (big-endian chunks FRM8/FVER/PROP(FS, CHNL, CMPR, ABSS, LSCO)/DSD; data interleaved byte by byte L, R, first bit in the MSB).
// A partial last byte is completed with the idle pattern 0x69, as in the DSF.
void write_dff(std::ostream& os, const BitStream& left, const BitStream& right, std::uint32_t dsd_rate_hz);

template <class T> inline bool SigmaDelta<T>::step(double u) {
    T s = 0;
    if (py_sum_) s = python_sum_states();
    else for (std::size_t i = 0; i < ns_; ++i) s += z1_[i];
    const double sd = static_cast<double>(s);
    if (sd > limit_ || sd < -limit_) {
        unstable_ = true;
        max_s_ = std::max(max_s_, std::fabs(sd));
        return false;
    }
    if (std::fabs(sd) > max_s_) max_s_ = std::fabs(sd);
    const T w = static_cast<T>(u) + s;
    const bool one = w >= 0;
    T x = (one ? T(1) : T(-1)) - w;
    for (size_t i = 0; i < ns_; ++i) {
        const Section<T>& c = sec_[i];
        const T out = x + z1_[i];
        z1_[i] = c.b1 * x - c.a1 * out + z2_[i];
        z2_[i] = c.b2 * x - c.a2 * out;
        x = out;
    }
    ++n_;
    return one;
}


}  // namespace nava
