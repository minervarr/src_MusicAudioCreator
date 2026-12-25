// WAV output of any bit depth and rate. NOTHING here clips: a value outside [-1, 1] in an integer format is an error
// (std::domain_error); the caller applies the constant, declared gain first (author's msg 68).
#pragma once
#include <cstdint>
#include <ostream>
#include <random>
#include <span>

#include "nava/precision.hh"

namespace nava {

struct WavFormat {
    int bits = 24;            // integer: 1..64 (stored left-justified in whole bytes); float: 32 or 64
    bool is_float = false;
};

// Stereo WAV writer. The total number of frames must be known up front (header first). Uses RIFF below 4 GiB of data
// and RF64 above, so the file size is never a ceiling. Throws std::invalid_argument for impossible formats.
class WavWriter {
public:
    WavWriter(std::ostream& os, std::uint32_t rate, WavFormat fmt, std::uint64_t frames);
    // Writes interleaved L,R frames (gain applied first). Throws std::domain_error if an integer sample would exceed
    // full scale (never clipped) and std::length_error if more frames are written than announced.
    void write(std::span<const double> interleaved, double gain = 1.0);
    // Integer formats only: the same, from double-double values (~106 bits), so that widths above 53 bits keep real information.
    // Full scale is 2^(bits-1) - 1 as in write(); a value beyond it throws, never clips.
    void write_precise(std::span<const Dd> interleaved, Dd gain);
    // Already-rounded interleaved L,R words (the faithful PCM rounds with certainty itself): integer formats take the sample as a
    // two's-complement integer in [-(2^(bits-1) - 1), 2^(bits-1) - 1] (checked, never clipped); float formats take the bit pattern
    // of the float (32) or double (64).
    void write_codes(std::span<const std::uint64_t> words);
    std::uint64_t written() const { return written_; }
    // Integer formats only (msg 87): TPDF dither in THIS file, never in the master. Before rounding, each sample gets
    // r1 - r2 steps of the last bit (r1, r2 independent uniform in [0, 1): triangular, zero mean, +-1 step), so the rounding
    // error becomes steady noise that does not follow the music and nothing below the last bit is cut off. The sequence is
    // fixed by `seed` (the same file every run). A dithered value beyond full scale throws (never clips): the caller leaves
    // one step of room (dither_room()).
    void set_dither(std::uint64_t seed);
    // Full scale minus one step: the largest |value| that can never exceed full scale once dithered.
    static double dither_room(int bits) { const double s = static_cast<double>((1ull << (bits - 1)) - 1ull); return (s - 1.0) / s; }
private:
    std::ostream& os_;
    WavFormat fmt_;
    int bytes_;
    std::uint64_t frames_, written_ = 0;
    bool dither_ = false;
    std::mt19937_64 rng_;
};

// 24-bit stereo WAV from interleaved doubles; throws std::domain_error instead of clamping.
void write_wav24(std::ostream& os, std::span<const double> interleaved_stereo, std::uint32_t rate);
}
