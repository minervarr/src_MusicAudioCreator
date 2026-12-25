// SIN PRECISION (the preview path, `nava renderizar --sin-precision`; docs/25). "Give me frames n..m of both channels at this rate":
// the function read at each sample instant in 53 bits, harmonics left out at the rate's half, nothing certified. For LISTENING
// soon, never an export: it lives in the library nava_sin_precision, which the precise path cannot call (the build checks it).
#pragma once
#include <cstdint>
#include <ostream>
#include <span>
#include <string>
#include <vector>

#include "nava/document.hh"

namespace nava {

struct RenderReport { std::vector<std::string> warnings; };

// The master has NO band limit: it holds every harmonic the file declares (author's msg 69-73). The band is a
// property of the EXPORT format: harmonics at or above `band_hz` are left out of that export and warned about.
// band_hz = 0 means the format's own ceiling, sample_rate / 2 (PCM). Two rates given the same band_hz are samples
// of the same function (guarded by tests/synth_test.cc).
struct RenderOptions { double band_hz = 0.0; };

// out.size() must be 2*frame_count (interleaved L,R). Any range, any order, no hidden state.
RenderReport render(const Document& doc, std::uint32_t sample_rate, std::uint64_t first_frame,
                    std::uint64_t frame_count, std::span<double> out, const RenderOptions& opts);
RenderReport render(const Document& doc, std::uint32_t sample_rate, std::uint64_t first_frame,
                    std::uint64_t frame_count, std::span<double> out);

// The preview WAV (24-bit integer stereo), MARKED inside the file as SIN PRECISION (a LIST/INFO chunk: ICMT = kPreviewMark + `note`,
// ISFT = the program), so it can never pass for an export (`nava info x.wav` tells). `gain` (<= 1) is the constant declared gain
// applied first; a value beyond full scale after it throws std::domain_error (never clipped). No dither.
inline constexpr const char* kPreviewMark = "SIN PRECISION: vista previa para escuchar, NO es una exportacion de nava";
void write_preview_wav24(std::ostream& os, std::span<const double> interleaved, std::uint32_t rate, double gain, const std::string& note);
// The constant gain (dB, <= 0) a preview needs so that no SAMPLE exceeds full scale: 0 when the sample peak fits; otherwise rounded
// up to 0.01 dB plus 0.01 dB. (The preview does not look between samples: declared.)
double preview_gain_db(std::span<const double> interleaved);

// Frames until the last tone (including its release) has ended.
std::uint64_t duration_frames(const Document& doc, std::uint32_t sample_rate);

}  // namespace nava
