// The continuous synthesis blocks: the DEFINITION shared by both paths (parameters and flags). The precise evaluation is in
// synthesis_dd.cc; the 53-bit preview evaluation lives apart in sin_precision/synthesis_rapida.cc and is never linked into
// the precise library (docs/25).
#include "synthesis.hh"
#include "detail.hh"

namespace nava::detail {

SynthTone::SynthTone(const Tone& t, double tone_dur) : tone_(t), s_(t.synth), dur_(tone_dur) {
    for (const Modulator& m : s_.mods) {
        has_pitch_ |= m.dest == Dest::Pitch; has_cut_ |= m.dest == Dest::Cutoff; has_width_ |= m.dest == Dest::Width;
        has_vol_ |= m.dest == Dest::Volume; has_pan_ |= m.dest == Dest::Position;
    }
}

}  // namespace nava::detail
