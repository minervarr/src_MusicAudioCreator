// The digital synthesizer, precise path (docs/28): its voices in double-double for the faithful references.
#pragma once
#include "src/instrumento.hh"

namespace nava::inst {
void sinte_voces_precisas(const Document& doc, VocesPrecisas& out);
// The synthesizer's own atan2 for x > 0 (its own copy: nothing shared between instruments, msg 115). Exposed for the tests.
Dd sinte_atan2_dd(const Dd& y, const Dd& x);
}  // namespace nava::inst
