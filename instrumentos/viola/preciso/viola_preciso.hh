// The digital viola, precise path (docs/26): its voices in double-double for the faithful references.
#pragma once
#include "src/instrumento.hh"

namespace nava::inst {
void viola_voces_precisas(const Document& doc, VocesPrecisas& out);
// The viola's own atan2 for x > 0 (two angle halvings and the Taylor series; IEEE basic operations only). Exposed for the tests.
Dd viola_atan2_dd(const Dd& y, const Dd& x);
}  // namespace nava::inst
