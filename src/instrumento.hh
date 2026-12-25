// The precise side of a digital instrument (docs/26): what the faithful references (src/reference.cc) walk through.
// Each instrument lives in instrumentos/<name>/ with its own code (author's msg 115: nothing shared between instruments); this
// header is only the seam the reference sees. Everything here is double-double; nothing knows a sample rate.
#pragma once
#include <memory>
#include <vector>

#include "nava/document.hh"
#include "nava/precision.hh"

namespace nava::inst {

// One sounding voice (a note of an instrument) as a function of time.
struct VozPrecisa {
    Rational inicio{0, 1}, fin{0, 1};   // absolute seconds, exact: the voice is silent outside [inicio, fin)
    std::vector<Rational> esquinas;     // absolute seconds, exact: the only instants where the function is not analytic
    virtual ~VozPrecisa() = default;
    // Value at tau seconds after `inicio` (0 <= tau < fin - inicio), left and right channels.
    // cond: bound of the relative loss of digits of the closed form (1 when well conditioned).
    // err: absolute bound of the error caused by tau being known only to double-double (phase uncertainty times the slope).
    virtual void valor(const Dd& tau, Dd& l, Dd& r, double& cond, double& err) const = 0;
};

using VocesPrecisas = std::vector<std::unique_ptr<VozPrecisa>>;

// Every voice of every instrument of the document (each instrument adds its own).
VocesPrecisas voces_precisas(const Document& doc);

}  // namespace nava::inst
