// The preview side of a digital instrument (docs/26, docs/25): the same definition evaluated in double, only for
// `nava renderizar --sin-precision`. Never included by the precise path (tests/muro_test.cc, nava_muro).
#pragma once
#include <memory>
#include <vector>

#include "nava/document.hh"

namespace nava::inst {

struct VozRapida {
    Rational inicio{0, 1}, fin{0, 1};   // absolute seconds, exact
    virtual ~VozRapida() = default;
    virtual void valor(double tau, double& l, double& r) const = 0;   // tau seconds after inicio
};

using VocesRapidas = std::vector<std::unique_ptr<VozRapida>>;
VocesRapidas voces_rapidas(const Document& doc);

}  // namespace nava::inst
