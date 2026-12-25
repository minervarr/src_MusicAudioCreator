// Reading `sinte ...` lines (docs/28).
#pragma once
#include <vector>

#include "nava/document.hh"
#include "src/instrumento_formato.hh"

namespace nava::inst {
void leer_sinte(const std::vector<ClaveValor>& kv, Rational unidad, const ClaveValor& cabeza, Document& doc);
}  // namespace nava::inst
