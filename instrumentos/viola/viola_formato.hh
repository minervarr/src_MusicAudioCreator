// Reading `viola ...` lines (docs/26).
#pragma once
#include <vector>

#include "nava/document.hh"
#include "src/instrumento_formato.hh"

namespace nava::inst {
void leer_viola(const std::vector<ClaveValor>& kv, Rational unidad, const ClaveValor& cabeza, Document& doc);
}  // namespace nava::inst
