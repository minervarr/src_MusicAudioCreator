// Reading `organo ...` and `expresion ...` lines (docs/26).
#pragma once
#include <vector>

#include "nava/document.hh"
#include "src/instrumento_formato.hh"

namespace nava::inst {
void leer_organo(const std::vector<ClaveValor>& kv, Rational unidad, const ClaveValor& cabeza, Document& doc);
void leer_expresion(const std::vector<ClaveValor>& kv, Rational unidad, const ClaveValor& cabeza, Document& doc);
}  // namespace nava::inst
