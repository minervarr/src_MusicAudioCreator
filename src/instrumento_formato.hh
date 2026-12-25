// Reading the .nava lines of the digital instruments (docs/26): the pieces the parser hands to each instrument's own reader.
#pragma once
#include <charconv>
#include <cmath>
#include <string>
#include <string_view>
#include <vector>

#include "nava/rational.hh"

namespace nava::inst {

struct ClaveValor { std::string_view clave, valor; int linea = 0, col = 0; };
struct ErrorFormato { int linea = 0, col = 0; std::string msg; };

[[noreturn]] inline void falla(const ClaveValor& kv, std::string msg) { throw ErrorFormato{kv.linea, kv.col, std::move(msg)}; }

inline Rational racional(const ClaveValor& kv, std::string_view s) {
    auto r = parse_rational(s);
    if (!r) falla(kv, "fraccion o numero mal escrito: '" + std::string(s) + "'");
    return *r;
}
inline Rational racional(const ClaveValor& kv) { return racional(kv, kv.valor); }

inline double numero(const ClaveValor& kv, std::string_view s) {
    if (!s.empty() && s[0] == '+') s.remove_prefix(1);
    double v = 0;
    auto [p, ec] = std::from_chars(s.data(), s.data() + s.size(), v);
    if (s.empty() || ec != std::errc{} || p != s.data() + s.size() || !std::isfinite(v))
        falla(kv, "numero mal escrito: '" + std::string(s) + "'");
    return v;
}
inline double numero(const ClaveValor& kv) { return numero(kv, kv.valor); }
inline double numero_en(const ClaveValor& kv, double lo, double hi, const char* que) {
    const double v = numero(kv);
    if (v < lo || v > hi) falla(kv, std::string(que) + " fuera de rango");
    return v;
}
// a decibel value ("-6", "-6dB") or "-inf" (silence); returns false for silence
inline bool decibelios(const ClaveValor& kv, std::string_view s, double& db) {
    if (s.size() >= 2 && (s.substr(s.size() - 2) == "dB" || s.substr(s.size() - 2) == "db")) s.remove_suffix(2);
    if (s == "-inf") { db = 0; return false; }
    db = numero(kv, s);
    return true;
}
// "a" or "a>b" (a value that goes linearly from a to b during the note)
inline std::pair<std::string_view, std::string_view> de_a(std::string_view s) {
    const auto k = s.find('>');
    if (k == std::string_view::npos) return {s, s};
    return {s.substr(0, k), s.substr(k + 1)};
}
inline std::vector<std::string_view> partes(std::string_view s, char sep) {
    std::vector<std::string_view> out;
    std::size_t i = 0;
    for (;;) {
        const auto k = s.find(sep, i);
        if (k == std::string_view::npos) { out.push_back(s.substr(i)); return out; }
        out.push_back(s.substr(i, k - i));
        i = k + 1;
    }
}
inline Rational tiempo_no_negativo(const ClaveValor& kv) {
    const Rational r = racional(kv);
    if (r.num < 0) falla(kv, std::string(kv.clave) + " no puede ser negativo");
    return r;
}

}  // namespace nava::inst
