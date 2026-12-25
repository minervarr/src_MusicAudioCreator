// Exact rational numbers: time and frequency in .nava are never floating point.
#pragma once
#include <compare>
#include <cstdint>
#include <optional>
#include <string_view>

namespace nava {

struct Rational {
    std::int64_t num = 0;
    std::int64_t den = 1;  // always > 0, fraction always reduced
    friend bool operator==(const Rational&, const Rational&) = default;
};

// Normalises sign and reduces. den == 0 or overflow throws std::overflow_error / std::domain_error.
Rational make_rational(std::int64_t num, std::int64_t den);
// Accepts "3", "-18", "0.25", "1/3". Anything else: nullopt.
std::optional<Rational> parse_rational(std::string_view s);

Rational operator+(Rational a, Rational b);
Rational operator-(Rational a, Rational b);
Rational operator*(Rational a, Rational b);
Rational operator/(Rational a, Rational b);
std::strong_ordering operator<=>(Rational a, Rational b);
double to_double(Rational r);

}  // namespace nava
