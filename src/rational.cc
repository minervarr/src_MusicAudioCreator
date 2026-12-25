#include "nava/rational.hh"

#include <charconv>
#include <numeric>
#include <stdexcept>

namespace nava {
namespace {
__extension__ typedef __int128 i128;

i128 gcd128(i128 a, i128 b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b != 0) { i128 t = a % b; a = b; b = t; }
    return a;
}

Rational from128(i128 n, i128 d) {
    if (d == 0) throw std::domain_error("rational with zero denominator");
    if (d < 0) { n = -n; d = -d; }
    i128 g = gcd128(n, d);
    if (g > 1) { n /= g; d /= g; }
    constexpr i128 lim = INT64_MAX;
    if (n > lim || n < -lim || d > lim) throw std::overflow_error("rational overflow");
    return Rational{static_cast<std::int64_t>(n), static_cast<std::int64_t>(d)};
}

bool parse_int(std::string_view s, std::int64_t& out, bool allow_sign) {
    if (s.empty()) return false;
    if (!allow_sign && (s[0] == '-' || s[0] == '+')) return false;
    if (s[0] == '+') s.remove_prefix(1);
    if (s.empty()) return false;
    auto [p, ec] = std::from_chars(s.data(), s.data() + s.size(), out);
    return ec == std::errc{} && p == s.data() + s.size();
}
}  // namespace

Rational make_rational(std::int64_t num, std::int64_t den) { return from128(num, den); }

std::optional<Rational> parse_rational(std::string_view s) {
    try {
        if (auto slash = s.find('/'); slash != std::string_view::npos) {
            std::int64_t n, d;
            if (!parse_int(s.substr(0, slash), n, true)) return std::nullopt;
            if (!parse_int(s.substr(slash + 1), d, false) || d == 0) return std::nullopt;
            return make_rational(n, d);
        }
        bool neg = false;
        if (!s.empty() && (s[0] == '-' || s[0] == '+')) { neg = s[0] == '-'; s.remove_prefix(1); }
        if (s.empty()) return std::nullopt;
        std::string_view ip = s, fp;
        if (auto dot = s.find('.'); dot != std::string_view::npos) { ip = s.substr(0, dot); fp = s.substr(dot + 1); }
        if (ip.empty() && fp.empty()) return std::nullopt;
        i128 num = 0, den = 1;
        for (char c : ip) {
            if (c < '0' || c > '9') return std::nullopt;
            num = num * 10 + (c - '0');
            if (num > INT64_MAX) return std::nullopt;
        }
        for (char c : fp) {
            if (c < '0' || c > '9') return std::nullopt;
            num = num * 10 + (c - '0');
            den *= 10;
            if (num > INT64_MAX || den > INT64_MAX) return std::nullopt;
        }
        return from128(neg ? -num : num, den);
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

Rational operator+(Rational a, Rational b) { return from128((i128)a.num * b.den + (i128)b.num * a.den, (i128)a.den * b.den); }
Rational operator-(Rational a, Rational b) { return from128((i128)a.num * b.den - (i128)b.num * a.den, (i128)a.den * b.den); }
Rational operator*(Rational a, Rational b) { return from128((i128)a.num * b.num, (i128)a.den * b.den); }
Rational operator/(Rational a, Rational b) { return from128((i128)a.num * b.den, (i128)a.den * b.num); }
std::strong_ordering operator<=>(Rational a, Rational b) {
    return ((i128)a.num * b.den) <=> ((i128)b.num * a.den);
}
double to_double(Rational r) { return static_cast<double>(r.num) / static_cast<double>(r.den); }

}  // namespace nava
