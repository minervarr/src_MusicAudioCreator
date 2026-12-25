// The precision ladder (author's msgs 75-76: precision is a PARAMETER of each export, never a ceiling of the program).
//   tier 1: double            (53 bits)  - the fast path of the exporter
//   tier 2: Dd, double-double (~106 bits, ~1e-32) - own arithmetic; enough for any integer PCM up to 64 bits
//   tier 3: BigFixed          (any number of bits)  - own arbitrary-precision fixed point; the ORACLE that checks the others
// Everything is written here with the standard library only.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace nava {

__extension__ typedef __int128 i128_t;
__extension__ typedef unsigned __int128 u128_t;

// ------------------------------------------------------------------------------------------------ double-double
struct Dd {
    double hi = 0.0, lo = 0.0;   // value = hi + lo, |lo| <= ulp(hi) / 2
    Dd() = default;
    Dd(double h) : hi(h) {}      // NOLINT: implicit on purpose
    Dd(double h, double l) : hi(h), lo(l) {}
    static Dd from_int(i128_t v);                 // exact for |v| < 2^106
    double to_double() const { return hi + lo; }
};
// The basic operations are inline (stage O of docs/24: the same operations in the same order as before, so the same bits; only the
// function calls are gone). The exact product error uses Dekker's splitting, which gives EXACTLY the same error term as
// fma(a, b, -a*b) for every argument the program meets (|a|, |b| < 2^996, no underflow), without calling the system's fma.
namespace dd_detail {
inline void two_sum(double a, double b, double& s, double& e) { s = a + b; const double bb = s - a; e = (a - (s - bb)) + (b - bb); }
inline void quick_two_sum(double a, double b, double& s, double& e) { s = a + b; e = b - (s - a); }
inline void split(double a, double& h, double& l) { const double t = 134217729.0 * a; h = t - (t - a); l = a - h; }
inline void two_prod(double a, double b, double& p, double& e) {
    p = a * b;
    double ah, al, bh, bl;
    split(a, ah, al); split(b, bh, bl);
    e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
}
}  // namespace dd_detail
inline Dd operator+(Dd a, Dd b) {
    using namespace dd_detail;
    double s, e, t, f;
    two_sum(a.hi, b.hi, s, e); two_sum(a.lo, b.lo, t, f);
    e += t; quick_two_sum(s, e, s, e);
    e += f; quick_two_sum(s, e, s, e);
    return Dd(s, e);
}
inline Dd operator-(Dd a) { return Dd(-a.hi, -a.lo); }
inline Dd operator-(Dd a, Dd b) { return a + (-b); }
inline Dd operator*(Dd a, Dd b) {
    using namespace dd_detail;
    double p, e; two_prod(a.hi, b.hi, p, e);
    e += a.hi * b.lo + a.lo * b.hi;
    quick_two_sum(p, e, p, e);
    return Dd(p, e);
}
inline Dd operator/(Dd a, Dd b) {
    using namespace dd_detail;
    const double q1 = a.hi / b.hi;
    Dd r = a - b * Dd(q1);
    const double q2 = r.hi / b.hi;
    r = r - b * Dd(q2);
    const double q3 = r.hi / b.hi;
    double s, e; quick_two_sum(q1, q2, s, e);
    return Dd(s, e) + Dd(q3);
}
inline bool operator<(Dd a, Dd b) { return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo); }
Dd dd_pi();                       // 2 pi / 2, computed from the arbitrary-precision tier, not typed from memory
Dd dd_ln2();
Dd dd_ln10();
Dd dd_sin2pi(Dd frac);            // sin(2 pi x) for x in [0, 1) (any x is reduced)
Dd dd_cos2pi(Dd frac);
void dd_sincos2pi(Dd x, Dd& s, Dd& c);   // both at once (half the cost of calling the two)
Dd dd_exp(Dd x);
Dd dd_pow10_over20(double db);    // 10^(db/20)
Dd dd_floor(Dd x);                // largest integer <= x, exact
Dd dd_sqrt(Dd x);                 // x >= 0; two Newton steps from the double root: ~1e-32
Dd dd_exp2(Dd x);                 // 2^x
// rounds hi+lo to the nearest integer (ties to even); the caller guarantees it fits in 64 bits
std::int64_t dd_round_to_int64(Dd v);

// ----------------------------------------------------------------------------------------- arbitrary-precision
// Signed fixed point with `frac_bits` fractional bits: value = sign * mag / 2^frac_bits. Own schoolbook arithmetic.
class BigFixed {
public:
    explicit BigFixed(int frac_bits = 256) : p_(frac_bits) {}
    int frac_bits() const { return p_; }
    static BigFixed from_double(double v, int frac_bits);          // exact
    static BigFixed from_ratio(i128_t num, i128_t den, int frac_bits);  // floor(num / den * 2^P) / 2^P, den in (0, 2^126)
    static BigFixed from_int(std::int64_t v, int frac_bits);
    BigFixed operator+(const BigFixed& o) const;
    BigFixed operator-(const BigFixed& o) const;
    BigFixed operator-() const;
    BigFixed operator*(const BigFixed& o) const;
    BigFixed div_small(std::uint32_t d) const;
    BigFixed mul_small(std::uint32_t m) const;
    BigFixed shifted(int bits) const;                // times 2^bits
    bool is_zero() const;
    bool negative() const { return neg_ && !is_zero(); }
    int compare(const BigFixed& o) const;            // -1, 0, 1
    double to_double() const;                        // correctly rounded to nearest (53 bits)
    Dd to_dd() const;                                // nearest double-double
    std::string to_string(int digits = 40) const;    // decimal, for the reports
    // constants and functions (computed by series at this precision)
    static BigFixed pi(int frac_bits);
    static BigFixed ln2(int frac_bits);
    static BigFixed ln10(int frac_bits);
    BigFixed sin2pi() const;                         // sin(2 pi x), any x >= 0
    BigFixed cos2pi() const;
    BigFixed exp() const;
private:
    int p_;
    bool neg_ = false;
    std::vector<std::uint32_t> mag_;                 // little endian, no trailing zero limbs
    void trim();
    BigFixed sincos_quarter(bool want_sin) const;    // for r in [0, 1/4)
};

}  // namespace nava
