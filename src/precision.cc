#include "nava/precision.hh"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace nava {
namespace {
using Mag = std::vector<std::uint32_t>;

void trim_mag(Mag& a) { while (!a.empty() && a.back() == 0) a.pop_back(); }
int cmp_mag(const Mag& a, const Mag& b) {
    if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
    for (std::size_t i = a.size(); i-- > 0;) if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
    return 0;
}
Mag add_mag(const Mag& a, const Mag& b) {
    Mag r(std::max(a.size(), b.size()) + 1, 0);
    std::uint64_t c = 0;
    for (std::size_t i = 0; i < r.size(); ++i) {
        std::uint64_t s = c + (i < a.size() ? a[i] : 0) + (i < b.size() ? b[i] : 0);
        r[i] = static_cast<std::uint32_t>(s); c = s >> 32;
    }
    trim_mag(r); return r;
}
Mag sub_mag(const Mag& a, const Mag& b) {  // a >= b
    Mag r(a.size(), 0);
    std::int64_t br = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        std::int64_t d = static_cast<std::int64_t>(a[i]) - (i < b.size() ? b[i] : 0) - br;
        if (d < 0) { d += (1LL << 32); br = 1; } else br = 0;
        r[i] = static_cast<std::uint32_t>(d);
    }
    trim_mag(r); return r;
}
Mag shl_mag(const Mag& a, int bits) {
    if (a.empty()) return a;
    const int limbs = bits / 32, rem = bits % 32;
    Mag r(a.size() + static_cast<std::size_t>(limbs) + 1, 0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        const std::uint64_t v = static_cast<std::uint64_t>(a[i]) << rem;
        r[i + limbs] |= static_cast<std::uint32_t>(v);
        r[i + limbs + 1] |= static_cast<std::uint32_t>(v >> 32);
    }
    trim_mag(r); return r;
}
Mag shr_mag(const Mag& a, int bits) {
    const std::size_t limbs = static_cast<std::size_t>(bits / 32);
    const int rem = bits % 32;
    if (limbs >= a.size()) return {};
    Mag r(a.size() - limbs, 0);
    for (std::size_t i = limbs; i < a.size(); ++i) {
        std::uint64_t v = a[i];
        if (i + 1 < a.size()) v |= static_cast<std::uint64_t>(a[i + 1]) << 32;
        r[i - limbs] = static_cast<std::uint32_t>(v >> rem);
    }
    trim_mag(r); return r;
}
Mag mul_mag(const Mag& a, const Mag& b) {
    if (a.empty() || b.empty()) return {};
    Mag r(a.size() + b.size(), 0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        std::uint64_t c = 0;
        for (std::size_t j = 0; j < b.size(); ++j) {
            std::uint64_t cur = r[i + j] + static_cast<std::uint64_t>(a[i]) * b[j] + c;
            r[i + j] = static_cast<std::uint32_t>(cur); c = cur >> 32;
        }
        std::size_t k = i + b.size();
        while (c) { std::uint64_t cur = r[k] + c; r[k] = static_cast<std::uint32_t>(cur); c = cur >> 32; ++k; }
    }
    trim_mag(r); return r;
}
Mag mul_small_mag(const Mag& a, std::uint32_t m) {
    Mag r(a.size() + 1, 0); std::uint64_t c = 0;
    for (std::size_t i = 0; i < a.size(); ++i) { std::uint64_t cur = static_cast<std::uint64_t>(a[i]) * m + c; r[i] = static_cast<std::uint32_t>(cur); c = cur >> 32; }
    r[a.size()] = static_cast<std::uint32_t>(c);
    trim_mag(r); return r;
}
Mag div_small_mag(const Mag& a, std::uint32_t d, std::uint32_t* rem = nullptr) {
    Mag r(a.size(), 0); std::uint64_t c = 0;
    for (std::size_t i = a.size(); i-- > 0;) { std::uint64_t cur = (c << 32) | a[i]; r[i] = static_cast<std::uint32_t>(cur / d); c = cur % d; }
    if (rem) *rem = static_cast<std::uint32_t>(c);
    trim_mag(r); return r;
}
int top_bit(const Mag& a) {  // index of the highest set bit, -1 if zero
    if (a.empty()) return -1;
    return static_cast<int>(a.size() - 1) * 32 + 31 - __builtin_clz(a.back());
}
}  // namespace

// ============================================================================================== BigFixed
void BigFixed::trim() { trim_mag(mag_); if (mag_.empty()) neg_ = false; }
bool BigFixed::is_zero() const { return mag_.empty(); }

BigFixed BigFixed::from_int(std::int64_t v, int p) {
    BigFixed r(p);
    r.neg_ = v < 0;
    std::uint64_t u = v < 0 ? static_cast<std::uint64_t>(-(v + 1)) + 1 : static_cast<std::uint64_t>(v);
    r.mag_ = {static_cast<std::uint32_t>(u), static_cast<std::uint32_t>(u >> 32)};
    r.mag_ = shl_mag(r.mag_, p);
    r.trim();
    return r;
}

BigFixed BigFixed::from_double(double v, int p) {
    BigFixed r(p);
    if (v == 0.0) return r;
    if (!std::isfinite(v)) throw std::invalid_argument("BigFixed: valor no finito");
    int e;
    const double f = std::frexp(std::fabs(v), &e);           // |v| = f 2^e, f in [0.5, 1)
    const std::uint64_t m = static_cast<std::uint64_t>(std::ldexp(f, 53));
    const int sh = e - 53 + p;                               // |v| 2^P = m 2^sh
    r.mag_ = {static_cast<std::uint32_t>(m), static_cast<std::uint32_t>(m >> 32)};
    r.mag_ = sh >= 0 ? shl_mag(r.mag_, sh) : shr_mag(r.mag_, -sh);
    r.neg_ = v < 0;
    r.trim();
    return r;
}

BigFixed BigFixed::from_ratio(i128_t num, i128_t den, int p) {
    if (den <= 0) throw std::invalid_argument("BigFixed: denominador");
    BigFixed r(p);
    const bool neg = num < 0;
    u128_t n = neg ? static_cast<u128_t>(-(num + 1)) + 1 : static_cast<u128_t>(num);
    const u128_t d = static_cast<u128_t>(den);
    u128_t q = n / d, rem = n % d;
    Mag m;
    m = {static_cast<std::uint32_t>(q), static_cast<std::uint32_t>(q >> 32), static_cast<std::uint32_t>(q >> 64), static_cast<std::uint32_t>(q >> 96)};
    trim_mag(m);
    m = shl_mag(m, p);
    if (m.size() < static_cast<std::size_t>(p / 32 + 1)) m.resize(static_cast<std::size_t>(p / 32 + 1), 0);
    for (int i = 0; i < p; ++i) {
        rem <<= 1;
        if (rem >= d) { rem -= d; const int bit = p - 1 - i; m[static_cast<std::size_t>(bit / 32)] |= 1u << (bit % 32); }
    }
    r.mag_ = std::move(m);
    r.neg_ = neg;
    r.trim();
    return r;
}

BigFixed BigFixed::operator-() const { BigFixed r = *this; if (!r.is_zero()) r.neg_ = !r.neg_; return r; }

BigFixed BigFixed::operator+(const BigFixed& o) const {
    BigFixed r(p_);
    if (neg_ == o.neg_) { r.mag_ = add_mag(mag_, o.mag_); r.neg_ = neg_; }
    else if (cmp_mag(mag_, o.mag_) >= 0) { r.mag_ = sub_mag(mag_, o.mag_); r.neg_ = neg_; }
    else { r.mag_ = sub_mag(o.mag_, mag_); r.neg_ = o.neg_; }
    r.trim(); return r;
}
BigFixed BigFixed::operator-(const BigFixed& o) const { return *this + (-o); }
BigFixed BigFixed::operator*(const BigFixed& o) const {
    BigFixed r(p_);
    r.mag_ = shr_mag(mul_mag(mag_, o.mag_), p_);
    r.neg_ = neg_ != o.neg_;
    r.trim(); return r;
}
BigFixed BigFixed::div_small(std::uint32_t d) const { BigFixed r(p_); r.mag_ = div_small_mag(mag_, d); r.neg_ = neg_; r.trim(); return r; }
BigFixed BigFixed::mul_small(std::uint32_t m) const { BigFixed r(p_); r.mag_ = mul_small_mag(mag_, m); r.neg_ = neg_; r.trim(); return r; }
BigFixed BigFixed::shifted(int bits) const {
    BigFixed r(p_); r.mag_ = bits >= 0 ? shl_mag(mag_, bits) : shr_mag(mag_, -bits); r.neg_ = neg_; r.trim(); return r;
}
int BigFixed::compare(const BigFixed& o) const {
    if (is_zero() && o.is_zero()) return 0;
    if (neg_ != o.neg_) return neg_ ? -1 : 1;
    const int c = cmp_mag(mag_, o.mag_);
    return neg_ ? -c : c;
}

double BigFixed::to_double() const {
    if (mag_.empty()) return 0.0;
    const int tb = top_bit(mag_);
    // keep the top 64 bits (plus sticky) and let long double / double round
    const int drop = std::max(0, tb - 63);
    Mag top = shr_mag(mag_, drop);
    std::uint64_t v = 0;
    for (std::size_t i = std::min<std::size_t>(top.size(), 2); i-- > 0;) v = (v << 32) | top[i];
    // sticky bit: any lost bit below makes the value strictly greater than the truncated one
    bool sticky = false;
    if (drop > 0) {
        const Mag back = shl_mag(top, drop);
        sticky = cmp_mag(back, mag_) != 0;
    }
    if (sticky) v |= 1;  // v has 64 bits here, the sticky OR can only matter at the rounding of the conversion to double
    const double d = std::ldexp(static_cast<double>(v), drop - p_);
    return neg_ ? -d : d;
}

Dd BigFixed::to_dd() const {
    const double hi = to_double();
    const BigFixed rest = *this - from_double(hi, p_);
    return Dd(hi, rest.to_double());
}

std::string BigFixed::to_string(int digits) const {
    std::string s = neg_ ? "-" : "";
    Mag ip = shr_mag(mag_, p_);
    std::string ints;
    if (ip.empty()) ints = "0";
    while (!ip.empty()) { std::uint32_t r; ip = div_small_mag(ip, 1000000000u, &r); char b[16]; std::snprintf(b, sizeof b, ip.empty() ? "%u" : "%09u", r); ints = std::string(b) + ints; }
    s += ints + ".";
    Mag fr = mag_;
    // keep only the fractional bits
    Mag low(fr.begin(), fr.begin() + std::min<std::size_t>(fr.size(), static_cast<std::size_t>(p_ / 32)));
    if (p_ % 32 && fr.size() > static_cast<std::size_t>(p_ / 32)) low.push_back(fr[static_cast<std::size_t>(p_ / 32)] & ((1u << (p_ % 32)) - 1));
    trim_mag(low);
    for (int d = 0; d < digits; d += 9) {
        low = mul_small_mag(low, 1000000000u);
        Mag whole = shr_mag(low, p_);
        std::uint32_t chunk = whole.empty() ? 0 : whole[0];
        char b[16]; std::snprintf(b, sizeof b, "%09u", chunk);
        s += std::string(b).substr(0, static_cast<std::size_t>(std::min(9, digits - d)));
        // remove the integer part
        Mag keep(low.begin(), low.begin() + std::min<std::size_t>(low.size(), static_cast<std::size_t>(p_ / 32)));
        if (p_ % 32 && low.size() > static_cast<std::size_t>(p_ / 32)) keep.push_back(low[static_cast<std::size_t>(p_ / 32)] & ((1u << (p_ % 32)) - 1));
        trim_mag(keep); low = keep;
    }
    return s;
}

namespace {
BigFixed atan_inv(std::uint32_t x, int p) {  // atan(1/x), series
    const std::uint32_t x2 = x * x;
    BigFixed pw = BigFixed::from_ratio(1, x, p), sum = pw;
    for (std::uint32_t k = 1; !pw.is_zero(); ++k) {
        pw = pw.div_small(x2);
        BigFixed t = pw.div_small(2 * k + 1);
        sum = (k & 1) ? sum - t : sum + t;
    }
    return sum;
}
BigFixed atanh_inv(std::uint32_t x, int p) {  // atanh(1/x)
    const std::uint32_t x2 = x * x;
    BigFixed pw = BigFixed::from_ratio(1, x, p), sum = pw;
    for (std::uint32_t k = 1; !pw.is_zero(); ++k) { pw = pw.div_small(x2); sum = sum + pw.div_small(2 * k + 1); }
    return sum;
}
}  // namespace

BigFixed BigFixed::pi(int p) {
    const int q = p + 32;  // guard bits
    BigFixed r = atan_inv(5, q).mul_small(16) - atan_inv(239, q).mul_small(4);
    BigFixed out(p); out.mag_ = shr_mag(r.mag_, 32); out.trim(); return out;
}
BigFixed BigFixed::ln2(int p) {
    const int q = p + 32;
    BigFixed r = atanh_inv(3, q).mul_small(2);
    BigFixed out(p); out.mag_ = shr_mag(r.mag_, 32); out.trim(); return out;
}
BigFixed BigFixed::ln10(int p) {
    const int q = p + 32;
    BigFixed r = atanh_inv(3, q).mul_small(6) + atanh_inv(9, q).mul_small(2);  // 3 ln2 + ln(5/4)
    BigFixed out(p); out.mag_ = shr_mag(r.mag_, 32); out.trim(); return out;
}

BigFixed BigFixed::sincos_quarter(bool want_sin) const {
    // this = r in [0, 1/4): a = 2 pi r in [0, pi/2); Taylor series at this precision (with guard bits)
    const int q = p_ + 32;
    BigFixed a(q);
    a.mag_ = shl_mag(mag_, 32);
    a = a * BigFixed::pi(q).shifted(1);
    const BigFixed a2 = a * a;
    BigFixed term = want_sin ? a : BigFixed::from_int(1, q), sum = term;
    for (std::uint32_t k = 1; !term.is_zero(); ++k) {
        const std::uint32_t d1 = want_sin ? 2 * k : 2 * k - 1, d2 = want_sin ? 2 * k + 1 : 2 * k;
        term = -(term * a2).div_small(d1).div_small(d2);
        sum = sum + term;
    }
    BigFixed out(p_); out.mag_ = shr_mag(sum.mag_, 32); out.neg_ = sum.neg_; out.trim(); return out;
}

BigFixed BigFixed::sin2pi() const {
    if (neg_) throw std::invalid_argument("sin2pi: x >= 0");
    Mag frac(mag_.begin(), mag_.begin() + std::min<std::size_t>(mag_.size(), static_cast<std::size_t>(p_ / 32)));
    if (p_ % 32 && mag_.size() > static_cast<std::size_t>(p_ / 32)) frac.push_back(mag_[static_cast<std::size_t>(p_ / 32)] & ((1u << (p_ % 32)) - 1));
    trim_mag(frac);
    auto bit = [&](int i) { const std::size_t l = static_cast<std::size_t>(i / 32); return l < frac.size() ? (frac[l] >> (i % 32)) & 1u : 0u; };
    const int qd = static_cast<int>(bit(p_ - 1) * 2 + bit(p_ - 2));
    Mag low(frac.begin(), frac.begin() + std::min<std::size_t>(frac.size(), static_cast<std::size_t>((p_ - 2) / 32)));
    if ((p_ - 2) % 32 && frac.size() > static_cast<std::size_t>((p_ - 2) / 32)) low.push_back(frac[static_cast<std::size_t>((p_ - 2) / 32)] & ((1u << ((p_ - 2) % 32)) - 1));
    trim_mag(low);
    BigFixed r(p_); r.mag_ = low; r.trim();
    BigFixed s = r.sincos_quarter(true), c = r.sincos_quarter(false);
    switch (qd) { case 0: return s; case 1: return c; case 2: return -s; default: return -c; }
}
BigFixed BigFixed::cos2pi() const {
    // cos(2 pi x) = sin(2 pi (x + 1/4))
    BigFixed quarter(p_); quarter.mag_ = shl_mag({1u}, p_ - 2);
    return (*this + quarter).sin2pi();
}
BigFixed BigFixed::exp() const {
    const BigFixed ln2 = BigFixed::ln2(p_ + 16);
    const double yd = to_double();
    const long k = std::lround(yd / 0.6931471805599453);
    BigFixed y(p_ + 16); y.mag_ = shl_mag(mag_, 16); y.neg_ = neg_;
    BigFixed r = y - (k >= 0 ? ln2.mul_small(static_cast<std::uint32_t>(k)) : -ln2.mul_small(static_cast<std::uint32_t>(-k)));
    BigFixed term = BigFixed::from_int(1, p_ + 16), sum = term;
    for (std::uint32_t m = 1; !term.is_zero(); ++m) { term = (term * r).div_small(m); sum = sum + term; }
    BigFixed out(p_); out.mag_ = shr_mag(sum.mag_, 16); out.trim();
    return out.shifted(static_cast<int>(k));
}

// ============================================================================================== Dd
namespace {
inline void quick_two_sum(double a, double b, double& s, double& e) { s = a + b; e = b - (s - a); }
}  // namespace

Dd Dd::from_int(i128_t v) {
    const double hi = static_cast<double>(v);
    const double lo = static_cast<double>(v - static_cast<i128_t>(hi));
    double s, e; quick_two_sum(hi, lo, s, e);
    return Dd(s, e);
}

namespace {
struct Consts { Dd pi, ln2, ln10; };
const Consts& consts() {
    static const Consts c = [] { Consts k; k.pi = BigFixed::pi(240).to_dd(); k.ln2 = BigFixed::ln2(240).to_dd(); k.ln10 = BigFixed::ln10(240).to_dd(); return k; }();
    return c;
}
// sin and cos of a in [0, pi/2] by Taylor in double-double
void sincos_a(Dd a, Dd& s, Dd& c) {
    const Dd a2 = a * a;
    Dd ts = a, tc = Dd(1.0);
    s = a; c = Dd(1.0);
    for (int k = 1; k < 40; ++k) {
        ts = -(ts * a2) / Dd(static_cast<double>((2 * k) * (2 * k + 1)));
        tc = -(tc * a2) / Dd(static_cast<double>((2 * k - 1) * (2 * k)));
        s = s + ts; c = c + tc;
        if (std::fabs(ts.hi) < 1e-36 && std::fabs(tc.hi) < 1e-36) break;
    }
}
}  // namespace

Dd dd_floor(Dd x) {
    const double f = std::floor(x.hi);
    if (f == x.hi) { const double fl = std::floor(x.lo); return Dd(f) + Dd(fl); }
    return Dd(f);
}
Dd dd_sqrt(Dd x) {
    if (x.hi <= 0.0) return Dd(0.0);
    Dd y(std::sqrt(x.hi));
    for (int i = 0; i < 2; ++i) y = (y + x / y) * Dd(0.5);   // Newton: the error squares at each step
    return y;
}
Dd dd_pi() { return consts().pi; }
Dd dd_ln2() { return consts().ln2; }
Dd dd_ln10() { return consts().ln10; }

void dd_sincos2pi(Dd x, Dd& s, Dd& c) {
    x = x - dd_floor(x);
    const int q = std::min(3, static_cast<int>(std::floor(x.hi * 4.0)));
    const Dd r = x - Dd(q / 4.0);
    const Dd a = r * dd_pi() * Dd(2.0);
    Dd sa, ca; sincos_a(a, sa, ca);
    switch (q) { case 0: s = sa; c = ca; break; case 1: s = ca; c = -sa; break; case 2: s = -sa; c = -ca; break; default: s = -ca; c = sa; }
}
Dd dd_sin2pi(Dd x) { Dd s, c; dd_sincos2pi(x, s, c); return s; }
Dd dd_cos2pi(Dd x) { Dd s, c; dd_sincos2pi(x, s, c); return c; }

Dd dd_exp(Dd x) {
    const double k = std::nearbyint(x.hi / dd_ln2().hi);
    const Dd r = x - dd_ln2() * Dd(k);
    Dd term = Dd(1.0), sum = Dd(1.0);
    for (int m = 1; m < 60; ++m) {
        term = (term * r) / Dd(static_cast<double>(m));
        sum = sum + term;
        if (std::fabs(term.hi) < 1e-36) break;
    }
    return Dd(std::ldexp(sum.hi, static_cast<int>(k)), std::ldexp(sum.lo, static_cast<int>(k)));
}
Dd dd_exp2(Dd x) { return dd_exp(x * dd_ln2()); }
Dd dd_pow10_over20(double db) { return dd_exp(Dd(db) * dd_ln10() / Dd(20.0)); }

std::int64_t dd_round_to_int64(Dd v) {
    // value = hi + lo = A + B + f with A = trunc(hi), B = trunc(lo) integers and f = (hi - A) + (lo - B) in (-2, 2). Truncation (not
    // floor) keeps both remainders EXACT even for a tiny negative word; their sum is taken with two_sum so that ties (f exactly
    // +-1/2 or +-3/2) are decided exactly. Above 2^53 the low word can hold hundreds (a 64-bit sample), hence the separate integer parts.
    constexpr double kTwo63 = 9223372036854775808.0;
    std::int64_t A;
    double a;
    if (v.hi >= kTwo63) { A = INT64_MAX; a = 1.0; }   // the largest 64-bit value, 2^63 - 1, is stored as hi = 2^63, lo = -1
    else {
        const double th = std::trunc(v.hi);
        A = static_cast<std::int64_t>(th);
        a = v.hi - th;
    }
    const double tl = std::trunc(v.lo);
    const std::int64_t B = static_cast<std::int64_t>(tl);
    const double b = v.lo - tl;
    const std::int64_t r = A + B;
    const double s = a + b, bb = s - a, e = (a - (s - bb)) + (b - bb);      // exact: a + b = s + e
    auto cmp = [&](double c) { return s != c ? (s > c ? 1 : -1) : (e > 0 ? 1 : (e < 0 ? -1 : 0)); };   // sign of (s + e - c)
    std::int64_t add;
    if (const int c = cmp(1.5); c >= 0) add = c > 0 ? 2 : ((((r + 1) & 1) == 0) ? 1 : 2);      // tie 3/2: the even of r+1, r+2
    else if (const int c2 = cmp(0.5); c2 >= 0) add = c2 > 0 ? 1 : (((r & 1) == 0) ? 0 : 1);     // tie 1/2: the even of r, r+1
    else if (const int c3 = cmp(-0.5); c3 >= 0) add = c3 > 0 ? 0 : (((r & 1) == 0) ? 0 : -1);   // tie -1/2: the even of r-1, r
    else if (const int c4 = cmp(-1.5); c4 >= 0) add = c4 > 0 ? -1 : (((r & 1) == 0) ? -2 : -1); // tie -3/2: the even of r-2, r-1
    else add = -2;
    return r + add;
}

}  // namespace nava
