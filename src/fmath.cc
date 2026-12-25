#include "nava/fmath.hh"

#include <cmath>
#include <limits>

namespace nava::fm {
namespace {
const Dd& inv_two_pi() {
    static const Dd v = Dd(1.0) / (Dd(2.0) * dd_pi());
    return v;
}
Dd from_ld(long double x) {
    const double hi = static_cast<double>(x);
    return Dd(hi, static_cast<double>(x - static_cast<long double>(hi)));
}
long double to_ld(const Dd& v) { return static_cast<long double>(v.hi) + static_cast<long double>(v.lo); }

// ---- fast path (same result, faster): tables plus a short series, accurate to ~1e-25; Ziv's test then says whether that already
// fixes the nearest double. If it does not (a value within the bound of a midpoint), the slow double-double path decides. Either way
// the answer is the correctly rounded value (both paths are far more accurate than half an ulp), and both use only IEEE basic
// operations: the same on every computer.
struct Tables {
    Dd s[256], c[256];   // sin, cos(2 pi j / 256)
    Dd e[64];            // 2^(j / 64)
    Dd ln2_64;           // ln 2 / 64
    Dd two_pi, ln10, sixth;
};
const Tables& tables() {
    static const Tables t = [] {
        Tables k;
        for (int j = 0; j < 256; ++j) dd_sincos2pi(Dd(j / 256.0), k.s[j], k.c[j]);
        for (int j = 0; j < 64; ++j) k.e[j] = dd_exp2(Dd(j / 64.0));
        k.ln2_64 = dd_ln2() / Dd(64.0);
        k.two_pi = Dd(2.0) * dd_pi();
        k.ln10 = dd_ln10();
        k.sixth = Dd(1.0) / Dd(6.0);
        return k;
    }();
    return t;
}
// returns true and the nearest double in `out` when the bound decides it
bool decided(const Dd& y, double err, double& out) {
    const double a = y.hi + (y.lo + err), b = y.hi + (y.lo - err);
    if (a != b) return false;
    out = a;
    return true;
}
// sin and cos of 2 pi f (f in double-double)
void fast_sincos2pi(Dd f, Dd& s, Dd& c) {
    const Tables& T = tables();
    f = f - dd_floor(f);
    double jd = std::nearbyint(f.hi * 256.0);
    const Dd r = f - Dd(jd / 256.0);              // |r| <= 1/512, exact
    const int j = static_cast<int>(jd) & 255;
    const Dd a = r * T.two_pi;                    // |a| <= 0.0123
    const Dd a2 = a * a;
    const double h = a.hi, h2 = h * h;
    const Dd sa = a - a * a2 * T.sixth + Dd(h * h2 * h2 * (1.0 / 120.0 - h2 / 5040.0 + h2 * h2 / 362880.0));
    const Dd ca = Dd(1.0) - a2 * Dd(0.5) + Dd(h2 * h2 * (1.0 / 24.0 - h2 / 720.0 + h2 * h2 / 40320.0));
    s = T.s[j] * ca + T.c[j] * sa;
    c = T.c[j] * ca - T.s[j] * sa;
}
// exp of a double-double argument
Dd fast_exp(Dd t) {
    const Tables& T = tables();
    const double n = std::nearbyint(t.hi / T.ln2_64.hi);
    const Dd r = t - T.ln2_64 * Dd(n);            // |r| <= ln2 / 128
    const double h = r.hi;
    const Dd er = Dd(1.0) + r + r * r * Dd(0.5) + Dd(h * h * h * (1.0 / 6.0 + h * (1.0 / 24.0 + h * (1.0 / 120.0 + h * (1.0 / 720.0 + h / 5040.0)))));
    const long ni = static_cast<long>(n);
    const long q = ni >= 0 ? ni / 64 : -((-ni + 63) / 64);
    const int j = static_cast<int>(ni - q * 64);
    const Dd y = T.e[j] * er;
    return Dd(std::ldexp(y.hi, static_cast<int>(q)), std::ldexp(y.lo, static_cast<int>(q)));
}
constexpr double kRel = 0x1p-75;   // relative bound of the fast path (measured error ~1e-25 = 2^-83; 256 times of margin)
}  // namespace

Dd dd_sin(Dd x) { return dd_sin2pi(x * inv_two_pi()); }
Dd dd_cos(Dd x) { return dd_cos2pi(x * inv_two_pi()); }

void sincos(double x, double& s, double& c) {
    if (!std::isfinite(x)) { s = c = std::numeric_limits<double>::quiet_NaN(); return; }
    if (x == 0.0) { s = x; c = 1.0; return; }
    const Dd f = Dd(x) * inv_two_pi();
    Dd ds, dc;
    fast_sincos2pi(f, ds, dc);
    const double abs_err = 1e-30 * (1.0 + std::fabs(x));   // the reduction x / (2 pi) in double-double
    const bool ok_s = decided(ds, std::fabs(ds.hi) * kRel + abs_err, s);
    const bool ok_c = decided(dc, std::fabs(dc.hi) * kRel + abs_err, c);
    if (ok_s && ok_c) return;
    dd_sincos2pi(f, ds, dc);   // the slow path decides
    if (!ok_s) s = ds.hi;
    if (!ok_c) c = dc.hi;
}
double sin(double x) { double s, c; sincos(x, s, c); return s; }
double cos(double x) { double s, c; sincos(x, s, c); return c; }

double exp(double x) {
    if (x > 709.7) return x > 709.8 ? std::numeric_limits<double>::infinity() : dd_exp(Dd(x)).hi;
    if (x < -708.0) return x < -745.2 ? 0.0 : dd_exp(Dd(x)).hi;   // subnormal results: the slow path
    double out;
    if (decided(fast_exp(Dd(x)), std::fabs(fast_exp(Dd(x)).hi) * kRel, out)) return out;
    return dd_exp(Dd(x)).hi;
}
double exp2(double x) {
    if (x == std::floor(x) && std::fabs(x) < 1000) return std::ldexp(1.0, static_cast<int>(x));   // exact
    if (x > 1024.0) return std::numeric_limits<double>::infinity();
    if (x < -1021.0) return x < -1075.0 ? 0.0 : dd_exp2(Dd(x)).hi;
    const Dd t = Dd(x) * dd_ln2();
    const Dd y = fast_exp(t);
    double out;
    if (decided(y, std::fabs(y.hi) * kRel, out)) return out;
    return dd_exp2(Dd(x)).hi;
}

// Newton on exp from a coarse guess (frexp is exact): y <- y + x exp(-y) - 1, quadratic; 6 steps reach the double-double floor
Dd dd_log(Dd x) {
    int e = 0;
    const double m = std::frexp(x.hi, &e);            // x.hi = m 2^e, m in [1/2, 1)
    const double t = m - 1.0;
    Dd y = Dd(static_cast<double>(e)) * dd_ln2() + Dd(t - t * t / 2.0 + t * t * t / 3.0);
    for (int i = 0; i < 6; ++i) y = y + x * dd_exp(-y) - Dd(1.0);
    return y;
}
double log(double x) {
    if (!(x > 0.0)) return x == 0.0 ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::quiet_NaN();
    if (x == 1.0) return 0.0;
    if (std::isinf(x)) return x;
    return dd_log(Dd(x)).hi;
}
double log10(double x) {
    if (!(x > 0.0)) return x == 0.0 ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::quiet_NaN();
    if (x == 1.0) return 0.0;
    if (std::isinf(x)) return x;
    return (dd_log(Dd(x)) / dd_ln10()).hi;
}

double pow(double x, double y) {
    if (y == 0.0) return 1.0;
    if (x == 1.0) return 1.0;
    const bool yint = y == std::floor(y) && std::fabs(y) < 9.0e15;
    if (yint && std::fabs(y) <= 2147483647.0) {   // integer powers: repeated double-double products (relative error ~ |y| 1e-32)
        long n = static_cast<long>(std::fabs(y));
        Dd r(1.0), b(x);
        while (n > 0) { if (n & 1) r = r * b; b = b * b; n >>= 1; }
        if (y < 0) r = Dd(1.0) / r;
        return r.hi;
    }
    if (x == 0.0) return y > 0 ? 0.0 : std::numeric_limits<double>::infinity();
    if (x < 0.0) {
        if (!yint) return std::numeric_limits<double>::quiet_NaN();
        const double a = pow(-x, y);
        return std::fmod(std::fabs(y), 2.0) == 1.0 ? -a : a;
    }
    const Dd l = x == 10.0 ? Dd(y) * tables().ln10 : dd_log(Dd(x)) * Dd(y);
    if (l.hi > 709.8) return std::numeric_limits<double>::infinity();
    if (l.hi < -745.2) return 0.0;
    if (l.hi > -708.0 && l.hi < 709.7) {
        const Dd v = fast_exp(l);
        double out;
        if (decided(v, std::fabs(v.hi) * kRel + std::fabs(l.hi) * 1e-31 * std::fabs(v.hi), out)) return out;
    }
    return dd_exp(l).hi;
}
double pow10_over20(double db) { return dd_pow10_over20(db).hi; }

double hypot(double x, double y) {
    if (std::isinf(x) || std::isinf(y)) return std::numeric_limits<double>::infinity();
    const Dd s = Dd(x) * Dd(x) + Dd(y) * Dd(y);
    if (s.hi == 0.0) return 0.0;
    return dd_sqrt(s).hi;
}

long double sin(long double x) { return x == 0.0L ? x : to_ld(dd_sin(from_ld(x))); }
long double cos(long double x) { return to_ld(dd_cos(from_ld(x))); }
long double hypot(long double x, long double y) {
    const Dd a = from_ld(x), b = from_ld(y);
    const Dd s = a * a + b * b;
    if (s.hi == 0.0) return 0.0L;
    return to_ld(dd_sqrt(s));
}

}  // namespace nava::fm
