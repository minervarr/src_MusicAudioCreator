// The faithful PCM: see ReferencePcm in include/nava/reference.hh and docs/23.
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "nava/reference.hh"

namespace nava {
namespace {
// Inline double-double multiply-add (Dekker splitting; the build has no FMA contraction, -ffp-contract=off), so the long sums
// of the convolution do not pay a function call per operation. Same accuracy class as the Dd operators (~1e-32 relative).
inline void split(double a, double& h, double& l) {
    const double c = 134217729.0 * a;   // 2^27 + 1
    h = c - (c - a);
    l = a - h;
}
inline void two_prod(double a, double b, double& p, double& e) {
    p = a * b;
    double ah, al, bh, bl;
    split(a, ah, al);
    split(b, bh, bl);
    e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
}
inline void two_sum(double a, double b, double& s, double& e) {
    s = a + b;
    const double bb = s - a;
    e = (a - (s - bb)) + (b - bb);
}
// acc += x * y, all double-double
inline void mac(double& acc_hi, double& acc_lo, const Dd& x, const Dd& y) {
    double p, pe;
    two_prod(x.hi, y.hi, p, pe);
    pe += x.hi * y.lo + x.lo * y.hi;
    double s, se;
    two_sum(acc_hi, p, s, se);
    se += acc_lo + pe;
    acc_hi = s + se;
    acc_lo = se - (acc_hi - s);
}

// truncated power-series product: out = a * b, degree <= D
void mul(const std::vector<Dd>& a, const std::vector<Dd>& b, std::vector<Dd>& out, int D) {
    std::vector<Dd> r(static_cast<std::size_t>(D) + 1, Dd(0.0));
    for (int i = 0; i <= D; ++i) {
        if (a[i].hi == 0.0) continue;
        for (int j = 0; i + j <= D; ++j) r[i + j] = r[i + j] + a[i] * b[j];
    }
    out.swap(r);
}
}  // namespace

struct ReferencePcm::Impl {
    std::unique_ptr<ReferenceDsd> ref;
    std::uint32_t fs = 0;
    std::uint64_t frames = 0;
    std::vector<Dd> c;          // (2N + 1) x (D + 1): coefficient of th^d in h(k - th), k = -N .. N
    std::vector<double> a;      // sum_d |c_kd|, per k
    double tau = 0.0;           // Taylor truncation bound per unit of mass
};

ReferencePcm::ReferencePcm(const Document& doc, std::uint32_t fs) : p_(new Impl) {
    constexpr int N = kHalfWidth, D = kDegree;
    constexpr std::size_t nd = D + 1;
    p_->fs = fs;
    p_->ref = std::make_unique<ReferenceDsd>(doc, fs, 1);
    // ReferenceDsd(kernel 1) frames = last sample touched by a sound + 1; samples -N .. that + N
    p_->frames = p_->ref->frames() + 2ull * N;

    const Dd pi = dd_pi();
    // sin(pi th) series
    std::vector<Dd> s(nd, Dd(0.0));
    {
        Dd t = pi;   // pi^j / j!
        for (int j = 1; j <= D; ++j) {
            if (j > 1) t = t * pi / Dd::from_int(j);
            if (j & 1) s[j] = ((j / 2) & 1) ? -t : t;
        }
    }
    // the Kaiser part: I0(beta sqrt(v)) = sum_m (K v)^m / (m!)^2, K = beta^2 / 4, by Horner on power series
    const Dd K = Dd(kBeta) * Dd(kBeta) / Dd(4.0);
    constexpr int M = 70;
    Dd i0b(1.0);
    for (int m = M; m >= 1; --m) i0b = Dd(1.0) + K * i0b / Dd::from_int(static_cast<i128_t>(m) * m);
    const Dd wden = i0b - Dd(1.0);
    const Dd nn = Dd::from_int(static_cast<i128_t>(N) * N);

    p_->c.assign((2 * static_cast<std::size_t>(N) + 1) * nd, Dd(0.0));
    p_->a.assign(2 * static_cast<std::size_t>(N) + 1, 0.0);
    std::vector<Dd> q(nd), pv(nd), S(nd), W(nd), h(nd);
    for (int k = 0; k <= N; ++k) {
        // sinc(k - th)
        std::fill(q.begin(), q.end(), Dd(0.0));
        if (k == 0) {
            Dd t(1.0);   // pi^(2m) / (2m+1)!
            for (int d = 0; d <= D; d += 2) {
                if (d > 0) t = t * pi * pi / Dd::from_int(static_cast<i128_t>(d) * (d + 1));
                q[d] = ((d / 2) & 1) ? -t : t;
            }
        } else {
            // sinc(k - th) = a(th) / (k - th), a = -(-1)^k sin(pi th) / pi; q_0 = 0, q_d = (a_d + q_{d-1}) / k
            const Dd kk = Dd::from_int(k);
            for (int d = 1; d <= D; ++d) {
                Dd ad = s[d] / pi;
                if (!(k & 1)) ad = -ad;
                q[d] = (ad + q[d - 1]) / kk;
            }
        }
        // p(th) = K v(th), v = 1 - ((k - th)/N)^2 = (N^2 - k^2)/N^2 + (2k/N^2) th - th^2/N^2
        std::fill(pv.begin(), pv.end(), Dd(0.0));
        pv[0] = K * Dd::from_int(static_cast<i128_t>(N) * N - static_cast<i128_t>(k) * k) / nn;
        pv[1] = K * Dd::from_int(2 * static_cast<i128_t>(k)) / nn;
        pv[2] = -(K / nn);
        std::fill(S.begin(), S.end(), Dd(0.0));
        S[0] = Dd(1.0);
        for (int m = M; m >= 1; --m) {
            mul(pv, S, S, D);
            const Dd inv = Dd(1.0) / Dd::from_int(static_cast<i128_t>(m) * m);
            for (int d = 0; d <= D; ++d) S[d] = S[d] * inv;
            S[0] = S[0] + Dd(1.0);
        }
        S[0] = S[0] - Dd(1.0);
        for (int d = 0; d <= D; ++d) W[d] = S[d] / wden;
        mul(q, W, h, D);
        // k >= 0 directly; -k by evenness: h(-k - th) = h(k + th), so its coefficients are (-1)^d of these
        double sum = 0.0;
        for (int d = 0; d <= D; ++d) {
            p_->c[static_cast<std::size_t>(N + k) * nd + d] = h[d];
            p_->c[static_cast<std::size_t>(N - k) * nd + d] = (d & 1) ? -h[d] : h[d];
            sum += std::fabs(h[d].hi);
        }
        p_->a[N + k] = p_->a[N - k] = sum;
    }
    // |h^(D+1)| <= (pi + beta/N)^(D+1) (the window's own derivatives scale with beta/N, and its size is <= 1); times (1/2)^(D+1)/(D+1)!
    double tau = 1.0;
    for (int j = 1; j <= D + 1; ++j) tau *= (M_PI + kBeta / N) * 0.5 / j;
    p_->tau = tau;
}
ReferencePcm::~ReferencePcm() = default;
std::uint32_t ReferencePcm::rate() const { return p_->fs; }
std::int64_t ReferencePcm::first_sample() const { return -kHalfWidth; }
std::uint64_t ReferencePcm::frames() const { return p_->frames; }

Dd ReferencePcm::kernel(std::int64_t k, double th) const {
    constexpr std::size_t nd = kDegree + 1;
    const Dd* ck = p_->c.data() + static_cast<std::size_t>(k + kHalfWidth) * nd;
    Dd v(0.0);
    for (std::size_t d = nd; d-- > 0;) v = v * Dd(th) + ck[d];
    return v;
}

void ReferencePcm::kernel_row(double th, Dd* out) const {
    if (!(std::fabs(th) <= 0.5)) throw std::logic_error("ReferencePcm::kernel_row: |th| > 1/2");
    for (std::int64_t k = -kHalfWidth; k <= kHalfWidth; ++k) out[k + kHalfWidth] = kernel(k, th);
}
double ReferencePcm::kernel_truncation() const { return p_->tau; }

void ReferencePcm::moments_alloc(std::int64_t lo, std::int64_t hi, Moments& m) const {
    constexpr std::size_t nd = kDegree + 1;
    m.lo = lo;
    m.n = static_cast<std::size_t>(hi - lo + 1);
    m.l.assign(m.n * nd, Dd(0.0));
    m.r.assign(m.n * nd, Dd(0.0));
    m.err.assign(m.n, 0.0);
    m.mass.assign(m.n, 0.0);
}

void ReferencePcm::moments_part(std::int64_t a, std::int64_t b, Moments& m, ReferenceStats* stats, double tol) const {
    constexpr std::size_t nd = kDegree + 1;
    if (a < m.lo || b >= m.lo + static_cast<std::int64_t>(m.n) || b < a) throw std::logic_error("ReferencePcm::moments_part: fuera de rango");
    const std::size_t o = static_cast<std::size_t>(a - m.lo);
    p_->ref->moments(a, b, kDegree, tol, m.l.data() + o * nd, m.r.data() + o * nd, m.err.data() + o, m.mass.data() + o, stats);
}

void ReferencePcm::moments_for(std::int64_t lo, std::int64_t hi, Moments& m, ReferenceStats* stats) const {
    moments_alloc(lo, hi, m);
    moments_part(lo, hi, m, stats);
}

namespace {
// Four consecutive samples at once (stage O of docs/24). Each lane is one sample with its OWN accumulators and exactly the scalar
// code's operations in the scalar code's order (k ascending, then d), so every lane gives the scalar result bit for bit. An interval
// without sound is skipped by the scalar code; here its lane keeps its accumulators unchanged (select), so not even the sign of a
// zero can differ. The bound needs no select: a silent interval adds +0 to a non-negative sum. Built for AVX2 when the CPU has it
// (no FMA: -ffp-contract=off and no fma target), else with SSE2: the same IEEE operations either way.
typedef double v4 __attribute__((vector_size(32)));
typedef long long m4 __attribute__((vector_size(32)));
__attribute__((always_inline)) inline void vsplit(const v4& a, v4& h, v4& l) {
    const v4 c = 134217729.0 * a;
    h = c - (c - a);
    l = a - h;
}
__attribute__((always_inline)) inline void vmac(v4& acc_hi, v4& acc_lo, double xh, double xl, const v4& yh, const v4& yl, const m4& live) {
    const v4 p = xh * yh;
    v4 ah, al, bh, bl;
    const v4 xv = {xh, xh, xh, xh};
    vsplit(xv, ah, al);
    vsplit(yh, bh, bl);
    v4 pe = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
    pe += xh * yl + xl * yh;
    const v4 s = acc_hi + p;
    const v4 bb = s - acc_hi;
    v4 se = (acc_hi - (s - bb)) + (p - bb);
    se += acc_lo + pe;
    const v4 nh = s + se;
    const v4 nl = se - (nh - s);
    acc_hi = live ? nh : acc_hi;
    acc_lo = live ? nl : acc_lo;
}
__attribute__((target_clones("avx2", "default")))
void combine4(const Dd* c, const double* a, double tau, const ReferencePcm::Moments& m, std::int64_t n, int N, std::size_t nd,
              Dd* left, Dd* right, double* bound) {
    v4 lh = {}, ll = {}, rh = {}, rl = {}, b = {};
    for (std::int64_t k = -N; k <= N; ++k) {
        const std::size_t i = static_cast<std::size_t>(n - k - m.lo);   // lanes use i, i+1, i+2, i+3
        const double* mass = m.mass.data() + i;
        const double* err = m.err.data() + i;
        const m4 live = {(mass[0] != 0.0 || err[0] != 0.0) ? -1LL : 0LL, (mass[1] != 0.0 || err[1] != 0.0) ? -1LL : 0LL,
                         (mass[2] != 0.0 || err[2] != 0.0) ? -1LL : 0LL, (mass[3] != 0.0 || err[3] != 0.0) ? -1LL : 0LL};
        if (!(live[0] | live[1] | live[2] | live[3])) continue;
        const Dd* ck = c + static_cast<std::size_t>(k + N) * nd;
        const Dd* ml = m.l.data() + i * nd;
        const Dd* mr = m.r.data() + i * nd;
        for (std::size_t d = 0; d < nd; ++d) {
            const v4 lyh = {ml[d].hi, ml[nd + d].hi, ml[2 * nd + d].hi, ml[3 * nd + d].hi};
            const v4 lyl = {ml[d].lo, ml[nd + d].lo, ml[2 * nd + d].lo, ml[3 * nd + d].lo};
            const v4 ryh = {mr[d].hi, mr[nd + d].hi, mr[2 * nd + d].hi, mr[3 * nd + d].hi};
            const v4 ryl = {mr[d].lo, mr[nd + d].lo, mr[2 * nd + d].lo, mr[3 * nd + d].lo};
            vmac(lh, ll, ck[d].hi, ck[d].lo, lyh, lyl, live);
            vmac(rh, rl, ck[d].hi, ck[d].lo, ryh, ryl, live);
        }
        const double ak = a[static_cast<std::size_t>(k + N)];
        const v4 ev = {err[0], err[1], err[2], err[3]}, mv = {mass[0], mass[1], mass[2], mass[3]};
        b += ak * ev + (tau + 1e-30 * ak) * 2.0 * mv;
    }
    for (int q = 0; q < 4; ++q) {
        left[q].hi = lh[q]; left[q].lo = ll[q];   // fields, not the constructor: clang's target_clones does not emit inline callees
        right[q].hi = rh[q]; right[q].lo = rl[q];
        bound[q] = b[q] * (1.0 + 1e-12);
    }
}
}  // namespace

void ReferencePcm::combine(const Moments& m, std::int64_t n0, std::size_t count, Dd* left, Dd* right, double* bound) const {
    constexpr int N = kHalfWidth;
    constexpr std::size_t nd = kDegree + 1;
    if (n0 - N < m.lo || n0 + static_cast<std::int64_t>(count) - 1 + N > m.lo + static_cast<std::int64_t>(m.n) - 1)
        throw std::logic_error("ReferencePcm::combine: faltan momentos");
    std::size_t j0 = 0;
    for (; j0 + 4 <= count; j0 += 4)
        combine4(p_->c.data(), p_->a.data(), p_->tau, m, n0 + static_cast<std::int64_t>(j0), N, nd, left + j0, right + j0, bound + j0);
    for (std::size_t j = j0; j < count; ++j) {
        const std::int64_t n = n0 + static_cast<std::int64_t>(j);
        double lh = 0.0, ll = 0.0, rh = 0.0, rl = 0.0, b = 0.0;
        for (std::int64_t k = -N; k <= N; ++k) {
            const std::size_t i = static_cast<std::size_t>(n - k - m.lo);
            const double mass = m.mass[i];
            if (mass == 0.0 && m.err[i] == 0.0) continue;   // no sound on this interval: all its moments are exactly 0
            const Dd* ck = p_->c.data() + static_cast<std::size_t>(k + N) * nd;
            const Dd* ml = m.l.data() + i * nd;
            const Dd* mr = m.r.data() + i * nd;
            for (std::size_t d = 0; d < nd; ++d) {
                mac(lh, ll, ck[d], ml[d]);
                mac(rh, rl, ck[d], mr[d]);
            }
            const double ak = p_->a[static_cast<std::size_t>(k + N)];
            b += ak * m.err[i] + (p_->tau + 1e-30 * ak) * 2.0 * mass;
        }
        left[j] = Dd(lh, ll);
        right[j] = Dd(rh, rl);
        bound[j] = b * (1.0 + 1e-12);
    }
}

void ReferencePcm::eval(std::int64_t n0, std::size_t count, Dd* left, Dd* right, double* bound, ReferenceStats* stats) const {
    Moments m;
    moments_for(n0 - kHalfWidth, n0 + static_cast<std::int64_t>(count) - 1 + kHalfWidth, m, stats);
    combine(m, n0, count, left, right, bound);
}

}  // namespace nava
