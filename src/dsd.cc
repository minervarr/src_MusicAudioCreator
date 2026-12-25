#include "nava/dsd.hh"
#include "nava/fmath.hh"

#include <algorithm>
#include <numbers>
#include <stdexcept>

namespace nava {
namespace {

template <class T> using Cx = std::complex<T>;

// Roots of the Legendre polynomial P_n, ascending (Newton on the recurrence).
template <class T> std::vector<T> legendre_roots(int n) {
    std::vector<T> r;
    for (int i = 1; i <= n; ++i) {
        T x = fm::cos(std::numbers::pi_v<T> * (static_cast<T>(i) - T(0.25)) / (static_cast<T>(n) + T(0.5)));
        for (int it = 0; it < 100; ++it) {
            T p0 = 1, p1 = x;
            for (int k = 2; k <= n; ++k) {
                T p2 = (static_cast<T>(2 * k - 1) * x * p1 - static_cast<T>(k - 1) * p0) / static_cast<T>(k);
                p0 = p1; p1 = p2;
            }
            T dp = static_cast<T>(n) * (x * p1 - p0) / (x * x - 1);
            T dx = p1 / dp;
            x -= dx;
            if (std::fabs(dx) < std::numeric_limits<T>::epsilon() * 4) break;
        }
        r.push_back(x);
    }
    std::sort(r.begin(), r.end());
    return r;
}

// Poles of a high-pass Butterworth of cut-off wc, mapped with the bilinear transform (T = 1).
template <class T> std::vector<Cx<T>> butterworth_hp_poles(int order, T wc) {
    std::vector<Cx<T>> poles;
    for (int k = 0; k < order; ++k) {
        T ang = std::numbers::pi_v<T> * static_cast<T>(2 * k + 1 + order) / static_cast<T>(2 * order);
        Cx<T> p_lp = Cx<T>(fm::cos(ang), fm::sin(ang));
        Cx<T> s = wc / p_lp;
        poles.push_back((Cx<T>(1) + s / T(2)) / (Cx<T>(1) - s / T(2)));
    }
    return poles;
}

template <class T> T max_gain(int, const std::vector<T>& zero_theta, const std::vector<Cx<T>>& poles, int grid) {
    T best = 0;
    for (int i = 1; i <= grid; ++i) {
        T th = std::numbers::pi_v<T> * static_cast<T>(i) / static_cast<T>(grid);
        Cx<T> zi(fm::cos(th), -fm::sin(th));
        Cx<T> num(1), den(1);
        for (T c : zero_theta) num *= Cx<T>(1) - Cx<T>(fm::cos(c), fm::sin(c)) * zi;
        for (const Cx<T>& p : poles) den *= Cx<T>(1) - p * zi;
        { const Cx<T> q = num / den; best = std::max(best, fm::hypot(q.real(), q.imag())); }
    }
    return best;
}

template <class T> T find_cutoff(int order, const std::vector<T>& zeros, double h_inf) {
    auto bisect = [&](const std::vector<T>& zs, T lo, T hi) {
        for (int it = 0; it < 80; ++it) {
            T mid = std::sqrt(lo * hi);
            if (max_gain<T>(order, zs, butterworth_hp_poles<T>(order, mid), 4096) > static_cast<T>(h_inf)) hi = mid;
            else lo = mid;
        }
        return lo;
    };
    T wc = bisect(std::vector<T>(static_cast<size_t>(order), 0), T(1e-6), T(3.0));
    bool any = std::any_of(zeros.begin(), zeros.end(), [](T z) { return z != 0; });
    if (any) wc = bisect(zeros, wc / 2, wc * 2);
    return wc;
}

// Group roots in second-order sections (complex pairs, then two reals) and one first-order.
template <class T> std::vector<std::pair<T, T>> sections_from_roots(const std::vector<Cx<T>>& roots) {
    std::vector<std::pair<T, T>> sec;
    std::vector<T> reals;
    for (const Cx<T>& r : roots) {
        if (r.imag() > T(1e-12)) sec.push_back({-2 * r.real(), std::norm(r)});
        else if (std::fabs(r.imag()) <= T(1e-12)) reals.push_back(r.real());
    }
    std::sort(reals.begin(), reals.end());
    while (reals.size() >= 2) {
        T r1 = reals.back(); reals.pop_back();
        T r2 = reals.back(); reals.pop_back();
        sec.push_back({-(r1 + r2), r1 * r2});
    }
    if (!reals.empty()) sec.push_back({-reals[0], 0});
    return sec;
}

template <class T> std::vector<T> poly_from_roots(const std::vector<Cx<T>>& roots) {
    std::vector<Cx<T>> c{Cx<T>(1)};
    for (const Cx<T>& r : roots) {
        std::vector<Cx<T>> nw = c;
        nw.push_back(Cx<T>(0));
        for (size_t i = 0; i < c.size(); ++i) nw[i + 1] -= r * c[i];
        c = nw;
    }
    std::vector<T> out;
    for (const Cx<T>& v : c) {
        if (std::fabs(v.imag()) > T(1e-9)) throw std::invalid_argument("el polinomio del lazo no es real");
        out.push_back(v.real());
    }
    return out;
}

// CPython >= 3.12 sum() of floats: Kahan-Babuska-Neumaier (the reference model's arithmetic).
template <class T, class F> T py_sum(size_t n, F term) {
    T f = 0, c = 0;
    for (size_t i = 0; i < n; ++i) {
        const T x = term(i);
        const T t = f + x;
        if (std::fabs(f) >= std::fabs(x)) c += (f - t) + x;
        else c += (x - t) + f;
        f = t;
    }
    if (c != 0 && std::isfinite(c)) f += c;
    return f;
}

}  // namespace

template <class T> LoopDesign<T> design_loop(int order, double fs, double zeros_band_hz, double h_inf) {
    if (order < 1 || order > 15) throw std::invalid_argument("orden del lazo fuera de 1..15");
    if (!(fs > 0) || !(h_inf > 1.0)) throw std::invalid_argument("tasa o max|H| invalidos");
    if (zeros_band_hz < 0 || zeros_band_hz > fs / 16) throw std::invalid_argument("banda de ceros fuera de 0..fs/16");
    std::vector<T> zth(static_cast<size_t>(order), 0);
    if (zeros_band_hz > 0) {
        T th_b = 2 * std::numbers::pi_v<T> * static_cast<T>(zeros_band_hz) / static_cast<T>(fs);
        auto roots = legendre_roots<T>(order);
        for (size_t i = 0; i < roots.size(); ++i) zth[i] = roots[i] * th_b;
    }
    LoopDesign<T> d;
    d.order = order;
    d.cutoff = find_cutoff<T>(order, zth, h_inf);
    auto poles = butterworth_hp_poles<T>(order, d.cutoff);
    std::vector<Cx<T>> zroots;
    for (T c : zth) zroots.push_back(Cx<T>(fm::cos(c), fm::sin(c)));
    auto num = sections_from_roots<T>(zroots);
    auto den = sections_from_roots<T>(poles);
    if (num.size() != den.size()) throw std::invalid_argument("secciones de numerador y denominador no casan");
    auto by_order = [](const std::pair<T, T>& a, const std::pair<T, T>& b) { return (a.second == 0) < (b.second == 0); };
    std::stable_sort(num.begin(), num.end(), by_order);
    std::stable_sort(den.begin(), den.end(), by_order);
    for (size_t i = 0; i < num.size(); ++i) d.sections.push_back({num[i].first, num[i].second, den[i].first, den[i].second});
    d.b = poly_from_roots<T>(zroots);
    d.a = poly_from_roots<T>(poles);
    d.h_inf_real = max_gain<T>(order, zth, poles, 4096);
    return d;
}

template <class T> double loop_gain(const LoopDesign<T>& d, double theta) {
    Cx<T> zi(fm::cos(static_cast<T>(theta)), -fm::sin(static_cast<T>(theta)));
    Cx<T> h(1);
    for (const Section<T>& s : d.sections)
        h *= (Cx<T>(1) + s.b1 * zi + s.b2 * zi * zi) / (Cx<T>(1) + s.a1 * zi + s.a2 * zi * zi);
    return static_cast<double>(fm::hypot(h.real(), h.imag()));
}

template <class T> SigmaDelta<T>::SigmaDelta(const LoopDesign<T>& d, double s_limit, bool python_sum)
    : ns_(d.sections.size()), limit_(s_limit), py_sum_(python_sum) {
    if (ns_ > kMaxSections) throw std::invalid_argument("demasiadas secciones en el lazo");
    for (std::size_t i = 0; i < ns_; ++i) sec_[i] = d.sections[i];
}

template <class T> T SigmaDelta<T>::python_sum_states() const {
    return py_sum<T>(ns_, [&](size_t i) { return z1_[i]; });
}

template <class T> SigmaDeltaDirect<T>::SigmaDeltaDirect(const LoopDesign<T>& d, double s_limit, bool python_sum)
    : limit_(s_limit), py_sum_(python_sum) {
    const size_t n = d.a.size() - 1;
    for (size_t k = 1; k <= n; ++k) { c_.push_back(d.b[k] - d.a[k]); ak_.push_back(d.a[k]); }
    eh_.assign(n, T(0));
    sh_.assign(n, T(0));
}

template <class T> bool SigmaDeltaDirect<T>::step(double u) {
    T s = 0, t = 0;
    if (py_sum_) {
        s = py_sum<T>(c_.size(), [&](size_t i) { return c_[i] * eh_[i]; });
        t = py_sum<T>(ak_.size(), [&](size_t i) { return ak_[i] * sh_[i]; });
    } else {
        for (size_t i = 0; i < c_.size(); ++i) s += c_[i] * eh_[i];
        for (size_t i = 0; i < ak_.size(); ++i) t += ak_[i] * sh_[i];
    }
    s = s - t;
    const double sd = static_cast<double>(s);
    if (sd > limit_ || sd < -limit_) { unstable_ = true; return false; }
    const T w = static_cast<T>(u) + s;
    const bool one = w >= 0;
    const T e = (one ? T(1) : T(-1)) - w;
    for (size_t i = eh_.size() - 1; i > 0; --i) { eh_[i] = eh_[i - 1]; sh_[i] = sh_[i - 1]; }
    eh_[0] = e;
    sh_[0] = s;
    return one;
}

template LoopDesign<double> design_loop<double>(int, double, double, double);
template LoopDesign<long double> design_loop<long double>(int, double, double, double);
template double loop_gain<double>(const LoopDesign<double>&, double);
template double loop_gain<long double>(const LoopDesign<long double>&, double);
template class SigmaDelta<double>;
template class SigmaDelta<long double>;
template class SigmaDeltaDirect<double>;
template class SigmaDeltaDirect<long double>;

// ------------------------------------------------------------------- DSF --------
namespace {
void put_le(std::ostream& os, std::uint64_t v, int bytes) {
    for (int i = 0; i < bytes; ++i) os.put(static_cast<char>((v >> (8 * i)) & 0xFF));
}
}  // namespace

void write_dsf(std::ostream& os, const BitStream& left, const BitStream& right, std::uint32_t rate) {
    if (left.size() != right.size()) throw std::invalid_argument("los dos canales DSD deben tener los mismos bits");
    constexpr std::uint64_t kBlock = 4096;
    const std::uint64_t bytes = (left.size() + 7) / 8;
    const std::uint64_t blocks = (bytes + kBlock - 1) / kBlock;
    const std::uint64_t payload = blocks * kBlock * 2;
    os.write("DSD ", 4); put_le(os, 28, 8); put_le(os, 28 + 52 + 12 + payload, 8); put_le(os, 0, 8);
    os.write("fmt ", 4); put_le(os, 52, 8);
    put_le(os, 1, 4);          // format version
    put_le(os, 0, 4);          // format id: DSD raw
    put_le(os, 2, 4);          // channel type: stereo
    put_le(os, 2, 4);          // channels
    put_le(os, rate, 4);
    put_le(os, 1, 4);          // bits per sample: 1 = LSB first
    put_le(os, left.size(), 8);
    put_le(os, kBlock, 4);
    put_le(os, 0, 4);
    os.write("data", 4); put_le(os, 12 + payload, 8);
    // Whatever the caller did not fill is padded with the DSD idle pattern 0x69 (01101001: zero mean, no DC), never with 0x00
    // (= -1 held, full-scale negative DC). The exporter fills whole blocks with real loop output, so it never reaches this.
    constexpr unsigned char kIdle = 0x69;
    const unsigned tail_bits = static_cast<unsigned>(left.size() & 7);   // used bits of a last partial byte
    std::vector<char> blk(kBlock);
    for (std::uint64_t b = 0; b < blocks; ++b) {
        for (const BitStream* ch : {&left, &right}) {
            std::fill(blk.begin(), blk.end(), static_cast<char>(kIdle));
            const std::uint64_t from = b * kBlock;
            const std::uint64_t n = from < bytes ? std::min(kBlock, bytes - from) : 0;
            for (std::uint64_t i = 0; i < n; ++i) {
                unsigned char v = ch->bytes()[from + i];
                if (tail_bits && from + i == bytes - 1) {   // unused high bits of a partial last byte: idle pattern too
                    const unsigned char used = static_cast<unsigned char>((1u << tail_bits) - 1u);
                    v = static_cast<unsigned char>((v & used) | (kIdle & ~used));
                }
                blk[i] = static_cast<char>(v);
            }
            os.write(blk.data(), static_cast<std::streamsize>(kBlock));
        }
    }
}

// ------------------------------------------------------------------- DFF --------
namespace {
void put_be(std::ostream& os, std::uint64_t v, int bytes) {
    for (int i = bytes - 1; i >= 0; --i) os.put(static_cast<char>((v >> (8 * i)) & 0xFF));
}
unsigned char reverse_bits(unsigned char v) {
    v = static_cast<unsigned char>(((v & 0xF0u) >> 4) | ((v & 0x0Fu) << 4));
    v = static_cast<unsigned char>(((v & 0xCCu) >> 2) | ((v & 0x33u) << 2));
    return static_cast<unsigned char>(((v & 0xAAu) >> 1) | ((v & 0x55u) << 1));
}
}  // namespace

void write_dff(std::ostream& os, const BitStream& left, const BitStream& right, std::uint32_t rate) {
    if (left.size() != right.size()) throw std::invalid_argument("los dos canales DSD deben tener los mismos bits");
    const std::uint64_t bytes = (left.size() + 7) / 8;
    const std::uint64_t data = 2 * bytes;
    constexpr std::uint64_t kProp = 4 + (12 + 4) + (12 + 10) + (12 + 20) + (12 + 8) + (12 + 2);   // "SND " + FS, CHNL, CMPR (19 + pad), ABSS, LSCO
    os.write("FRM8", 4); put_be(os, 4 + (12 + 4) + (12 + kProp) + (12 + data), 8); os.write("DSD ", 4);
    os.write("FVER", 4); put_be(os, 4, 8); put_be(os, 0x01050000u, 4);
    os.write("PROP", 4); put_be(os, kProp, 8); os.write("SND ", 4);
    os.write("FS  ", 4); put_be(os, 4, 8); put_be(os, rate, 4);
    os.write("CHNL", 4); put_be(os, 10, 8); put_be(os, 2, 2); os.write("SLFT", 4); os.write("SRGT", 4);
    os.write("CMPR", 4); put_be(os, 19, 8); os.write("DSD ", 4); os.put(14); os.write("not compressed", 14); os.put(0);   // pad to even
    os.write("ABSS", 4); put_be(os, 8, 8); put_be(os, 0, 2); os.put(0); os.put(0); put_be(os, 0, 4);   // start time 00:00:00, sample 0
    os.write("LSCO", 4); put_be(os, 2, 8); put_be(os, 0, 2);                                           // loudspeakers: stereo
    os.write("DSD ", 4); put_be(os, data, 8);
    constexpr unsigned char kIdle = 0x69;
    const unsigned tail_bits = static_cast<unsigned>(left.size() & 7);
    std::vector<char> buf;
    buf.reserve(2 * 65536);
    for (std::uint64_t i = 0; i < bytes; ++i) {
        for (const BitStream* ch : {&left, &right}) {
            unsigned char v = ch->bytes()[i];
            if (tail_bits && i == bytes - 1) {
                const unsigned char used = static_cast<unsigned char>((1u << tail_bits) - 1u);
                v = static_cast<unsigned char>((v & used) | (kIdle & ~used));
            }
            buf.push_back(static_cast<char>(reverse_bits(v)));
        }
        if (buf.size() >= 2 * 65536) { os.write(buf.data(), static_cast<std::streamsize>(buf.size())); buf.clear(); }
    }
    os.write(buf.data(), static_cast<std::streamsize>(buf.size()));
}

}  // namespace nava
