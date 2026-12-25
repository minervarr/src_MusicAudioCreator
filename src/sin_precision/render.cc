#include "nava/render.hh"

#include "../detail.hh"
#include "nava/sampler.hh"
#include "instrumento_rapido.hh"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <set>
#include <stdexcept>
#include "nava/fmath.hh"
#include "nava/version.hh"

namespace nava {
using namespace detail;

std::uint64_t duration_frames(const Document& doc, std::uint32_t fs) {
    std::int64_t best = 0;
    for (const Tone& t : doc.tones)
        best = std::max(best, ceil_frames(t.start + t.duration + t.envelope.release, fs));
    for (const auto& v : inst::voces_rapidas(doc)) best = std::max(best, ceil_frames(v->fin, fs));
    return static_cast<std::uint64_t>(best);
}

RenderReport render(const Document& doc, std::uint32_t fs, std::uint64_t first, std::uint64_t count,
                    std::span<double> out) {
    return render(doc, fs, first, count, out, RenderOptions{});
}

RenderReport render(const Document& doc, std::uint32_t fs, std::uint64_t first, std::uint64_t count,
                    std::span<double> out, const RenderOptions& opts) {
    RenderReport rep;
    std::fill(out.begin(), out.end(), 0.0);
    if (fs == 0 || out.size() < 2 * count) return rep;
    std::set<std::string> warned;
    const std::int64_t lo = static_cast<std::int64_t>(first);
    const std::int64_t hi = lo + static_cast<std::int64_t>(count);

    for (size_t ti = 0; ti < doc.tones.size(); ++ti) {
        const Tone& t = doc.tones[ti];
        const Rational end = t.start + t.duration + t.envelope.release;
        std::int64_t a = std::max(lo, floor_frames(t.start, fs));
        std::int64_t b = std::min(hi, ceil_frames(end, fs));
        if (a >= b) continue;

        if (t.synth.active) {
            // continuous synthesis chain (docs/18 phase 3): one function of time, sampled by the same code as the exporter
            Document one;
            one.version = doc.version; one.unit = doc.unit; one.tones.push_back(t);
            Sampler sm(one, fs, SamplerOptions{0, opts.band_hz});
            for (auto& w : sm.warnings()) rep.warnings.push_back("tono " + std::to_string(ti + 1) + ": " + w);
            std::vector<double> l(static_cast<size_t>(b - a)), r(l.size());
            sm.eval(static_cast<std::uint64_t>(a), static_cast<std::uint64_t>(b - a), l.data(), r.data());
            for (std::int64_t n = a; n < b; ++n) {
                const size_t i = 2 * static_cast<size_t>(n - lo), j = static_cast<size_t>(n - a);
                out[i] += l[j]; out[i + 1] += r[j];
            }
            continue;
        }
        const double gain = std::pow(10.0, t.volume_db / 20.0);
        const double theta = (t.position + 1.0) * std::numbers::pi / 4.0;
        const double gl = gain * std::cos(theta), gr = gain * std::sin(theta);
        const double dur = to_double(t.duration);

        // usable harmonics (below Nyquist), with exact frequency numerator
        struct H { i128 pn; double amp; };
        std::vector<H> hs;
        const i128 modulus = (i128)t.frequency.den * fs;  // phase denominator
        for (const Harmonic& h : t.harmonics) {
            i128 pn = (i128)t.frequency.num * h.n;
            // the cut is the EXPORT's band, never part of the function
            const bool beyond = opts.band_hz > 0.0
                ? static_cast<double>(pn) / static_cast<double>(t.frequency.den) >= opts.band_hz
                : 2 * pn >= modulus;
            if (beyond) {
                if (warned.insert("n" + std::to_string(ti) + ":" + std::to_string(h.n)).second)
                    rep.warnings.push_back("tono " + std::to_string(ti + 1) + ", armonico " + std::to_string(h.n) +
                                           " fuera de la banda de esta exportacion (" + std::to_string(opts.band_hz > 0.0 ? opts.band_hz : fs / 2.0) + " Hz); el maestro lo conserva");
                continue;
            }
            hs.push_back({pn, h.amplitude});
        }
        if (hs.empty()) continue;

        for (std::int64_t n = a; n < b; ++n) {
            // seconds since tone start, exact integers until the final division
            i128 num = (i128)n * t.start.den - (i128)t.start.num * fs;
            double trel = static_cast<double>(num) / (static_cast<double>(t.start.den) * fs);
            double env = envelope_level(t.envelope, trel, dur);
            if (env == 0.0) continue;
            double s = 0.0;
            for (const H& h : hs) {
                i128 ph = (h.pn * n) % modulus;
                s += h.amp * std::sin(2.0 * std::numbers::pi * (static_cast<double>(ph) / static_cast<double>(modulus)));
            }
            s *= env;
            size_t i = 2 * static_cast<size_t>(n - lo);
            out[i] += s * gl;
            out[i + 1] += s * gr;
        }
    }
    // digital instruments (docs/26): the value of each voice at each sample instant (exact rational time, then double)
    for (const auto& v : inst::voces_rapidas(doc)) {
        const std::int64_t a = std::max(lo, floor_frames(v->inicio, fs));
        const std::int64_t b = std::min(hi, ceil_frames(v->fin, fs));
        const double span = to_double(v->fin - v->inicio);
        for (std::int64_t n = a; n < b; ++n) {
            const i128 num = static_cast<i128>(n) * v->inicio.den - static_cast<i128>(v->inicio.num) * fs;
            const double tau = static_cast<double>(num) / (static_cast<double>(v->inicio.den) * fs);
            if (tau < 0.0 || tau >= span) continue;
            double l, r;
            v->valor(tau, l, r);
            const size_t i = 2 * static_cast<size_t>(n - lo);
            out[i] += l; out[i + 1] += r;
        }
    }
    double peak = 0.0;
    for (double v : out.first(2 * count)) peak = std::max(peak, std::fabs(v));
    if (peak > 1.0) rep.warnings.push_back("la suma supera el maximo (pico " + std::to_string(peak) + "); no se recorta");
    return rep;
}

double preview_gain_db(std::span<const double> s) {
    double peak = 0.0;
    for (double v : s) peak = std::max(peak, std::fabs(v));
    if (peak <= 1.0) return 0.0;
    return -(std::ceil(20.0 * fm::log10(peak) * 100.0) + 1.0) / 100.0;
}

void write_preview_wav24(std::ostream& os, std::span<const double> s, std::uint32_t rate, double gain, const std::string& note) {
    auto put = [&](std::uint64_t v, int n) { for (int i = 0; i < n; ++i) os.put(static_cast<char>((v >> (8 * i)) & 0xFF)); };
    auto info = [](const char* id, std::string text) {   // one INFO sub-chunk, NUL-terminated, padded to even
        text.push_back('\0');
        if (text.size() & 1) text.push_back('\0');
        std::string c(id, 4);
        for (int i = 0; i < 4; ++i) c.push_back(static_cast<char>((text.size() >> (8 * i)) & 0xFF));
        return c + text;
    };
    const std::string list = std::string("INFO") + info("ICMT", std::string(kPreviewMark) + (note.empty() ? "" : ". " + note)) +
                             info("ISFT", "nava " + std::string(version()));
    const std::uint64_t frames = s.size() / 2, data = frames * 6;
    if (data + list.size() + 64 > 0xFFFFFFF0ull) throw std::length_error("la vista previa pasa de 4 GiB: use una tasa menor");
    os.write("RIFF", 4); put(4 + (8 + 16) + (8 + list.size()) + (8 + data + (data & 1)), 4); os.write("WAVE", 4);
    os.write("fmt ", 4); put(16, 4); put(1, 2); put(2, 2); put(rate, 4); put(std::uint64_t(rate) * 6, 4); put(6, 2); put(24, 2);
    os.write("LIST", 4); put(list.size(), 4); os.write(list.data(), static_cast<std::streamsize>(list.size()));
    os.write("data", 4); put(data, 4);
    const double full = 8388607.0;
    std::string buf;
    buf.reserve(6 * 4096);
    for (std::size_t i = 0; i < s.size(); ++i) {
        const double v = s[i] * gain;
        if (!(std::fabs(v) <= 1.0)) throw std::domain_error("la vista previa pasa de la escala completa despues de la ganancia (nunca se recorta)");
        const std::int32_t q = static_cast<std::int32_t>(std::lround(v * full));
        for (int b = 0; b < 3; ++b) buf.push_back(static_cast<char>((static_cast<std::uint32_t>(q) >> (8 * b)) & 0xFF));
        if (buf.size() >= 6 * 4096) { os.write(buf.data(), static_cast<std::streamsize>(buf.size())); buf.clear(); }
    }
    os.write(buf.data(), static_cast<std::streamsize>(buf.size()));
    if (data & 1) os.put('\0');
}

}  // namespace nava
