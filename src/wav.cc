#include "nava/wav.hh"

#include <cmath>
#include <cstring>
#include <stdexcept>
#include <vector>

namespace nava {
namespace {
void put(std::ostream& os, std::uint64_t v, int bytes) {
    for (int i = 0; i < bytes; ++i) os.put(static_cast<char>((v >> (8 * i)) & 0xFF));
}
void guid(std::ostream& os, std::uint16_t code) {  // KSDATAFORMAT_SUBTYPE_xxx
    put(os, code, 2);
    static const unsigned char tail[14] = {0, 0, 0, 0, 0x10, 0, 0x80, 0, 0, 0xAA, 0, 0x38, 0x9B, 0x71};
    os.write(reinterpret_cast<const char*>(tail), 14);
}
}  // namespace

WavWriter::WavWriter(std::ostream& os, std::uint32_t rate, WavFormat fmt, std::uint64_t frames)
    : os_(os), fmt_(fmt), bytes_(0), frames_(frames) {
    if (fmt.is_float ? (fmt.bits != 32 && fmt.bits != 64) : (fmt.bits < 1 || fmt.bits > 64))
        throw std::invalid_argument("formato WAV imposible");
    if (rate == 0) throw std::invalid_argument("tasa 0");
    bytes_ = fmt.is_float ? fmt.bits / 8 : (fmt.bits + 7) / 8;
    const std::uint64_t data = frames * 2 * static_cast<std::uint64_t>(bytes_);
    const bool rf64 = data + 100 > 0xFFFFFFFFull;
    const bool extensible = rf64 || fmt.is_float || fmt.bits > 24 || fmt.bits % 8 != 0;
    const std::uint64_t fmt_size = extensible ? 40 : 16;
    if (rf64) {
        os.write("RF64", 4); put(os, 0xFFFFFFFFull, 4); os.write("WAVE", 4);
        os.write("ds64", 4); put(os, 28, 4);
        put(os, 4 + (8 + 28) + (8 + fmt_size) + (8 + data + (data & 1)), 8);  // RIFF size = file size - 8
        put(os, data, 8); put(os, frames * 2, 8); put(os, 0, 4);
    } else {
        os.write("RIFF", 4); put(os, 4 + 8 + fmt_size + 8 + data + (data & 1), 4); os.write("WAVE", 4);
    }
    os.write("fmt ", 4); put(os, fmt_size, 4);
    put(os, extensible ? 0xFFFE : 1, 2);
    put(os, 2, 2); put(os, rate, 4);
    put(os, static_cast<std::uint64_t>(rate) * 2 * bytes_, 4);
    put(os, static_cast<std::uint64_t>(2 * bytes_), 2);
    put(os, static_cast<std::uint64_t>(8 * bytes_), 2);
    if (extensible) {
        put(os, 22, 2); put(os, static_cast<std::uint64_t>(fmt.bits), 2); put(os, 3, 4);
        guid(os, fmt.is_float ? 3 : 1);
    }
    os.write("data", 4); put(os, rf64 ? 0xFFFFFFFFull : data, 4);
}

void WavWriter::write_precise(std::span<const Dd> s, Dd gain) {
    if (fmt_.is_float) throw std::invalid_argument("write_precise: solo formatos enteros");
    if (written_ * 2 + s.size() > frames_ * 2) throw std::length_error("mas cuadros de los anunciados");
    const Dd scale = Dd(std::ldexp(1.0, fmt_.bits - 1)) - Dd(1.0);   // exact in double-double up to 64 bits
    const Dd one(1.0);
    for (const Dd raw : s) {
        const Dd v = raw * gain;
        if (one < v || v < -one) throw std::domain_error("muestra por encima de 0 dB en un formato entero: aplicar antes la ganancia constante declarada (no se recorta)");
        const std::int64_t q = dd_round_to_int64(v * scale);
        std::uint64_t u = static_cast<std::uint64_t>(q) << (8 * bytes_ - fmt_.bits);
        if (bytes_ == 1) u = (u + 128) & 0xFF;
        put(os_, u, bytes_);
    }
    written_ += s.size() / 2;
    if (written_ == frames_ && ((frames_ * 2 * static_cast<std::uint64_t>(bytes_)) & 1)) os_.put(0);
}

void WavWriter::write_codes(std::span<const std::uint64_t> words) {
    if (written_ * 2 + words.size() > frames_ * 2) throw std::length_error("mas cuadros de los anunciados");
    for (const std::uint64_t w : words) {
        if (fmt_.is_float) { put(os_, w, bytes_); continue; }
        const std::int64_t q = static_cast<std::int64_t>(w);
        const std::int64_t top = static_cast<std::int64_t>((fmt_.bits == 64 ? ~0ull >> 1 : (1ull << (fmt_.bits - 1)) - 1ull));
        if (q > top || q < -top) throw std::domain_error("muestra por encima de 0 dB en un formato entero: aplicar antes la ganancia constante declarada (no se recorta)");
        std::uint64_t u = static_cast<std::uint64_t>(q) << (8 * bytes_ - fmt_.bits);
        if (bytes_ == 1) u = (u + 128) & 0xFF;
        put(os_, u, bytes_);
    }
    written_ += words.size() / 2;
    if (written_ == frames_ && ((frames_ * 2 * static_cast<std::uint64_t>(bytes_)) & 1)) os_.put(0);
}

void WavWriter::set_dither(std::uint64_t seed) {
    if (fmt_.is_float || fmt_.bits < 2) throw std::invalid_argument("dither: solo formatos enteros de 2 bits o mas");
    dither_ = true;
    rng_.seed(seed);
}

void WavWriter::write(std::span<const double> s, double gain) {
    if (written_ * 2 + s.size() > frames_ * 2) throw std::length_error("mas cuadros de los anunciados");
    for (double raw : s) {
        const double v = raw * gain;
        if (fmt_.is_float) {
            if (fmt_.bits == 32) {
                float f = static_cast<float>(v);
                std::uint32_t b; std::memcpy(&b, &f, 4); put(os_, b, 4);
            } else {
                std::uint64_t b; std::memcpy(&b, &v, 8); put(os_, b, 8);
            }
        } else {
            if (!(std::fabs(v) <= 1.0)) throw std::domain_error("muestra por encima de 0 dB en un formato entero: aplicar antes la ganancia constante declarada (no se recorta)");
            const long double scale = std::ldexp(1.0L, fmt_.bits - 1) - 1.0L;
            long double x = static_cast<long double>(v) * scale;
            if (dither_) {
                constexpr long double k = 1.0L / 18446744073709551616.0L;   // 2^-64: uniform in [0, 1)
                const long double r1 = static_cast<long double>(rng_()) * k, r2 = static_cast<long double>(rng_()) * k;
                x += r1 - r2;
                if (!(std::fabs(x) <= scale)) throw std::domain_error("con dither la muestra pasaria el fondo de escala: dejar un paso de margen (dither_room) en la ganancia declarada; no se recorta");
            }
            const std::int64_t q = static_cast<std::int64_t>(std::llroundl(x));
            std::uint64_t u = static_cast<std::uint64_t>(q) << (8 * bytes_ - fmt_.bits);
            if (bytes_ == 1) u = (u + 128) & 0xFF;  // 8-bit WAV is unsigned
            put(os_, u, bytes_);
        }
    }
    written_ += s.size() / 2;
    if (written_ == frames_ && ((frames_ * 2 * static_cast<std::uint64_t>(bytes_)) & 1)) os_.put(0);
}

void write_wav24(std::ostream& os, std::span<const double> s, std::uint32_t rate) {
    WavWriter w(os, rate, WavFormat{24, false}, s.size() / 2);
    w.write(s, 1.0);
}
}
