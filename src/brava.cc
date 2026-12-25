#include "nava/brava.hh"
#include "nava/fmath.hh"

#include "nava/sha256.hh"
#include "nava/version.hh"

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <bit>
#include <chrono>
#include <cstring>
#include <format>
#include <stdexcept>

static_assert(std::endian::native == std::endian::little, "el formato .brava es little endian");

namespace nava {
namespace {
// Header fields (format 1)
constexpr char kMagic[8] = {'B', 'R', 'A', 'V', 'A', '1', '\0', '\0'};
constexpr std::size_t kOffFormat = 8, kOffKind = 12, kOffPer = 16, kOffRate = 20, kOffTotal = 24, kOffChunk = 32, kOffA = 40,
                      kOffB = 48, kOffKey = 56, kOffNavaSha = 120, kOffProgram = 184, kOffCreated = 216, kOffKeep = 240, kOffKernel = 244, kOffMath = 248;
constexpr char kLegacyMagic[8] = {'N', 'A', 'V', 'A', 'U', 'R', 'E', 'F'};
constexpr std::uint64_t kLegacyHeader = 128;

template <class T> T get(const char* h, std::size_t at) { T v; std::memcpy(&v, h + at, sizeof(T)); return v; }
template <class T> void put(char* h, std::size_t at, T v) { std::memcpy(h + at, &v, sizeof(T)); }
std::string field(const char* h, std::size_t at, std::size_t n) {
    std::string s(h + at, n);
    s.resize(std::strlen(s.c_str()));
    return s;
}
void put_field(char* h, std::size_t at, std::size_t n, const std::string& s) { std::memcpy(h + at, s.data(), std::min(n, s.size())); }

std::uint64_t round_up(std::uint64_t x, std::uint64_t m) { return (x + m - 1) / m * m; }

std::string now_iso() {
    return std::format("{:%FT%TZ}", std::chrono::floor<std::chrono::seconds>(std::chrono::system_clock::now()));
}

std::string thousands(std::uint64_t v) {
    std::string s = std::to_string(v), out;
    for (std::size_t i = 0; i < s.size(); ++i) {
        if (i > 0 && (s.size() - i) % 3 == 0) out += ' ';
        out += s[i];
    }
    return out;
}
}  // namespace

std::string dsd_values_key(unsigned multiple, int kernel, const std::string& nava_text) {
    return sha256_hex(std::format("nava-referencia-1|{}|{}|{}", 44100u * multiple, kernel, nava_text));
}
std::string pcm_values_key(std::uint32_t rate, const std::string& nava_text) {
    return sha256_hex(std::format("nava-pcm-fiel-1|{}|{}", rate, nava_text));
}

std::string brava_describe(const BravaId& id) {
    return std::format("{} a {} Hz, {} {} por canal", id.kind == BravaKind::Dsd ? "DSD" : "PCM", id.rate, thousands(id.total),
                       id.kind == BravaKind::Dsd ? "bits" : "muestras");
}

void brava_part_range(std::uint64_t chunks, std::uint64_t unit, unsigned k, unsigned n, std::uint64_t& a, std::uint64_t& b) {
    if (n == 0 || k == 0 || k > n) throw std::invalid_argument("parte k/N: se espera 1 <= k <= N");
    unit = std::max<std::uint64_t>(1, unit);
    const std::uint64_t units = (chunks + unit - 1) / unit;
    a = std::min(chunks, units * (k - 1) / n * unit);
    b = std::min(chunks, units * k / n * unit);
}

Brava::~Brava() { if (fd_ >= 0) ::close(fd_); }

std::uint64_t Brava::chunk_values(std::uint64_t c) const { return std::min(kChunk, id_.total - c * kChunk); }

std::uint64_t Brava::done_count() const { return static_cast<std::uint64_t>(std::count(done_.begin(), done_.end(), 1)); }

std::uint64_t Brava::data_offset(std::uint64_t c) const {
    const std::uint64_t m = b_ - a_;
    return round_up(kHeader + 33 * m, 4096) + (c - a_) * chunk_bytes();
}

std::uint64_t Brava::bytes() const { return data_offset(b_); }

std::uint64_t Brava::file_size(std::uint32_t per, std::uint64_t a, std::uint64_t b) {
    return round_up(kHeader + 33 * (b - a), 4096) + (b - a) * std::uint64_t(per) * kChunk * sizeof(double);
}

void Brava::write_at(const void* p, std::size_t n, std::uint64_t at) {
    const char* q = static_cast<const char*>(p);
    while (n > 0) {
        const ssize_t w = ::pwrite(fd_, q, n, static_cast<off_t>(at));
        if (w <= 0) throw std::runtime_error("no se pudo escribir " + path_ + " (disco lleno?)");
        q += w; n -= static_cast<std::size_t>(w); at += static_cast<std::uint64_t>(w);
    }
}

void Brava::read_at(void* p, std::size_t n, std::uint64_t at) const {
    char* q = static_cast<char*>(p);
    while (n > 0) {
        const ssize_t w = ::pread(fd_, q, n, static_cast<off_t>(at));
        if (w <= 0) throw std::runtime_error("no se pudo leer " + path_ + " (archivo cortado?)");
        q += w; n -= static_cast<std::size_t>(w); at += static_cast<std::uint64_t>(w);
    }
}

std::unique_ptr<Brava> Brava::open_read(const std::string& path) {
    std::unique_ptr<Brava> f(new Brava());
    f->path_ = path;
    f->fd_ = ::open(path.c_str(), O_RDONLY);
    if (f->fd_ < 0) throw std::runtime_error("no se puede abrir " + path);
    char h[kHeader] = {};
    if (::pread(f->fd_, h, kHeader, 0) != static_cast<ssize_t>(kHeader) || std::memcmp(h, kMagic, 8) != 0)
        throw std::runtime_error(path + " no es un archivo .brava");
    if (get<std::uint32_t>(h, kOffFormat) != kFormat)
        throw std::runtime_error(std::format("{} es un .brava de formato {}; este programa lee el formato {}", path, get<std::uint32_t>(h, kOffFormat), kFormat));
    if (get<std::uint64_t>(h, kOffChunk) != kChunk) throw std::runtime_error(path + ": tamano de trozo distinto");
    f->id_.kind = static_cast<BravaKind>(get<std::uint32_t>(h, kOffKind));
    f->id_.per = get<std::uint32_t>(h, kOffPer);
    f->id_.rate = get<std::uint32_t>(h, kOffRate);
    f->id_.total = get<std::uint64_t>(h, kOffTotal);
    f->id_.key = field(h, kOffKey, 64);
    f->id_.nava_sha = field(h, kOffNavaSha, 64);
    f->program_ = field(h, kOffProgram, 32);
    f->created_ = field(h, kOffCreated, 24);
    f->keep_ = h[kOffKeep] != 0;
    f->id_.kernel = get<std::uint32_t>(h, kOffKernel);
    f->math_ = field(h, kOffMath, 16);
    f->a_ = get<std::uint64_t>(h, kOffA);
    f->b_ = get<std::uint64_t>(h, kOffB);
    if ((f->id_.kind != BravaKind::Dsd && f->id_.kind != BravaKind::Pcm) || f->id_.per == 0 || f->id_.per > 16 ||
        f->a_ > f->b_ || f->b_ > f->chunks())
        throw std::runtime_error(path + ": cabecera .brava danada");
    const std::uint64_t m = f->b_ - f->a_;
    f->done_.assign(m, 0);
    f->sha_.assign(m, {});
    if (m > 0) {
        f->read_at(f->done_.data(), m, kHeader);
        f->read_at(f->sha_.data(), 32 * m, kHeader + m);
    }
    return f;
}

std::unique_ptr<Brava> Brava::create_or_resume(const std::string& path, const BravaId& id, std::uint64_t a, std::uint64_t b, bool keep,
                                               std::string& what) {
    {   // the same values and range already there: resume
        struct stat st;
        if (::stat(path.c_str(), &st) == 0) {
            try {
                auto old = open_read(path);
                if (old->id().same_values(id) && old->first() == a && old->end() == b) {
                    ::close(old->fd_);
                    old->fd_ = ::open(path.c_str(), O_RDWR);
                    if (old->fd_ < 0) throw std::runtime_error("no se puede escribir en " + path);
                    old->writable_ = true;
                    what = "se reanuda";
                    return old;
                }
                what = old->id().same_values(id) ? "otro rango de la misma pieza: se rehace" : "era de otra pieza, tasa o definicion: se rehace";
            } catch (const std::runtime_error& e) {
                what = std::string("no era un .brava valido (") + e.what() + "): se rehace";
            }
        } else {
            what = "nuevo";
        }
    }
    if (id.key.size() != 64) throw std::logic_error("Brava: la clave debe tener 64 caracteres");
    std::unique_ptr<Brava> f(new Brava());
    f->path_ = path;
    f->id_ = id;
    f->a_ = a;
    f->b_ = b;
    f->keep_ = keep;
    f->writable_ = true;
    f->program_ = std::string("nava ") + std::string(version());
    f->created_ = now_iso();
    if (a > b || b > f->chunks()) throw std::logic_error("Brava: rango fuera de la pieza");
    f->fd_ = ::open(path.c_str(), O_RDWR | O_CREAT | O_TRUNC, 0644);
    if (f->fd_ < 0) throw std::runtime_error("no se puede crear " + path);
    char h[kHeader] = {};
    std::memcpy(h, kMagic, 8);
    put<std::uint32_t>(h, kOffFormat, kFormat);
    put<std::uint32_t>(h, kOffKind, static_cast<std::uint32_t>(id.kind));
    put<std::uint32_t>(h, kOffPer, id.per);
    put<std::uint32_t>(h, kOffRate, id.rate);
    put<std::uint64_t>(h, kOffTotal, id.total);
    put<std::uint64_t>(h, kOffChunk, kChunk);
    put<std::uint64_t>(h, kOffA, a);
    put<std::uint64_t>(h, kOffB, b);
    put_field(h, kOffKey, 64, id.key);
    put_field(h, kOffNavaSha, 64, id.nava_sha);
    put_field(h, kOffProgram, 32, f->program_);
    put_field(h, kOffCreated, 24, f->created_);
    h[kOffKeep] = keep ? 1 : 0;
    put<std::uint32_t>(h, kOffKernel, id.kernel);
    f->math_ = fm::kMathId;
    put_field(h, kOffMath, 16, f->math_);
    f->write_at(h, kHeader, 0);
    // the whole size at once (sparse: the holes take no disk until written); the map and the SHA table start as zeros
    if (::ftruncate(f->fd_, static_cast<off_t>(f->bytes())) != 0) throw std::runtime_error("no se puede dimensionar " + path);
    f->done_.assign(b - a, 0);
    f->sha_.assign(b - a, {});
    return f;
}

void Brava::put_raw(std::uint64_t c, const double* all) {
    if (!writable_ || c < a_ || c >= b_) throw std::logic_error("Brava::put: trozo fuera del rango del archivo");
    const std::size_t n = static_cast<std::size_t>(chunk_bytes());
    write_at(all, n, data_offset(c));
    Sha256 s;
    s.update(all, n);
    sha_[c - a_] = s.digest();
    write_at(sha_[c - a_].data(), 32, kHeader + (b_ - a_) + 32 * (c - a_));
}

void Brava::put_cols(std::uint64_t c, const double* const* cols) {
    const std::uint64_t n = chunk_values(c);
    std::vector<double> all(id_.per * kChunk, 0.0);   // the tail of the last chunk stays 0 (part of its SHA)
    for (unsigned k = 0; k < id_.per; ++k) std::memcpy(all.data() + k * kChunk, cols[k], n * sizeof(double));
    put_raw(c, all.data());
}

void Brava::get_cols(std::uint64_t c, double* const* cols) const {
    const std::uint64_t n = chunk_values(c);
    for (unsigned k = 0; k < id_.per; ++k) read_at(cols[k], n * sizeof(double), data_offset(c) + k * kChunk * sizeof(double));
}

void Brava::mark_done(const std::vector<std::uint64_t>& cs) {
    if (cs.empty()) return;
    if (::fdatasync(fd_) != 0) throw std::runtime_error("no se pudo asegurar " + path_ + " en el disco");
    const char one = 1;
    for (std::uint64_t c : cs) {
        if (c < a_ || c >= b_) throw std::logic_error("Brava::mark_done: trozo fuera del rango");
        done_[c - a_] = 1;
        write_at(&one, 1, kHeader + (c - a_));
    }
}

bool Brava::verify(std::uint64_t c) const {
    if (!done(c)) return false;
    std::vector<char> buf(static_cast<std::size_t>(chunk_bytes()));
    read_at(buf.data(), buf.size(), data_offset(c));
    Sha256 s;
    s.update(buf.data(), buf.size());
    return s.digest() == sha_[c - a_];
}

std::uint64_t Brava::import_trabajo(const std::string& trabajo_path) {
    const int fd = ::open(trabajo_path.c_str(), O_RDONLY);
    if (fd < 0) return 0;
    char h[kLegacyHeader] = {};
    std::uint64_t copied = 0;
    try {
        if (::pread(fd, h, kLegacyHeader, 0) != static_cast<ssize_t>(kLegacyHeader) || std::memcmp(h, kLegacyMagic, 8) != 0) { ::close(fd); return 0; }
        const std::uint64_t nb = get<std::uint64_t>(h, 8), ck = get<std::uint64_t>(h, 16), done = get<std::uint64_t>(h, 24);
        std::string key = id_.key.substr(0, 64);
        key.resize(64, '\0');
        if (nb != id_.total || ck != kChunk || std::string(h + 32, 64) != key || done > chunks() || a_ != 0 || b_ < done) { ::close(fd); return 0; }
        std::vector<double> all(id_.per * kChunk);
        const std::size_t n = static_cast<std::size_t>(chunk_bytes());
        std::vector<std::uint64_t> cs;
        for (std::uint64_t c = 0; c < done; ++c) {
            char* q = reinterpret_cast<char*>(all.data());
            std::size_t left = n;
            std::uint64_t at = kLegacyHeader + c * n;
            while (left > 0) {
                const ssize_t r = ::pread(fd, q, left, static_cast<off_t>(at));
                if (r <= 0) throw std::runtime_error("no se pudo leer " + trabajo_path);
                q += r; left -= static_cast<std::size_t>(r); at += static_cast<std::uint64_t>(r);
            }
            put_raw(c, all.data());
            cs.push_back(c);
        }
        mark_done(cs);
        copied = done;
    } catch (...) {
        ::close(fd);
        throw;
    }
    ::close(fd);
    return copied;
}

}  // namespace nava
