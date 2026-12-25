// The .brava file (author's msgs 101-102; docs/24): the certified values of a faithful export BEFORE the format's last step, stored so
// that the slow part (more than 99 % of the time) can be computed little by little, in parts, on one or many computers, and joined.
//
// What it holds: per sample (PCM) or per bit (DSD) the value certified by the faithful reference, with its bound in PCM; never the
// PCM or the 1-bit stream themselves. What is left after it is cheap and done on one machine: the continuous peak, gain, dither and
// certified rounding (PCM); the 1-bit loop and its gain (DSD, which cannot be cut: every bit depends on the state before it).
//
// One .brava per piece and rate: a PCM one at 352800 Hz serves every format at that rate (f32, f64, 24 or 32 bits, with or without
// dither); it never serves another rate, and never DSD (msg 37). Its identity is the same key as the old work file (SHA-256 of the
// definition's version, the rate, the DSD kernel and the .nava text): files of another piece or rate are refused, never mixed.
//
// Layout (little endian), format 1:
//   [0, 512)                 header (see brava.cc)
//   [512, 512 + m)           one byte per chunk of the range: 1 = finished (written only after the data is on disk)
//   [512 + m, 512 + 33 m)    SHA-256 of each finished chunk's bytes (detects a damaged copy; equal SHA = identical bytes)
//   data (aligned to 4096)   chunk c: `per` columns of kChunk doubles, the same layout as the old .trabajo
// m = number of chunks of the range [a, b) the file covers. A whole-piece file has a = 0, b = all chunks; a part, any range.
#pragma once
#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace nava {

enum class BravaKind : std::uint32_t { Dsd = 1, Pcm = 2 };

struct BravaId {
    std::string key;                   // identity of the values: 64 hexadecimal characters
    BravaKind kind = BravaKind::Dsd;
    std::uint32_t per = 2;             // doubles per sample: DSD 2 (left, right); PCM 5 (left hi, lo, right hi, lo, bound)
    std::uint32_t rate = 0;
    std::uint64_t total = 0;           // samples (PCM frames, DSD bits per channel) of the whole piece
    std::string nava_sha;              // SHA-256 of the .nava text (information for the person; the key already covers it)
    std::uint32_t kernel = 0;          // DSD: B-spline order of the values (the key covers it; recorded to recompute a chunk). 0: not recorded
    bool same_values(const BravaId& o) const {
        return key == o.key && kind == o.kind && per == o.per && rate == o.rate && total == o.total;
    }
};

// The identity of a faithful export's values (the same formulas as the earlier .trabajo, so old files keep their key)
std::string dsd_values_key(unsigned multiple, int kernel, const std::string& nava_text);
std::string pcm_values_key(std::uint32_t rate, const std::string& nava_text);

std::string brava_describe(const BravaId& id);   // "DSD a 2822400 Hz, 112 896 000 valores por canal" (for messages)

// The part k of n (1-based) of a piece of `chunks` chunks, cut on multiples of `unit` chunks: [a, b). Parts may be empty when there
// are more parts than units.
void brava_part_range(std::uint64_t chunks, std::uint64_t unit, unsigned k, unsigned n, std::uint64_t& a, std::uint64_t& b);

class Brava {
public:
    static constexpr std::uint64_t kChunk = 4096;
    static constexpr std::uint64_t kHeader = 512;
    static constexpr std::uint32_t kFormat = 1;

    // Opens the file to compute chunks [a, b) of `id`: resumes it if it is the same id and range, otherwise creates it from zero.
    // `what` says which ("nuevo", "se reanuda", or why an existing file was redone). `keep`: made by `nava brava` (kept after an export).
    static std::unique_ptr<Brava> create_or_resume(const std::string& path, const BravaId& id, std::uint64_t a, std::uint64_t b,
                                                   bool keep, std::string& what);
    // An existing .brava, read only (from this run, an earlier one or another computer). Throws with a clear message.
    static std::unique_ptr<Brava> open_read(const std::string& path);
    // size in bytes of a complete .brava of `per` columns covering chunks [a, b)
    static std::uint64_t file_size(std::uint32_t per, std::uint64_t a, std::uint64_t b);
    ~Brava();
    Brava(const Brava&) = delete;
    Brava& operator=(const Brava&) = delete;

    const BravaId& id() const { return id_; }
    const std::string& path() const { return path_; }
    const std::string& program() const { return program_; }
    const std::string& created() const { return created_; }
    const std::string& math() const { return math_; }   // the maths the values were made with ("fm-1"; empty: before stage B2)
    bool keep() const { return keep_; }
    std::uint64_t first() const { return a_; }
    std::uint64_t end() const { return b_; }
    std::uint64_t chunks() const { return (id_.total + kChunk - 1) / kChunk; }   // of the whole piece
    std::uint64_t chunk_values(std::uint64_t c) const;
    bool done(std::uint64_t c) const { return c >= a_ && c < b_ && done_[c - a_] != 0; }
    std::uint64_t done_count() const;
    std::uint64_t bytes() const;   // size of the file when complete
    const std::array<std::uint8_t, 32>& stored_sha(std::uint64_t c) const { return sha_[c - a_]; }

    // chunk c (a <= c < b), `per` columns of chunk_values(c) doubles; thread-safe for different chunks. Not finished until mark_done.
    void put_cols(std::uint64_t c, const double* const* cols);
    void put_raw(std::uint64_t c, const double* chunk_layout);   // per * kChunk doubles, already in the file's layout
    void get_cols(std::uint64_t c, double* const* cols) const;
    // the data of these chunks is flushed to disk first, then they are recorded as finished
    void mark_done(const std::vector<std::uint64_t>& cs);
    // re-reads a finished chunk and compares it with its SHA-256 (thread-safe)
    bool verify(std::uint64_t c) const;
    std::uint64_t data_offset(std::uint64_t c) const;

    // A .trabajo of the earlier program (same key, same layout per chunk): its finished chunks are copied into this file, bit for bit.
    // Returns how many (0 if the file does not exist or is of another piece). The .trabajo is not touched.
    std::uint64_t import_trabajo(const std::string& trabajo_path);

private:
    Brava() = default;
    void write_at(const void* p, std::size_t n, std::uint64_t at);
    void read_at(void* p, std::size_t n, std::uint64_t at) const;
    std::uint64_t chunk_bytes() const { return std::uint64_t(id_.per) * kChunk * sizeof(double); }
    std::string path_, program_, created_, math_;
    BravaId id_;
    std::uint64_t a_ = 0, b_ = 0;
    bool keep_ = false, writable_ = false;
    int fd_ = -1;
    std::vector<char> done_;
    std::vector<std::array<std::uint8_t, 32>> sha_;
};

}  // namespace nava
