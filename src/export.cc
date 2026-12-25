#include "nava/export.hh"
#include "nava/fmath.hh"

#include "nava/brava.hh"
#include "nava/dsd.hh"
#include "nava/sha256.hh"
#include "nava/reference.hh"

#include <algorithm>
#include <map>
#include <cstring>
#include <fstream>
#include <chrono>
#include <atomic>
#include <condition_variable>
#include <cmath>
#include <format>
#include <memory>
#include <mutex>
#include <numbers>
#include <limits>
#include <random>
#include <span>
#include <thread>

namespace nava {
namespace {

// Minimal blocking thread pool: run(n, fn) calls fn(0..n-1) spread over the workers and waits.
class Pool {
public:
    explicit Pool(unsigned n) {
        if (n == 0) n = std::max(1u, std::thread::hardware_concurrency());
        for (unsigned i = 1; i < n; ++i) workers_.emplace_back([this] { loop(); });
        n_ = n;
    }
    ~Pool() {
        { std::lock_guard lk(m_); stop_ = true; ++gen_; }
        cv_.notify_all();
        for (auto& w : workers_) w.join();
    }
    unsigned size() const { return n_; }
    void run(std::size_t tasks, const std::function<void(std::size_t)>& fn) {
        if (tasks == 0) return;
        if (workers_.empty()) { for (std::size_t i = 0; i < tasks; ++i) fn(i); return; }
        {
            std::lock_guard lk(m_);
            fn_ = &fn; tasks_ = tasks; next_ = 0; active_ = static_cast<unsigned>(workers_.size()); ++gen_;
        }
        cv_.notify_all();
        work();
        std::unique_lock lk(m_);
        done_.wait(lk, [this] { return active_ == 0; });
    }
private:
    void work() {
        for (;;) {
            std::size_t i = next_.fetch_add(1);
            if (i >= tasks_) return;
            (*fn_)(i);
        }
    }
    void loop() {
        std::uint64_t seen = 0;
        for (;;) {
            {
                std::unique_lock lk(m_);
                cv_.wait(lk, [&] { return gen_ != seen; });
                seen = gen_;
                if (stop_) return;
            }
            work();
            { std::lock_guard lk(m_); --active_; }
            done_.notify_all();
        }
    }
    std::vector<std::thread> workers_;
    std::mutex m_;
    std::condition_variable cv_, done_;
    const std::function<void(std::size_t)>* fn_ = nullptr;
    std::size_t tasks_ = 0;
    std::atomic<std::size_t> next_{0};
    unsigned active_ = 0;
    std::uint64_t gen_ = 0;
    bool stop_ = false;
    unsigned n_ = 1;
};

constexpr std::uint64_t kBlock = 1u << 16;  // bits (or frames) per block
constexpr std::uint64_t kChunk = 1u << 12;  // evaluation chunk handed to one thread

void note(ExportReport& r, const Log& log, const std::string& s) {
    r.info.push_back(s);
    if (log) log(s);
}

std::string dsd_name(unsigned mult) { return "DSD" + std::to_string(mult); }

// ---------------------------------------------------------- inter-sample peak (integer PCM) ------
// A converter rebuilds the continuous function from the samples, and between two samples the function can rise above the
// highest sample (inter-sample peak): an integer file whose samples stay under 0 dBFS can still be clipped INSIDE the DAC.
// So the constant gain is chosen from the peak of the function, not of the samples (msg 86).
//
// It is computed ONLY from the certified samples of this export (author's msgs 107-109, docs/25: nothing of the preview path may
// decide a bit of an export; until 2026-12-19 this used the 53-bit Sampler). Between two samples the function is rebuilt with the
// same measured low-pass h that made them: y(c + th) = sum_k s[c + k] h(k - th), k = -N .. N, |th| <= 1/2. The sums run in double
// (a peak needs no 106 bits) with a RIGOROUS bound: the samples' own bounds, the truncation of h's Taylor series, the dropped low
// halves of s and h, and the rounding of a sum of 2N + 1 products (gamma_n of the textbook bound), all bounded through the largest
// |s| and bound of the window times sum_k |h|. About 1e-11 of full scale: far below the 0.01 dB step of the gain.
// Pass 1 marks the frames whose |value| reaches half (-6 dB) of the peak seen so far; around them y is evaluated at kFinePeak points
// per interval. The finest point found can still be below the true crest by at most half a fine step of a sinusoid at fs/2, so the
// result is divided by cos(pi / (2 kFinePeak)) (0.042 dB): the declared peak is never below the crest of a band-limited sinusoid.
// Deterministic: every sum in a fixed order, then a maximum (the same gain with any number of threads, on any computer).
constexpr unsigned kFinePeak = 16;

struct PeakMarks {
    double running = 0.0;
    std::vector<std::pair<std::uint64_t, std::uint64_t>> ranges;   // frames [a, b)
    void add(std::uint64_t n, double a) {
        if (a > running) running = a;
        if (a == 0.0 || a < 0.5 * running) return;
        if (!ranges.empty() && ranges.back().second >= n) ranges.back().second = n + 1;
        else ranges.push_back({n, n + 1});
    }
};

struct IntersamplePeak { double peak = 0.0, finest = 0.0, factor = 1.0, worst_bound = 0.0; std::uint64_t fine_points = 0; unsigned r = kFinePeak; };

// read(first, n, l, r, b): the certified values of one whole chunk (first a multiple of kChunk)
template <class Read>
IntersamplePeak intersample_peak(Pool& pool, const ReferencePcm& ref, std::uint64_t frames, double sample_peak, const PeakMarks& marks, Read&& read) {
    IntersamplePeak out;
    constexpr unsigned R = kFinePeak;
    out.peak = sample_peak;
    out.factor = 1.0 / fm::cos(std::numbers::pi / (2.0 * R));
    if (marks.ranges.empty() || frames == 0) return out;
    constexpr std::int64_t N = ReferencePcm::kHalfWidth;
    constexpr std::size_t W = 2 * static_cast<std::size_t>(N) + 1;
    // the offsets: from center c, th = 1/R .. 1/2 covers (c, c + 1/2], th = -1/R .. -(1/2 - 1/R) covers [c - 1/2 + 1/R, c)
    std::vector<double> ths;
    for (unsigned j = 1; j <= R / 2; ++j) ths.push_back(static_cast<double>(j) / R);
    for (unsigned j = 1; j < R / 2; ++j) ths.push_back(-static_cast<double>(j) / R);
    std::vector<Dd> rows(ths.size() * W);
    std::vector<double> habs(rows.size());
    pool.run(ths.size(), [&](std::size_t q) {
        ref.kernel_row(ths[q], rows.data() + q * W);
        for (std::size_t k = 0; k < W; ++k) habs[q * W + k] = std::fabs(rows[q * W + k].hi) * (1.0 + 1e-15);
    });
    const double tau = ref.kernel_truncation();
    std::vector<double> rh(rows.size()), h1(ths.size(), 0.0);   // h in double, and sum_k |h| per row (bounded up)
    for (std::size_t q = 0; q < ths.size(); ++q)
        for (std::size_t k = 0; k < W; ++k) { rh[q * W + k] = rows[q * W + k].hi; h1[q] += habs[q * W + k]; }
    for (double& v : h1) v *= 1.0 + 1e-10;
    constexpr double u = 0x1p-53;
    const double gamma = (static_cast<double>(W) + 4.0) * u / (1.0 - (static_cast<double>(W) + 4.0) * u);
    // groups of kLane consecutive centers summed side by side (each center's sum keeps its own fixed order in k); a group is
    // evaluated whole when it holds a marked frame or its one-frame margin (more points can only make the declared peak safer)
    constexpr std::uint64_t kLane = 64;
    constexpr std::uint64_t kSpan = 1u << 15;     // centers per loaded window (a multiple of kLane)
    std::vector<std::uint64_t> groups;
    for (auto [a, b] : marks.ranges) {
        const std::uint64_t ca = a > 0 ? a - 1 : 0, cb = std::min(b + 1, frames);
        for (std::uint64_t g = ca / kLane; g * kLane < cb; ++g)
            if (groups.empty() || groups.back() < g) groups.push_back(g);
    }
    std::vector<double> wl, wr;
    std::vector<Dd> L, Rr;
    std::vector<double> B;
    std::size_t gi = 0;
    while (gi < groups.size()) {
        const std::uint64_t span0 = groups[gi] * kLane / kSpan * kSpan;
        std::size_t gj = gi;
        while (gj < groups.size() && groups[gj] * kLane < span0 + kSpan) ++gj;
        const std::int64_t lo = static_cast<std::int64_t>(span0) - N;
        const std::int64_t hi = static_cast<std::int64_t>(span0 + kSpan) - 1 + N;   // inclusive
        const std::size_t wn = static_cast<std::size_t>(hi - lo + 1);
        wl.assign(wn, 0.0); wr.assign(wn, 0.0);   // outside the file the values are exactly 0
        double smax = 0.0, bmax = 0.0;
        const std::uint64_t f0 = static_cast<std::uint64_t>(std::max<std::int64_t>(lo, 0));
        const std::int64_t f1s = std::min<std::int64_t>(hi, static_cast<std::int64_t>(frames) - 1);
        if (f1s >= static_cast<std::int64_t>(f0)) {
            const std::uint64_t f1 = static_cast<std::uint64_t>(f1s);
            for (std::uint64_t ch = f0 / kChunk; ch * kChunk <= f1; ++ch) {
                const std::uint64_t a = ch * kChunk, n = std::min<std::uint64_t>(kChunk, frames - a);
                read(a, n, L, Rr, B);
                for (std::uint64_t j = 0; j < n; ++j) {
                    const std::int64_t f = static_cast<std::int64_t>(a + j);
                    if (f < lo || f > hi) continue;
                    const std::size_t i = static_cast<std::size_t>(f - lo);
                    wl[i] = L[j].hi; wr[i] = Rr[j].hi;
                    smax = std::max({smax, std::fabs(L[j].hi), std::fabs(Rr[j].hi)});
                    bmax = std::max(bmax, B[j]);
                }
            }
        }
        smax *= 1.0 + 1e-15;
        const std::size_t ng = gj - gi;
        std::vector<double> best(ng, 0.0);
        std::vector<std::uint64_t> npts(ng, 0);
        pool.run(ng, [&](std::size_t t) {
            const std::uint64_t cg = groups[gi + t] * kLane;
            const std::size_t nl = static_cast<std::size_t>(std::min<std::uint64_t>(kLane, frames - cg));
            const std::size_t base = static_cast<std::size_t>(static_cast<std::int64_t>(cg) - N - lo);
            double m = 0.0;
            for (std::size_t q = 0; q < ths.size(); ++q) {
                const double* h = rh.data() + q * W;
                double al[kLane] = {}, ar[kLane] = {};
                for (std::size_t k = 0; k < W; ++k) {
                    const double hk = h[k];
                    const double* xl = wl.data() + base + k;
                    const double* xr = wr.data() + base + k;
                    for (std::size_t c = 0; c < kLane; ++c) { al[c] += hk * xl[c]; ar[c] += hk * xr[c]; }
                }
                for (std::size_t c = 0; c < nl; ++c) m = std::max({m, std::fabs(al[c]), std::fabs(ar[c])});
            }
            best[t] = m;
            npts[t] = nl * ths.size();
        });
        double bound = 0.0;   // the same bound for every point of this window (through its largest |s| and bound)
        for (std::size_t q = 0; q < ths.size(); ++q)
            bound = std::max(bound, bmax * (h1[q] + static_cast<double>(W) * tau) + smax * (static_cast<double>(W) * tau + h1[q] * (gamma + 4.0 * u)));
        bound *= 1.0 + 1e-10;
        for (std::size_t t = 0; t < ng; ++t) { out.finest = std::max(out.finest, best[t] + bound); out.fine_points += npts[t]; }
        out.worst_bound = std::max(out.worst_bound, bound);
        gi = gj;
    }
    out.peak = std::max(sample_peak, out.finest * out.factor);
    return out;
}

void note_peak(ExportReport& rep, const Log& log, double sample_peak, const IntersamplePeak& cp) {
    auto db = [](double v) { return v > 0 ? 20 * fm::log10(v) : -999.0; };
    note(rep, log, std::format("pico en las muestras: {:.6f} ({:.2f} dBFS); pico entre muestras, reconstruido SOLO desde las muestras certificadas "
                               "con el mismo pasabajos medido ({} puntos por intervalo cerca de los picos, {} puntos; cota de error hasta {:.1e}; "
                               "mas el margen del metodo {:.3f} dB): {:.6f} ({:.2f} dBFS)",
                               sample_peak, db(sample_peak), cp.r, cp.fine_points, cp.worst_bound, db(cp.factor), cp.peak, db(cp.peak)));
}

// ----------------------------------------------------------------- DSD ------------
template <class T> struct Candidate {
    double gain_db = 0.0, gain = 1.0;
    SigmaDelta<T> ml, mr;
    BitStream bl, br;
    std::atomic<bool> dead{false};
    std::uint64_t fail_bit = 0;
    Candidate(const LoopDesign<T>& d, double s_limit, double gdb)
        : gain_db(gdb), gain(fm::pow(10.0, gdb / 20.0)), ml(d, s_limit), mr(d, s_limit) {}
};

// The reference values of the whole export (DSD: u_n of both channels; PCM: value and bound per frame), computed ONCE and read by
// every later step. With a work file they live in .brava files (docs/24, msgs 101-102): the local one, where this run writes what is
// missing (resumable: an interrupted export continues where it stopped), plus any number of .brava made earlier or on other computers.
// Every finished chunk is checked against its SHA-256 before use, and a chunk present in two files must have identical bytes (equal
// SHA), so a damaged or altered file is refused and named, never mixed in. The values are a pure function of the .nava, the rate and
// the kernel, named by the key. Without a work file, memory.
class Values {
public:
    Values(std::uint64_t total, unsigned per) : total_(total), nchunks_((total + kChunk - 1) / kChunk), per_(per), owner_(nchunks_, -1) {}
    std::uint64_t chunks() const { return nchunks_; }
    void in_memory() { cols_.assign(per_, std::vector<double>(nchunks_ * kChunk, 0.0)); memory_ = true; }
    void open(Pool& pool, BravaId id, const std::string& work, std::uint64_t a, std::uint64_t b, bool keep, const std::string& legacy,
              const std::vector<std::string>& inputs, ExportReport& rep, const Log& log) {
        if (id.key.size() != 64) id.key = sha256_hex(id.key);   // the header keeps 64 characters
        for (const auto& p : inputs) {
            auto f = Brava::open_read(p);
            if (!f->id().same_values(id))
                throw std::runtime_error(std::format("{} no corresponde a esta exportacion: contiene {}, y aqui se pide {}{}; no se mezcla nada", p,
                                                     brava_describe(f->id()), brava_describe(id),
                                                     f->id().rate == id.rate && f->id().kind == id.kind ? " (otra pieza, otra version del .nava u otro nucleo)" : ""));
            src_.push_back(std::move(f));
        }
        std::string what;
        auto local = Brava::create_or_resume(work, id, a, b, keep, what);
        if (what != "nuevo" && what != "se reanuda") note(rep, log, std::format("archivo de trabajo {}: {}", work, what));
        if (what != "se reanuda" && !legacy.empty()) {
            const std::uint64_t n = local->import_trabajo(legacy);
            if (n > 0) {
                note(rep, log, std::format("se importaron {} trozos ya calculados del archivo de trabajo anterior {} (copia bit por bit, cada trozo con su SHA-256); "
                                           "el anterior se borra", n, legacy));
                std::remove(legacy.c_str());
            }
        }
        local_ = static_cast<int>(src_.size());
        src_.push_back(std::move(local));
        struct Item { std::size_t s; std::uint64_t c; };
        std::vector<Item> items;
        for (std::size_t s = 0; s < src_.size(); ++s)
            for (std::uint64_t c = src_[s]->first(); c < src_[s]->end(); ++c)
                if (src_[s]->done(c)) items.push_back({s, c});
        if (!items.empty()) {
            std::vector<char> ok(items.size(), 0);
            pool.run(items.size(), [&](std::size_t i) { ok[i] = src_[items[i].s]->verify(items[i].c) ? 1 : 0; });
            for (std::size_t i = 0; i < items.size(); ++i)
                if (!ok[i]) throw std::runtime_error(std::format("{}: el trozo {} no coincide con su huella SHA-256 (archivo danado o alterado); no se usa. "
                                                                 "Borre ese archivo o vuelva a calcular esa parte", src_[items[i].s]->path(), items[i].c));
        }
        for (const Item& it : items) {
            int& o = owner_[it.c];
            if (o < 0) { o = static_cast<int>(it.s); continue; }
            if (src_[static_cast<std::size_t>(o)]->stored_sha(it.c) != src_[it.s]->stored_sha(it.c))
                throw std::runtime_error(std::format("{} y {} traen valores DISTINTOS para el trozo {}: con la misma pieza y la misma tasa tendrian que ser "
                                                     "identicos bit por bit, asi que uno de los dos esta mal (no se adivina cual); vuelva a calcular esa parte",
                                                     src_[static_cast<std::size_t>(o)]->path(), src_[it.s]->path(), it.c));
        }
        if (!items.empty()) {
            std::uint64_t have = 0;
            std::vector<char> used(src_.size(), 0);
            for (int o : owner_) if (o >= 0) { ++have; used[static_cast<std::size_t>(o)] = 1; }
            note(rep, log, std::format("valores ya calculados: {} de {} trozos ({:.1f} %), de {} archivo(s) .brava, cada trozo verificado con su SHA-256",
                                       have, nchunks_, 100.0 * double(have) / double(nchunks_), std::count(used.begin(), used.end(), 1)));
        }
    }
    // the chunks of [a, b) that no source has yet
    std::vector<std::uint64_t> pending(std::uint64_t a, std::uint64_t b) const {
        std::vector<std::uint64_t> out;
        for (std::uint64_t c = a; c < b; ++c) if (owner_[c] < 0) out.push_back(c);
        return out;
    }
    bool complete() const { return std::all_of(owner_.begin(), owner_.end(), [](int o) { return o >= 0; }); }
    std::uint64_t values_in(std::uint64_t c) const { return std::min(kChunk, total_ - c * kChunk); }
    // chunk c of every column (values_in(c) values each); thread-safe for different chunks
    void put_cols(std::uint64_t c, const double* const* cols, std::uint64_t n) {
        if (n != values_in(c)) throw std::logic_error("Values::put_cols: trozo incompleto");
        if (memory_) {
            for (unsigned k = 0; k < per_; ++k) std::memcpy(cols_[k].data() + c * kChunk, cols[k], n * sizeof(double));
            return;
        }
        src_[static_cast<std::size_t>(local_)]->put_cols(c, cols);
    }
    void get_cols(std::uint64_t first, std::uint64_t n, double* const* cols) const {   // first is a multiple of kChunk, n = its chunk's values
        const std::uint64_t c = first / kChunk;
        if (n != values_in(c) || owner_[c] < 0) throw std::logic_error("Values::get_cols: trozo sin calcular");
        if (memory_) {
            for (unsigned k = 0; k < per_; ++k) std::memcpy(cols[k], cols_[k].data() + first, n * sizeof(double));
            return;
        }
        src_[static_cast<std::size_t>(owner_[c])]->get_cols(c, cols);
    }
    void put(std::uint64_t c, const double* l, const double* r, std::uint64_t n) { const double* cols[2] = {l, r}; put_cols(c, cols, n); }
    void get(std::uint64_t first, std::uint64_t n, double* l, double* r) const { double* cols[2] = {l, r}; get_cols(first, n, cols); }
    // these chunks are finished (called after they are written): on disk first, then recorded
    void mark_done(const std::vector<std::uint64_t>& cs) {
        if (!memory_) src_[static_cast<std::size_t>(local_)]->mark_done(cs);
        for (std::uint64_t c : cs) owner_[c] = memory_ ? 0 : local_;
    }
private:
    std::uint64_t total_, nchunks_;
    unsigned per_;
    bool memory_ = false;
    std::vector<std::vector<double>> cols_;
    std::vector<std::unique_ptr<Brava>> src_;
    int local_ = -1;
    std::vector<int> owner_;   // per chunk: the source that has it (-1: not yet)
};

std::string size_text(double bytes) {
    return bytes >= 1e9 ? std::format("{:.1f} GB", bytes / 1e9) : std::format("{:.1f} MB", bytes / 1e6);
}

std::string part_text(unsigned k, unsigned n, std::uint64_t a, std::uint64_t b) {
    if (a == b) return std::format(", parte {} de {}: VACIA (la pieza tiene menos bloques que partes; no hay nada que calcular en ella)", k, n);
    return std::format(", parte {} de {}: trozos {} a {}", k, n, a, b);
}

std::string hms(double secs) {
    const long s = std::lround(std::max(0.0, secs));
    if (s >= 3600) return std::format("{} h {:02} min", s / 3600, (s % 3600) / 60);
    if (s >= 60) return std::format("{} min {:02} s", s / 60, s % 60);
    return std::format("{} s", s);
}

// Computes the reference values of the chunks `todo` (those of the requested range that no .brava has yet), in batches over all
// threads, saying how far it is and how long is left. Every chunk depends on nothing but the function: any order, any split.
void compute_reference(Pool& pool, const ReferenceDsd& ref, Values& store, std::uint64_t nbits, const std::vector<std::uint64_t>& todo,
                       std::uint64_t range_chunks, ExportReport& rep, const Log& log) {
    if (todo.empty()) { note(rep, log, "referencia: todos los valores ya estaban calculados (se reanuda o vienen de archivos .brava)"); return; }
    if (todo.size() < range_chunks)
        note(rep, log, std::format("referencia: se reanuda desde lo ya calculado: faltan {} de {} trozos ({:.1f} %)", todo.size(), range_chunks,
                                   100.0 * double(todo.size()) / double(range_chunks)));
    std::uint64_t todo_bits = 0;
    for (std::uint64_t c : todo) todo_bits += store.values_in(c);
    {   // ESTIMATE before computing (docs/21 point 7): time a sample of windows spread evenly over what is left, on every thread
        constexpr std::uint64_t kProbe = 256;
        const std::size_t k = pool.size() * 2;
        const auto p0 = std::chrono::steady_clock::now();
        pool.run(k, [&](std::size_t i) {
            const std::uint64_t at = todo[(2 * i + 1) * todo.size() / (2 * k)] * kChunk;
            const std::uint64_t m = std::min<std::uint64_t>(kProbe, nbits - std::min(at, nbits));
            if (m == 0) return;
            std::vector<double> l(m), r(m);
            ref.eval(at, m, l.data(), r.data());
        });
        const double probe = std::chrono::duration<double>(std::chrono::steady_clock::now() - p0).count();
        const double est = probe / static_cast<double>(k * kProbe) * static_cast<double>(todo_bits);
        const double music = static_cast<double>(todo_bits) / ref.rate();
        rep.estimated_seconds = est;
        note(rep, log, std::format("ESTIMADO antes de calcular: ~{} para {:.1f} s de musica ({:.0f} veces la duracion), medido en {} ventanas repartidas "
                                   "por lo que falta con {} hilos (mas las pasadas del lazo, minutos); el avance real se muestra cada 20 s",
                                   hms(est), music, est / music, k, pool.size()));
    }
    const auto t0 = std::chrono::steady_clock::now();
    auto last_note = t0;
    const std::size_t batch = std::max<std::size_t>(pool.size() * 4, 16);
    ReferenceStats all;
    std::mutex mu;
    std::string err;
    std::size_t idx = 0;
    while (idx < todo.size()) {
        const std::size_t n = std::min(batch, todo.size() - idx);
        pool.run(n, [&](std::size_t i) {
            const std::uint64_t c = todo[idx + i], first = c * kChunk, m = store.values_in(c);
            std::vector<double> l(m), r(m);
            ReferenceStats st;
            try {
                ref.eval(first, m, l.data(), r.data(), &st);
                store.put(c, l.data(), r.data(), m);
            } catch (const std::exception& e) {
                std::lock_guard lk(mu);
                if (err.empty()) err = e.what();
                return;
            }
            std::lock_guard lk(mu);
            all.pieces += st.pieces; all.halvings += st.halvings; all.retried += st.retried;
            all.worst_bound = std::max(all.worst_bound, st.worst_bound);
            all.uncertain += st.uncertain; all.uncertain_gap = std::max(all.uncertain_gap, st.uncertain_gap);
        });
        if (!err.empty()) throw std::runtime_error(err);
        store.mark_done(std::vector<std::uint64_t>(todo.begin() + static_cast<std::ptrdiff_t>(idx), todo.begin() + static_cast<std::ptrdiff_t>(idx + n)));
        idx += n;
        const auto now = std::chrono::steady_clock::now();
        if (log && (now - last_note > std::chrono::seconds(20) || idx == todo.size())) {
            last_note = now;
            const double el = std::chrono::duration<double>(now - t0).count();
            const double left = el / static_cast<double>(idx) * static_cast<double>(todo.size() - idx);
            log(std::format("referencia: {:.1f} % ({} de {} trozos que faltaban), {} transcurridos, faltan ~{} (estimado por lo ya hecho)",
                            100.0 * double(idx) / double(todo.size()), idx, todo.size(), hms(el), hms(left)));
        }
    }
    const double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    rep.info.push_back(std::format("referencia fiel: {} calculada en {}; {} tramos suaves, {} divididos en mitades, {} valores recalculados a la tolerancia fina; "
                                   "peor cota de error de un valor {:.1e} (cada valor es el double mas cercano a la integral exacta, certificado)",
                                   todo.size() < range_chunks ? "la parte que faltaba" : "toda", hms(el), all.pieces, all.halvings, all.retried, all.worst_bound));
    if (all.uncertain > 0)
        rep.info.push_back(std::format("referencia: {} valores no se pudieron certificar (la integral exacta queda a menos de su cota, {:.1e}, de un punto medio "
                                       "entre dos doubles, o vale exactamente 0 por simetria); para ellos se usa el resultado de la referencia a la tolerancia "
                                       "mas fina, dentro de esa cota y reproducible", all.uncertain, all.uncertain_gap));
}

std::uint64_t available_memory_bytes() {
    std::ifstream f("/proc/meminfo");
    std::string k, unit; std::uint64_t kb = 0;
    while (f >> k >> kb >> unit) if (k == "MemAvailable:") return kb * 1024;
    return 0;
}

struct Result { double gain_db; bool passed; std::uint64_t fail_bit; double max_s; };

// Modulates the whole piece for every candidate gain at once (one read of the reference values shared by all).
template <class T>
std::vector<Result> run_candidates(Pool& pool, const Values& src, const LoopDesign<T>& design, double s_limit,
                                   const std::vector<double>& gains_db, std::uint64_t nbits, bool store,
                                   std::vector<std::unique_ptr<Candidate<T>>>* keep) {
    std::vector<std::unique_ptr<Candidate<T>>> cands;
    for (double g : gains_db) {
        cands.push_back(std::make_unique<Candidate<T>>(design, s_limit, g));
        if (store) { cands.back()->bl.reserve_bits(nbits); cands.back()->br.reserve_bits(nbits); }
    }
    std::vector<double> buf[2][2];
    for (auto& b : buf) for (auto& c : b) c.assign(kBlock, 0.0);
    const std::uint64_t nblocks = (nbits + kBlock - 1) / kBlock;
    auto range_of = [&](std::uint64_t blk, std::size_t chunk, std::uint64_t& first, std::uint64_t& n) {
        first = blk * kBlock + chunk * kChunk;
        n = std::min<std::uint64_t>(kChunk, std::min(nbits, (blk + 1) * kBlock) - first);
    };
    auto end_block = [&](std::uint64_t blk, int slot, std::size_t chunk) {
        std::uint64_t first, n;
        range_of(blk, chunk, first, n);
        src.get(first, n, buf[slot][0].data() + chunk * kChunk, buf[slot][1].data() + chunk * kChunk);
    };
    auto chunks_of = [&](std::uint64_t blk) {
        const std::uint64_t n = std::min(nbits, (blk + 1) * kBlock) - blk * kBlock;
        return static_cast<std::size_t>((n + kChunk - 1) / kChunk);
    };
    if (nblocks > 0) pool.run(chunks_of(0), [&](std::size_t c) { end_block(0, 0, c); });
    for (std::uint64_t blk = 0; blk < nblocks; ++blk) {
        const int cur = static_cast<int>(blk & 1), nxt = cur ^ 1;
        const std::uint64_t n = std::min(nbits, (blk + 1) * kBlock) - blk * kBlock;
        std::vector<Candidate<T>*> alive;
        for (auto& c : cands) if (!c->dead.load()) alive.push_back(c.get());
        // Candidates are independent chains of dependent additions: running four of them interleaved in one thread lets the CPU
        // overlap their latencies (one chain alone leaves most of the core idle).
        // With few candidates, fewer per thread so that every thread has something to do (group = 1 below 8 tasks per 16 threads).
        constexpr std::size_t kMaxGroup = 4;
        const std::size_t kGroup = std::clamp<std::size_t>((alive.size() * 2 + pool.size() - 1) / std::max(1u, pool.size()), 1, kMaxGroup);
        const std::size_t ngroups = (alive.size() + kGroup - 1) / kGroup;
        const std::size_t nmod = ngroups * 2;
        const std::size_t nev = blk + 1 < nblocks ? chunks_of(blk + 1) : 0;
        // the modulators of block b and the reads of block b+1 run together
        pool.run(nmod + nev, [&](std::size_t i) {
            if (i >= nmod) { end_block(blk + 1, nxt, i - nmod); return; }
            const bool right = (i & 1) != 0;
            const std::size_t g0 = (i / 2) * kGroup;
            const std::size_t gn = std::min(kGroup, alive.size() - g0);
            const double* u = buf[cur][right ? 1 : 0].data();
            struct Lane { Candidate<T>* c; SigmaDelta<T>* m; BitStream* bs; bool live; };
            Lane lanes[kMaxGroup];   // kGroup <= kMaxGroup by the clamp above
            for (std::size_t q = 0; q < gn; ++q) {
                Candidate<T>& c = *alive[g0 + q];
                lanes[q] = {&c, right ? &c.mr : &c.ml, right ? &c.br : &c.bl, true};
            }
            std::size_t live = gn;
            for (std::uint64_t j = 0; j < n && live > 0; ++j) {
                const double uj = u[j];
                for (std::size_t q = 0; q < gn; ++q) {
                    Lane& L = lanes[q];
                    if (!L.live) continue;
                    const bool bit = L.m->step(L.c->gain * uj);
                    if (L.m->unstable()) {
                        if (!L.c->dead.exchange(true)) L.c->fail_bit = blk * kBlock + j;
                        L.live = false; --live;
                        continue;
                    }
                    if (store) L.bs->push(bit);
                }
            }
    });
    }
    std::vector<Result> out;
    for (auto& c : cands) out.push_back({c->gain_db, !c->dead.load(), c->fail_bit, std::max(c->ml.max_s(), c->mr.max_s())});
    if (keep) *keep = std::move(cands);
    return out;
}

// the DSF stores whole blocks of 4096 bytes per channel: the values cover them all (see dsd_impl)
std::uint64_t dsf_bits(std::uint64_t frames) {
    constexpr std::uint64_t kDsfBlockBits = 4096 * 8;
    return (frames + kDsfBlockBits - 1) / kDsfBlockBits * kDsfBlockBits;
}

template <class T> ExportReport dsd_impl(const Document& doc, const DsdTarget& tg, std::ostream& os, const Log& log) {
    ExportReport rep;
    const std::uint32_t fs = 44100u * tg.multiple;
    Pool pool(tg.threads);
    // The input of the loop is the FAITHFUL REFERENCE (docs/21 point 1, msgs 89-90): the complete function, no band, each value the
    // double nearest to its exact integral, certified. Slow on purpose; every faster path must give these same bits.
    ReferenceDsd ref(doc, fs, tg.kernel);
    rep.music_seconds = static_cast<double>(ref.frames()) / fs;
    const double zb = tg.zeros_band_hz < 0 ? (tg.multiple <= 128 ? 20e3 : 100e3) : tg.zeros_band_hz;
    LoopDesign<T> design = design_loop<T>(tg.order, fs, zb, tg.h_inf);
    // The DSF stores whole blocks of 4096 bytes per channel. The bits after the music up to the end of the last block are NOT
    // padding: the same loop keeps modulating the function (silence there), so the file never ends in a run of constant bits
    // (0x00 = -1 held = full-scale negative DC, a thump in any player that plays whole blocks; measured 5.4 ms in v1, msg 86).
    const std::uint64_t nbits = dsf_bits(ref.frames());
    note(rep, log, "entrada del lazo: la funcion COMPLETA (todos los armonicos, sin banda de ningun formato), integral exacta contra el nucleo, "
                   "cada valor certificado como el double mas cercano (referencia fiel, docs/21)");
    note(rep, log, std::format("{}: {} Hz, {} bits por canal ({:.3f} s), lazo de orden {} en cascada, ceros hasta {:.0f} Hz, max|H| = {:.3f}, nucleo B-spline {}, aritmetica {}",
                               dsd_name(tg.multiple), fs, nbits, double(nbits) / fs, tg.order, zb, design.h_inf_real, tg.kernel,
                               std::is_same_v<T, double> ? "double (53 bits)" : "long double (64 bits)"));
    {   // the quality it will reach, said BEFORE computing (docs/21 point 7)
        const char* measured = tg.multiple == 64 ? "medido en la Lacrimosa: relacion senal/ruido de 118 a 123 dB en 0-20 kHz (docs/17, sec. 13)"
                             : tg.multiple == 128 ? "medido en la Lacrimosa: relacion senal/ruido de 160 a 167 dB en 0-20 kHz (docs/17, sec. 13)"
                                                  : "a esta tasa el ruido del lazo no se ha medido en esta pieza (la teoria de docs/16 lo estima)";
        note(rep, log, std::format("CALIDAD que lograra: entrada exacta y certificada; lo unico que agrega el DSD es el ruido del lazo de 1 bit, {}", measured));
    }
    if (tg.multiple < 128)
        rep.warnings.push_back(dsd_name(tg.multiple) + ": su ruido fuera de banda es mayor; el minimo por omision es DSD128");
    if (tg.multiple > 512)
        rep.warnings.push_back(dsd_name(tg.multiple) + ": ningun DAC comun lo reproduce (conocimiento general, no verificado para tu equipo); sirve para archivo y para conversion");

    Values ustore(nbits, 2);
    std::uint64_t ra = 0, rb = ustore.chunks();
    if (tg.parts > 0) brava_part_range(ustore.chunks(), tg.part_unit ? tg.part_unit : 1, tg.part, tg.parts, ra, rb);
    if (!tg.work_path.empty()) {
        ustore.open(pool, BravaId{tg.work_key, BravaKind::Dsd, 2, fs, nbits, tg.nava_sha, static_cast<std::uint32_t>(tg.kernel)}, tg.work_path, ra, rb, tg.keep_brava, tg.legacy_path,
                    tg.inputs, rep, log);
        note(rep, log, std::format("valores de la referencia en {} ({}{}; si se interrumpe, al repetir la misma orden se reanuda)", tg.work_path,
                                   size_text(double(rb - ra) * kChunk * 16.0), tg.parts > 0 ? part_text(tg.part, tg.parts, ra, rb) : std::string()));
    } else {
        if (!tg.inputs.empty() || tg.parts > 0 || tg.values_only) throw std::logic_error("los .brava necesitan un archivo de trabajo");
        ustore.in_memory();
    }
    compute_reference(pool, ref, ustore, nbits, ustore.pending(ra, rb), rb - ra, rep, log);
    if (tg.values_only || tg.parts > 0) {
        note(rep, log, std::format("valores listos en {} ({}); el audio se hace despues con `nava exportar`, uniendo los .brava", tg.work_path,
                                   tg.parts > 0 ? std::format("parte {} de {}", tg.part, tg.parts) : std::string("la pieza entera")));
        rep.ok = true;
        return rep;
    }
    if (!ustore.complete()) throw std::logic_error("faltan valores de la referencia");

    // policy B: constant gain, 0.5 dB steps, the whole piece must pass, then 1 dB of margin; never above 0 dB
    // Gain search (policy B, decided by the author): the highest passing gain at least 1 dB below the highest passing candidate.
    // Staged instead of testing every 0.5 dB at once (a passing candidate costs a whole pass of the loop): coarse 2 dB steps first
    // (failing candidates stop at their failure, so they are cheap), then 0.5 dB steps inside the bracket, then the candidates below.
    // It assumes stability is monotone in the gain at this resolution; the final pass re-checks the chosen gain and the export is
    // refused if it fails (nothing is silently reset).
    double chosen = 1.0;
    bool found = false;
    std::map<int, Result> tested;   // key: gain in half-decibels
    // Bits of the tested candidates are kept when they fit (a DSD64 channel of 40 s is 14 MB): the chosen one then needs no second pass.
    std::map<int, std::unique_ptr<Candidate<T>>> kept;
    const bool keep_bits = (nbits / 8) * 2 * 14 < (available_memory_bytes() / 4);   // up to ~14 candidates
    auto key = [](double g) { return static_cast<int>(std::lround(g * 2.0)); };
    auto test = [&](std::vector<double> gs) {
        std::vector<double> todo;
        for (double g : gs) if (g <= 0.0 && g >= -60.0 && !tested.count(key(g))) todo.push_back(g);
        if (todo.empty()) return;
        note(rep, log, std::format("pasada de prueba de ganancia: {} candidatas de {:.1f} dB a {:.1f} dB", todo.size(), todo.front(), todo.back()));
        std::vector<std::unique_ptr<Candidate<T>>> cs;
        auto res = run_candidates<T>(pool, ustore, design, tg.s_limit, todo, nbits, keep_bits, keep_bits ? &cs : nullptr);
        for (std::size_t i = 0; i < res.size(); ++i) {
            tested[key(res[i].gain_db)] = res[i];
            if (keep_bits) {
                if (res[i].passed) kept[key(res[i].gain_db)] = std::move(cs[i]);   // a fallen candidate's bits are partial: dropped
            }
        }
    };
    auto highest_passing = [&]() -> const Result* {
        const Result* best = nullptr;
        for (auto& [k, r] : tested) if (r.passed && (!best || r.gain_db > best->gain_db)) best = &r;
        return best;
    };
    for (double top = 0.0; top > -60.0 && !highest_passing(); top -= 8.0) {
        std::vector<double> gs;
        for (int i = 0; i < 4; ++i) gs.push_back(top - 2.0 * i);   // each PASSING candidate costs a full pass of the loop: few
        test(gs);
    }
    if (const Result* gc = highest_passing()) {
        if (gc->gain_db >= 0.0) { chosen = 0.0; found = true; }
        else {
            const double c0 = gc->gain_db;
            test({c0 + 1.5, c0 + 1.0, c0 + 0.5});
            const double gp = highest_passing()->gain_db;
            for (double g = gp - 1.0; g >= -60.0 && !found; g -= 0.5) {
                test({g});
                if (tested[key(g)].passed) { chosen = g; found = true; }
            }
        }
    }
    std::vector<Result> all;
    for (auto& [k, r] : tested) all.push_back(r);
    std::sort(all.begin(), all.end(), [](const Result& x, const Result& y) { return x.gain_db > y.gain_db; });
    for (auto& r : all)
        if (!r.passed) rep.info.push_back(std::format("ganancia {:.1f} dB: el lazo cae en el bit {} ({:.3f} s)", r.gain_db, r.fail_bit, double(r.fail_bit) / fs));
    if (!found) {
        rep.error = "ninguna ganancia hasta -60 dB mantiene estable el lazo; no se exporta (nunca se recorta ni se reinicia en silencio)";
        return rep;
    }
    rep.gain_db = chosen;
    if (chosen < 0.0) rep.warnings.push_back(std::format("ganancia constante declarada: {:.1f} dB para TODA la pieza (el lazo de 1 bit solo es estable hasta ~50-55 % de la entrada). Reversible: multiplicar por {:.6f}. No es normalizacion: no hay nivel objetivo y se conservan las proporciones.", chosen, fm::pow(10.0, -chosen / 20.0)));
    else note(rep, log, "ganancia 0 dB: el lazo aguanta la pieza entera sin bajar nada");
    auto kit = kept.find(key(chosen));
    if (kit != kept.end()) {
        note(rep, log, std::format("se usan los bits de la prueba a {:.1f} dB (no hace falta otra pasada)", chosen));
        note(rep, log, std::format("lazo estable: max|s| = {:.2f} (limite {:.0f})", tested[key(chosen)].max_s, tg.s_limit));
        write_dsf(os, kit->second->bl, kit->second->br, fs);
        if (tg.dff) write_dff(*tg.dff, kit->second->bl, kit->second->br, fs);
    } else {
        note(rep, log, std::format("pasada final a {:.1f} dB, guardando los bits", chosen));
        std::vector<std::unique_ptr<Candidate<T>>> keep;
        auto fin = run_candidates<T>(pool, ustore, design, tg.s_limit, {chosen}, nbits, true, &keep);
        if (!fin[0].passed) { rep.error = "la pasada final cayo aunque la de prueba paso (no determinista): no se exporta"; return rep; }
        note(rep, log, std::format("lazo estable: max|s| = {:.2f} (limite {:.0f})", fin[0].max_s, tg.s_limit));
        write_dsf(os, keep[0]->bl, keep[0]->br, fs);
        if (tg.dff) write_dff(*tg.dff, keep[0]->bl, keep[0]->br, fs);
    }
    rep.ok = true;
    return rep;
}

}  // namespace

// docs/11: the program never hides that the hardware limits it. Below 1:1 (compute slower than the music) it says so.
static void speed_notice(ExportReport& r, double secs, bool pcm) {
    r.compute_seconds = secs;
    if (r.ok && r.estimated_seconds > 0.0)
        r.info.push_back(std::format("tiempo: estimado antes de calcular {:.0f} s, real {:.0f} s", r.estimated_seconds, secs));
    // (only when this run computed values: a join of .brava files computes none)
    if (r.ok && r.music_seconds > 0.0 && secs > r.music_seconds && r.estimated_seconds > 0.0)
        r.warnings.push_back(std::format("razon menor que 1:1: el calculo tardo {:.0f} s para {:.1f} s de musica ({:.1f} veces la duracion). Esta maquina no alcanza tiempo real con esta pieza y esta calidad; opciones: {}, o esperar: el tiempo es el unico limite que se acepta (msg 75; docs/18, fase 4).", secs, r.music_seconds, secs / r.music_seconds, pcm ? "una tasa menor (el PCM fiel no tiene atajos: cada muestra es la integral exacta certificada)" : "una tasa DSD menor (el DSD fiel no tiene atajos: cada valor es la integral exacta certificada)"));
}

std::uint64_t dsd_values_total(const Document& doc, unsigned multiple, int kernel) {
    return dsf_bits(ReferenceDsd(doc, 44100u * multiple, kernel).frames());
}
std::uint64_t pcm_values_total(const Document& doc, std::uint32_t rate) { return ReferencePcm(doc, rate).frames(); }

ExportReport export_dsd(const Document& doc, const DsdTarget& t, std::ostream& os, const Log& log) {
    const auto t0 = std::chrono::steady_clock::now();
    ExportReport r;
    try {
        r = t.long_double ? dsd_impl<long double>(doc, t, os, log) : dsd_impl<double>(doc, t, os, log);
    } catch (const std::exception& e) {
        r.error = e.what();
    }
    speed_notice(r, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), false);
    return r;
}

namespace {
// Certified rounding of the faithful PCM (docs/23). v is the exact value within +-bound; `uncertain` is set when the bound does not
// decide between the two nearest grid points (the result is then the nearest to v itself: deterministic, within the bound).
std::int64_t round_int_certified(const Dd& v, double bound, bool& uncertain) {
    const std::int64_t q = dd_round_to_int64(v);
    const Dd frac = v - Dd::from_int(q);
    const double dist = 0.5 - std::fabs(frac.to_double());   // distance to the midpoint between q and its neighbour
    if (!(dist > bound)) uncertain = true;
    return q;
}
template <class F> F nearest_certified(const Dd& v, double bound, bool& uncertain) {
    const F f0 = static_cast<F>(v.hi);
    const F inf = std::numeric_limits<F>::infinity();
    const F c[3] = {std::nextafter(f0, -inf), f0, std::nextafter(f0, inf)};
    double d[3];
    for (int i = 0; i < 3; ++i) d[i] = std::fabs((v - Dd(static_cast<double>(c[i]))).to_double());
    int best = 0;
    for (int i = 1; i < 3; ++i) if (d[i] < d[best]) best = i;
    double second = std::numeric_limits<double>::infinity();
    for (int i = 0; i < 3; ++i) if (i != best) second = std::min(second, d[i]);
    if (!((second - d[best]) * 0.5 > bound)) uncertain = true;
    return c[best];
}
}  // namespace

static ExportReport pcm_impl(const Document& doc, const PcmTarget& tg, std::ostream& os, const Log& log) {
    ExportReport rep;
    try {
        Pool pool(tg.threads);
        const WavFormat f = tg.format;
        constexpr std::int64_t N = ReferencePcm::kHalfWidth;
        ReferencePcm ref(doc, tg.rate);
        const std::uint64_t frames = ref.frames();
        const std::int64_t s0 = ref.first_sample();
        rep.music_seconds = static_cast<double>(frames) / tg.rate;
        note(rep, log, std::format("PCM {} {}, {} Hz, {} cuadros ({:.3f} s)", f.is_float ? "flotante" : "entero", f.bits, tg.rate, frames,
                                   double(frames) / tg.rate));
        note(rep, log, std::format("cada muestra: la funcion COMPLETA (todos los armonicos, sin banda de ningun formato) pasada por el pasabajos "
                                   "elegido MIDIENDO contra fuerza bruta (docs/23): seno cardinal de fs/2 con ventana de Kaiser (beta {:.0f}, +-{} muestras); "
                                   "integral exacta en doble-doble, redondeo certificado a la cuadricula del formato", ReferencePcm::kBeta, N));
        note(rep, log, std::format("el archivo empieza {} muestras ({:.3f} s) antes del tiempo 0 del .nava y sigue {} muestras despues del ultimo sonido: "
                                   "los ecos de antes y de despues del pasabajos perfecto se conservan (nada se pierde)", N, double(N) / tg.rate, N));
        {   // the quality it will reach, said BEFORE computing (docs/21 point 7)
            std::string floor;
            if (f.is_float) floor = std::format("coma flotante de {} bits: error relativo de cada muestra hasta {:.0e} ({:.0f} dB por debajo de su propio valor)",
                                                f.bits, f.bits == 32 ? 0x1p-24 : 0x1p-53, f.bits == 32 ? 144.5 : 319.1);
            else floor = std::format("entero de {} bits: medio paso del ultimo bit = {:.1f} dBFS", f.bits, 20.0 * fm::log10(0.5 / (std::ldexp(1.0, f.bits - 1) - 1.0)));
            note(rep, log, std::format("CALIDAD que lograra: cada muestra es el valor exacto de la curva ideal redondeado con certeza a la cuadricula del formato "
                                       "({}); el borde de banda es el pasabajos medido mas cercano al ideal (-208 dB de la ideal en la v1, docs/23)", floor));
        }
        if (!f.is_float && f.bits > 32) rep.warnings.push_back("ningun conversor conocido pasa de ~32 bits (conocimiento general, no verificado para tu equipo); pocos programas leen WAV entero de mas de 32 bits");
        if (tg.rate > 768000) rep.warnings.push_back("tasa por encima de 768 kHz: ningun conversor comun la reproduce (conocimiento general, no verificado para tu equipo)");

        // ---- the values, with their bounds, into the (resumable) work file
        Values store(frames, 5);
        // frames whose moments are computed together: each group pays the moments of 2N more intervals (the window's margin), so a
        // bigger group pays it less often (64 chunks: 15 % instead of 31 % with 32; ~340 MB of moments). The moments are per interval,
        // so the values do not depend on it (stage O of docs/24). Parts are still cut every 32 chunks (the same K/N as before).
        constexpr std::uint64_t kSuper = 64 * kChunk;
        constexpr std::uint64_t kSuperChunks = kSuper / kChunk;
        constexpr std::uint64_t kPartUnit = kPcmPartUnit;
        std::uint64_t ra = 0, rb = store.chunks();
        if (tg.parts > 0) brava_part_range(store.chunks(), tg.part_unit ? tg.part_unit : kPartUnit, tg.part, tg.parts, ra, rb);
        if (!tg.work_path.empty()) {
            store.open(pool, BravaId{tg.work_key, BravaKind::Pcm, 5, tg.rate, frames, tg.nava_sha}, tg.work_path, ra, rb, tg.keep_brava,
                       tg.legacy_path, tg.inputs, rep, log);
            note(rep, log, std::format("valores en {} ({}{}; si se interrumpe, al repetir la misma orden se reanuda; sirven para todos los formatos a {} Hz)",
                                       tg.work_path, size_text(double(std::min(rb * kChunk, frames) - std::min(ra * kChunk, frames)) * 40.0),
                                       tg.parts > 0 ? part_text(tg.part, tg.parts, ra, rb) : std::string(), tg.rate));
        } else {
            if (!tg.inputs.empty() || tg.parts > 0 || tg.values_only) throw std::logic_error("los .brava necesitan un archivo de trabajo");
            store.in_memory();
        }
        const std::vector<std::uint64_t> todo = store.pending(ra, rb);
        std::uint64_t todo_frames = 0;
        for (std::uint64_t c : todo) todo_frames += store.values_in(c);
        if (todo.empty()) note(rep, log, "los valores ya estaban completos (misma pieza y misma tasa, de este u otros archivos .brava): se usan tal cual");
        else if (todo.size() < rb - ra) note(rep, log, std::format("se reanuda desde lo ya calculado: faltan {} de {} cuadros ({:.1f} %)", todo_frames,
                                                                    std::min(rb * kChunk, frames) - ra * kChunk,
                                                                    100.0 * double(todo.size()) / double(rb - ra)));
        const auto t0 = std::chrono::steady_clock::now();
        auto last_note = t0;
        ReferenceStats all;
        std::mutex mu;
        // frames f0 .. f0 + nf - 1 (whole chunks), with the moments at tolerance tol; `only` (if not empty) limits which chunks are written
        auto compute = [&](std::uint64_t f0, std::uint64_t nf, double tol, const std::vector<char>* only) {
            const std::int64_t n0 = s0 + static_cast<std::int64_t>(f0);
            ReferencePcm::Moments m;
            const std::int64_t lo = n0 - N, hi = n0 + static_cast<std::int64_t>(nf) - 1 + N;
            ref.moments_alloc(lo, hi, m);
            constexpr std::int64_t kPiece = 1024;
            const std::size_t np = static_cast<std::size_t>((hi - lo + kPiece) / kPiece);
            pool.run(np, [&](std::size_t k) {
                const std::int64_t a = lo + static_cast<std::int64_t>(k) * kPiece;
                ReferenceStats st;
                ref.moments_part(a, std::min(hi, a + kPiece - 1), m, &st, tol);
                std::lock_guard lk(mu);
                all.pieces += st.pieces; all.halvings += st.halvings; all.worst_bound = std::max(all.worst_bound, st.worst_bound);
            });
            const std::size_t nck = static_cast<std::size_t>((nf + kChunk - 1) / kChunk);
            pool.run(nck, [&](std::size_t k) {
                const std::uint64_t a = f0 + k * kChunk;
                if (only && !(*only)[a / kChunk]) return;
                const std::uint64_t n = std::min<std::uint64_t>(kChunk, frames - a);
                std::vector<Dd> l(n), r(n);
                std::vector<double> b(n), cl(n), cll(n), cr(n), crl(n);
                ref.combine(m, s0 + static_cast<std::int64_t>(a), n, l.data(), r.data(), b.data());
                for (std::uint64_t j = 0; j < n; ++j) { cl[j] = l[j].hi; cll[j] = l[j].lo; cr[j] = r[j].hi; crl[j] = r[j].lo; }
                const double* cols[5] = {cl.data(), cll.data(), cr.data(), crl.data(), b.data()};
                store.put_cols(a / kChunk, cols, n);
            });
        };
        if (!todo.empty()) {   // ESTIMATE before computing (docs/21 point 7): time both parts of the work on a sample
            const std::size_t k = pool.size() * 2;
            constexpr std::int64_t kIv = 64;   // intervals per moment probe
            const auto p0 = std::chrono::steady_clock::now();
            pool.run(k, [&](std::size_t i) {   // moments: windows spread evenly over the piece
                const std::int64_t at = s0 + static_cast<std::int64_t>(static_cast<double>(frames) * (2.0 * i + 1) / (2.0 * k));
                ReferencePcm::Moments mm;
                ref.moments_alloc(at, at + kIv - 1, mm);
                ref.moments_part(at, at + kIv - 1, mm);
            });
            const double t_mom = std::chrono::duration<double>(std::chrono::steady_clock::now() - p0).count() / static_cast<double>(k * kIv);
            constexpr std::size_t kFr = 8;   // the convolution costs the same for any content: time it on a full window
            ReferencePcm::Moments fake;
            ref.moments_alloc(-N, static_cast<std::int64_t>(kFr) - 1 + N, fake);
            std::fill(fake.mass.begin(), fake.mass.end(), 1.0);
            std::vector<Dd> fl(kFr), fr(kFr);
            std::vector<double> fb(kFr);
            const auto p1 = std::chrono::steady_clock::now();
            ref.combine(fake, 0, kFr, fl.data(), fr.data(), fb.data());
            const double t_comb = std::chrono::duration<double>(std::chrono::steady_clock::now() - p1).count() / kFr / static_cast<double>(pool.size());
            const double left_frames = static_cast<double>(todo_frames);
            double supers = 0.0;   // groups of chunks computed together (each needs the moments of 2N more intervals)
            for (std::size_t q = 0; q < todo.size(); ++q) supers += (q == 0 || todo[q] / kSuperChunks != todo[q - 1] / kSuperChunks) ? 1.0 : 0.0;
            const double est = t_mom * (left_frames + supers * 2.0 * N) + t_comb * left_frames;
            rep.estimated_seconds = est;
            note(rep, log, std::format("ESTIMADO antes de calcular: ~{} para {:.1f} s ({:.0f} veces la duracion de lo que hay que calcular), medido con {} hilos "
                                       "(la integral de la funcion en {} tramos repartidos y la suma de la ventana); el avance real se muestra cada 20 s",
                                       hms(est), double(frames) / tg.rate, est / (left_frames / tg.rate), pool.size(), k));
        }
        {   // the pending chunks, in groups inside one superblock (absolute: a value never depends on where a part starts)
            std::vector<char> only(store.chunks(), 0);
            for (std::uint64_t c : todo) only[c] = 1;
            std::uint64_t done_frames = 0;
            std::size_t i = 0;
            while (i < todo.size()) {
                std::size_t j = i;
                while (j < todo.size() && todo[j] / kSuperChunks == todo[i] / kSuperChunks) ++j;
                const std::uint64_t f0 = todo[i] * kChunk;
                const std::uint64_t nf = std::min((todo[j - 1] + 1) * kChunk, frames) - f0;
                compute(f0, nf, 1e-27, &only);
                const std::vector<std::uint64_t> cs(todo.begin() + static_cast<std::ptrdiff_t>(i), todo.begin() + static_cast<std::ptrdiff_t>(j));
                store.mark_done(cs);
                for (std::uint64_t c : cs) done_frames += store.values_in(c);
                i = j;
                const auto now = std::chrono::steady_clock::now();
                if (log && (now - last_note > std::chrono::seconds(20) || i == todo.size())) {
                    last_note = now;
                    const double el = std::chrono::duration<double>(now - t0).count();
                    const double left = el / static_cast<double>(done_frames) * static_cast<double>(todo_frames - done_frames);
                    log(std::format("PCM fiel: {:.1f} % ({} de {} cuadros que faltaban), {} transcurridos, faltan ~{} (estimado por lo ya hecho)",
                                    100.0 * double(done_frames) / double(todo_frames), done_frames, todo_frames, hms(el), hms(left)));
                }
            }
        }
        rep.info.push_back(std::format("PCM fiel: {} tramos suaves, {} divididos en mitades; peor cota del error de un momento {:.1e}",
                                       all.pieces, all.halvings, all.worst_bound));

        if (tg.values_only || tg.parts > 0) {
            note(rep, log, std::format("valores listos en {} ({}); el audio se hace despues con `nava exportar`, uniendo los .brava", tg.work_path,
                                       tg.parts > 0 ? std::format("parte {} de {}", tg.part, tg.parts) : std::string("la pieza entera")));
            rep.ok = true;
            return rep;
        }
        if (!store.complete()) throw std::logic_error("faltan valores del PCM fiel");

        // ---- the peak (samples with their bound, and the continuous function between samples), and the constant gain
        auto read_chunk = [&](std::uint64_t a, std::uint64_t n, std::vector<Dd>& l, std::vector<Dd>& r, std::vector<double>& b) {
            std::vector<double> cl(n), cll(n), cr(n), crl(n);
            b.resize(n); l.resize(n); r.resize(n);
            double* cols[5] = {cl.data(), cll.data(), cr.data(), crl.data(), b.data()};
            store.get_cols(a, n, cols);
            for (std::uint64_t j = 0; j < n; ++j) { l[j] = Dd(cl[j], cll[j]); r[j] = Dd(cr[j], crl[j]); }
        };
        double peak = 0.0, worst_bound = 0.0;
        PeakMarks marks;
        {
            std::vector<Dd> l, r;
            std::vector<double> b;
            for (std::uint64_t a = 0; a < frames; a += kChunk) {
                const std::uint64_t n = std::min<std::uint64_t>(kChunk, frames - a);
                read_chunk(a, n, l, r, b);
                for (std::uint64_t j = 0; j < n; ++j) {
                    const double v = std::max(std::fabs(l[j].to_double()), std::fabs(r[j].to_double())) + b[j];
                    peak = std::max(peak, v);
                    worst_bound = std::max(worst_bound, b[j]);
                    marks.add(a + j, v);   // file frames (the pre- and post-echoes count too)
                }
            }
        }
        double gain_d = 1.0;
        Dd gain(1.0);
        const bool dither = !f.is_float && f.bits >= 2 && (tg.dither == 1 || (tg.dither < 0 && f.bits <= 20));
        if (!f.is_float) {
            const auto pt0 = std::chrono::steady_clock::now();
            const IntersamplePeak cp = intersample_peak(pool, ref, frames, peak, marks, read_chunk);
            note(rep, log, std::format("pico entre muestras: {:.1f} s", std::chrono::duration<double>(std::chrono::steady_clock::now() - pt0).count()));
            note_peak(rep, log, peak, cp);
            const double room = dither ? WavWriter::dither_room(f.bits) : 1.0;
            if (cp.peak > room) {
                rep.gain_db = -(std::ceil(20.0 * fm::log10(cp.peak / room) * 100.0) + 1.0) / 100.0;
                gain = dd_pow10_over20(rep.gain_db);
                gain_d = gain.to_double();
                rep.warnings.push_back(std::format("el pico de la funcion continua pasa de 0 dBFS: ganancia constante declarada {:.2f} dB para TODA la pieza (el formato entero no admite mas). Reversible: multiplicar por {:.6f}. Nada se recorta ni se comprime.", rep.gain_db, 1.0 / gain_d));
            }
        }
        if (dither) note(rep, log, std::format("dither TPDF de +-1 paso del ultimo bit, solo en este archivo (nunca en el maestro): el error de redondeo pasa a ser ruido parejo de {:.1f} dBFS que no sigue a la musica, y lo que queda por debajo del ultimo bit se conserva bajo ese ruido. Se suma al valor exacto ANTES del redondeo certificado; secuencia fija: el mismo archivo en cada ejecucion. {}",
                                   20 * fm::log10(0.5 / (std::ldexp(1.0, f.bits - 1) - 1.0)), tg.dither < 0 ? "Automatico hasta 20 bits; --dither no lo quita." : "Pedido con --dither si."));
        else if (!f.is_float && tg.dither < 0) note(rep, log, std::format("sin dither: con {} bits el ultimo paso queda por debajo del ruido propio de los mejores conversores; anadirlo solo sumaria ruido (--dither si lo fuerza)", f.bits));

        // ---- certified rounding to the format's grid, and the file
        WavWriter w(os, tg.rate, f, frames);
        std::mt19937_64 rng(0x6E617661u);   // "nava": a fixed seed (the same file every run)
        const Dd scale = f.is_float ? Dd(1.0) : Dd(std::ldexp(1.0, f.bits - 1)) - Dd(1.0);
        const Dd gs = gain * scale;
        const double gsd = gs.to_double() * (1.0 + 1e-15);
        std::uint64_t uncertain = 0;
        double uncertain_bound = 0.0, uncertain_level = 0.0;
        std::vector<Dd> l, r;
        std::vector<double> b;
        std::vector<std::uint64_t> words(2 * kChunk);
        for (std::uint64_t a = 0; a < frames; a += kChunk) {
            const std::uint64_t n = std::min<std::uint64_t>(kChunk, frames - a);
            read_chunk(a, n, l, r, b);
            for (std::uint64_t j = 0; j < n; ++j) {
                for (int ch = 0; ch < 2; ++ch) {
                    const Dd y = ch == 0 ? l[j] : r[j];
                    bool unc = false;
                    std::uint64_t word;
                    if (f.is_float && f.bits == 32) {
                        const float v = nearest_certified<float>(y, b[j], unc);
                        std::uint32_t u; std::memcpy(&u, &v, 4); word = u;
                    } else if (f.is_float) {
                        const double v = nearest_certified<double>(y, b[j], unc);
                        std::memcpy(&word, &v, 8);
                    } else {
                        Dd x = y * gs;
                        if (dither) {
                            const std::uint64_t r1 = rng(), r2 = rng();
                            x = x + Dd::from_int(static_cast<i128_t>(r1) - static_cast<i128_t>(r2)) * Dd(std::ldexp(1.0, -64));
                        }
                        word = static_cast<std::uint64_t>(round_int_certified(x, b[j] * gsd, unc));
                    }
                    if (unc) {
                        ++uncertain;
                        uncertain_bound = std::max(uncertain_bound, b[j]);
                        uncertain_level = std::max(uncertain_level, std::fabs(y.to_double()));
                    }
                    words[2 * j + static_cast<std::uint64_t>(ch)] = word;
                }
            }
            w.write_codes(std::span<const std::uint64_t>(words.data(), 2 * n));
        }
        rep.info.push_back(std::format("redondeo certificado: peor cota de error de una muestra {:.1e} (absoluta, antes de la ganancia); {}", worst_bound,
                                       uncertain == 0 ? std::string("todas las muestras certificadas")
                                                      : std::format("{} de {} valores no se pudieron certificar (el valor exacto queda a menos de su cota, hasta {:.1e}, de un punto medio de la cuadricula; el mas fuerte de ellos mide {:.1f} dBFS: {}); para ellos se usa el punto mas cercano al valor calculado, dentro de esa cota y reproducible",
                                                                    uncertain, 2 * frames, uncertain_bound, uncertain_level > 0 ? 20 * fm::log10(uncertain_level) : -999.0,
                                                                    f.is_float && f.bits == 64 ? "en flotante de 64 bits el paso de la cuadricula baja con el valor, y en las colas del pasabajos queda mas fino que la precision del doble-doble" : "casi un empate exacto")));
        rep.ok = true;
    } catch (const std::exception& e) {
        rep.error = e.what();
    }
    return rep;
}

ExportReport export_pcm(const Document& doc, const PcmTarget& tg, std::ostream& os, const Log& log) {
    const auto t0 = std::chrono::steady_clock::now();
    ExportReport r = pcm_impl(doc, tg, os, log);
    speed_notice(r, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), true);
    return r;
}

}  // namespace nava
