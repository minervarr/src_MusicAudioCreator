#include "nava/comunidad.hh"

#include "nava/parser.hh"
#include "nava/reference.hh"
#include "nava/sha256.hh"

#include <arpa/inet.h>
#include <netdb.h>
#include <netinet/in.h>
#include <poll.h>
#include <sys/socket.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <format>
#include <fstream>
#include <map>
#include <memory>
#include <mutex>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace nava {
namespace {

// ------------------------------------------------------------------------------------------------ sockets
struct Socket {
    int fd = -1;
    Socket() = default;
    explicit Socket(int f) : fd(f) {}
    Socket(const Socket&) = delete;
    Socket& operator=(const Socket&) = delete;
    Socket(Socket&& o) noexcept : fd(o.fd) { o.fd = -1; }
    Socket& operator=(Socket&& o) noexcept {
        if (this != &o) { if (fd >= 0) ::close(fd); fd = o.fd; o.fd = -1; }
        return *this;
    }
    ~Socket() { if (fd >= 0) ::close(fd); }
};
bool send_all(int fd, const void* p, std::size_t n) {
    const char* q = static_cast<const char*>(p);
    while (n > 0) {
        const ssize_t w = ::send(fd, q, n, MSG_NOSIGNAL);
        if (w <= 0) return false;
        q += w; n -= static_cast<std::size_t>(w);
    }
    return true;
}
bool send_str(int fd, const std::string& s) { return send_all(fd, s.data(), s.size()); }
bool recv_all(int fd, void* p, std::size_t n) {
    char* q = static_cast<char*>(p);
    while (n > 0) {
        const ssize_t r = ::recv(fd, q, n, 0);
        if (r <= 0) return false;
        q += r; n -= static_cast<std::size_t>(r);
    }
    return true;
}
bool recv_line(int fd, std::string& line, std::size_t max = 1024) {
    line.clear();
    char c;
    while (line.size() < max) {
        if (::recv(fd, &c, 1, 0) != 1) return false;
        if (c == '\n') return true;
        line += c;
    }
    return false;
}
void set_timeout(int fd, int seconds) {
    timeval tv{seconds, 0};
    ::setsockopt(fd, SOL_SOCKET, SO_RCVTIMEO, &tv, sizeof tv);
    ::setsockopt(fd, SOL_SOCKET, SO_SNDTIMEO, &tv, sizeof tv);
}
Socket connect_to(const std::string& host, std::uint16_t port) {
    addrinfo hints{};
    hints.ai_family = AF_UNSPEC;
    hints.ai_socktype = SOCK_STREAM;
    addrinfo* res = nullptr;
    if (::getaddrinfo(host.c_str(), std::to_string(port).c_str(), &hints, &res) != 0 || !res) return Socket();
    Socket s;
    for (addrinfo* a = res; a; a = a->ai_next) {
        Socket t(::socket(a->ai_family, a->ai_socktype, a->ai_protocol));
        if (t.fd < 0) continue;
        if (::connect(t.fd, a->ai_addr, a->ai_addrlen) == 0) { s = std::move(t); break; }
    }
    ::freeaddrinfo(res);
    if (s.fd >= 0) set_timeout(s.fd, 600);
    return s;
}
std::vector<std::string> words(const std::string& s) {
    std::istringstream is(s);
    std::vector<std::string> w;
    std::string x;
    while (is >> x) w.push_back(x);
    return w;
}
bool to_u64(const std::string& s, std::uint64_t& v) {
    if (s.empty() || s.size() > 19 || !std::all_of(s.begin(), s.end(), [](char c) { return c >= '0' && c <= '9'; })) return false;
    v = std::stoull(s);
    return true;
}
std::string safe_name(const std::string& s) {
    std::string out;
    for (char c : s) if (std::isalnum(static_cast<unsigned char>(c)) || c == '-' || c == '_' || c == '.') out += c;
    if (out.size() > 48) out.resize(48);
    return out.empty() ? std::string("anonimo") : out;
}
std::string stem_of(const CommunityOutput& o) { return o.dsd ? std::format("dsd{}", o.multiple) : std::format("pcm-{}", o.rate); }

// SHA-256 of a .brava's whole table of chunk hashes: two copies with the same table have identical bytes
std::string table_hash(const Brava& b) {
    Sha256 h;
    for (std::uint64_t c = b.first(); c < b.end(); ++c) h.update(b.stored_sha(c).data(), 32);
    return h.hex();
}
}  // namespace

// ------------------------------------------------------------------------------------------------ spot check
SpotCheck brava_spot_check(const Document& doc, const Brava& b, double fraction, std::uint64_t min_chunks, unsigned threads,
                           std::uint64_t seed, const Log& log) {
    SpotCheck out;
    std::vector<std::uint64_t> done;
    for (std::uint64_t c = b.first(); c < b.end(); ++c) if (b.done(c)) done.push_back(c);
    if (done.empty()) return out;
    const std::uint64_t want = std::min<std::uint64_t>(done.size(), std::max<std::uint64_t>(min_chunks,
                                                       static_cast<std::uint64_t>(std::ceil(fraction * static_cast<double>(done.size())))));
    std::mt19937_64 rng(seed);
    std::shuffle(done.begin(), done.end(), rng);
    done.resize(want);
    std::sort(done.begin(), done.end());
    const BravaId& id = b.id();
    std::unique_ptr<ReferenceDsd> rd;
    std::unique_ptr<ReferencePcm> rp;
    if (id.kind == BravaKind::Dsd) {
        if (id.kernel == 0) throw std::runtime_error(b.path() + " no anota su nucleo DSD (archivo anterior a la etapa B2): no se puede recalcular");
        rd = std::make_unique<ReferenceDsd>(doc, id.rate, static_cast<int>(id.kernel));
    } else {
        rp = std::make_unique<ReferencePcm>(doc, id.rate);
    }
    if (log) log(std::format("verificacion: se recalculan aqui {} de {} trozos elegidos al azar de {}", want, b.done_count(), b.path()));
    std::vector<char> bad(done.size(), 0);
    std::atomic<std::size_t> next{0};
    auto work = [&] {
        for (;;) {
            const std::size_t q = next.fetch_add(1);
            if (q >= done.size()) return;
            const std::uint64_t c = done[q], first = c * Brava::kChunk, n = b.chunk_values(c);
            std::vector<std::vector<double>> got(id.per, std::vector<double>(n)), want_cols(id.per, std::vector<double>(n));
            std::vector<double*> gp(id.per);
            for (unsigned k = 0; k < id.per; ++k) gp[k] = got[k].data();
            b.get_cols(c, gp.data());
            if (rd) {
                rd->eval(first, n, want_cols[0].data(), want_cols[1].data());
            } else {
                std::vector<Dd> l(n), r(n);
                rp->eval(rp->first_sample() + static_cast<std::int64_t>(first), n, l.data(), r.data(), want_cols[4].data());
                for (std::uint64_t j = 0; j < n; ++j) {
                    want_cols[0][j] = l[j].hi; want_cols[1][j] = l[j].lo; want_cols[2][j] = r[j].hi; want_cols[3][j] = r[j].lo;
                }
            }
            for (unsigned k = 0; k < id.per; ++k)
                if (std::memcmp(got[k].data(), want_cols[k].data(), n * sizeof(double)) != 0) bad[q] = 1;
        }
    };
    if (threads == 0) threads = std::max(1u, std::thread::hardware_concurrency());
    std::vector<std::thread> ts;
    for (unsigned t = 0; t < threads; ++t) ts.emplace_back(work);
    for (auto& t : ts) t.join();
    out.checked = done.size();
    for (std::size_t q = 0; q < done.size(); ++q) if (bad[q]) out.wrong.push_back(done[q]);
    return out;
}

// ------------------------------------------------------------------------------------------------ coordinator
namespace {
struct Copy { std::string helper, path, table; };
struct Task {
    std::size_t out = 0;
    unsigned part = 0;
    std::uint64_t a = 0, b = 0;
    BravaId id;
    std::string stem, final_path;
    std::vector<Copy> copies;
    std::map<std::string, std::chrono::steady_clock::time_point> active;
    std::set<std::string> rejected_tables;   // tables of copies found false by the spot check
    bool accepted = false;
};
}  // namespace

CoordinatorResult coordinate(const CoordinatorOptions& o, const Log& log) {
    CoordinatorResult res;
    auto say = [&](const std::string& s) { if (log) log(s); };
    try {
        auto parsed = parse(o.nava_text);
        if (!parsed) throw std::runtime_error("el .nava no se puede leer: " + parsed.error().message);
        const Document doc = *parsed;
        if (o.outputs.empty() || o.parts == 0 || o.copies == 0) throw std::invalid_argument("coordinar: faltan salidas, partes o copias");
        const std::string nava_sha = sha256_hex(o.nava_text);
        std::vector<Task> tasks;
        for (std::size_t oi = 0; oi < o.outputs.size(); ++oi) {
            const CommunityOutput& out = o.outputs[oi];
            BravaId id;
            id.nava_sha = nava_sha;
            if (out.dsd) {
                id.kind = BravaKind::Dsd; id.per = 2; id.rate = 44100u * out.multiple; id.kernel = static_cast<std::uint32_t>(o.kernel);
                id.total = dsd_values_total(doc, out.multiple, o.kernel);
                id.key = dsd_values_key(out.multiple, o.kernel, o.nava_text);
            } else {
                id.kind = BravaKind::Pcm; id.per = 5; id.rate = out.rate;
                id.total = pcm_values_total(doc, out.rate);
                id.key = pcm_values_key(out.rate, o.nava_text);
            }
            const std::uint64_t chunks = (id.total + Brava::kChunk - 1) / Brava::kChunk;
            for (unsigned k = 1; k <= o.parts; ++k) {
                Task t;
                t.out = oi; t.part = k; t.id = id; t.stem = stem_of(out);
                brava_part_range(chunks, out.dsd ? 1 : kPcmPartUnit, k, o.parts, t.a, t.b);
                t.final_path = std::format("{}.{}.parte-{}-de-{}.brava", o.base, t.stem, k, o.parts);
                // a part already accepted in an earlier run (same identity and range, complete, intact) is not handed out again
                if (std::filesystem::exists(t.final_path)) {
                    try {
                        auto f = Brava::open_read(t.final_path);
                        bool ok = f->id().same_values(id) && f->first() == t.a && f->end() == t.b && f->done_count() == t.b - t.a;
                        for (std::uint64_t c = t.a; ok && c < t.b; ++c) ok = f->verify(c);
                        if (ok) { t.accepted = true; say(std::format("parte {} de {} ({}): ya estaba aceptada en {}", k, o.parts, t.stem, t.final_path)); }
                    } catch (const std::exception&) {}
                }
                tasks.push_back(std::move(t));
            }
        }
        std::mutex mu;
        auto all_done = [&] { return std::all_of(tasks.begin(), tasks.end(), [](const Task& t) { return t.accepted; }); };
        std::uint64_t counter = 0;
        std::map<std::string, int> out_jobs;   // helper -> jobs handed out and not yet delivered (also spare copies)

        // listening socket
        Socket ls(::socket(AF_INET, SOCK_STREAM, 0));
        if (ls.fd < 0) throw std::runtime_error("no se pudo abrir el puerto");
        const int one = 1;
        ::setsockopt(ls.fd, SOL_SOCKET, SO_REUSEADDR, &one, sizeof one);
        sockaddr_in addr{};
        addr.sin_family = AF_INET;
        addr.sin_port = htons(o.port);
        if (::inet_pton(AF_INET, o.bind.c_str(), &addr.sin_addr) != 1) throw std::runtime_error("direccion invalida: " + o.bind);
        if (::bind(ls.fd, reinterpret_cast<sockaddr*>(&addr), sizeof addr) != 0) throw std::runtime_error(std::format("el puerto {} esta ocupado o no se permite", o.port));
        if (::listen(ls.fd, 64) != 0) throw std::runtime_error("no se pudo escuchar");
        socklen_t al = sizeof addr;
        ::getsockname(ls.fd, reinterpret_cast<sockaddr*>(&addr), &al);
        const std::uint16_t port = ntohs(addr.sin_port);
        say(std::format("coordinador escuchando en el puerto {}: {} partes ({} salida(s) x {}), {} copia(s) identica(s) por parte{}; "
                        "en cada computadora que ayude: nava ayudar ESTA_DIRECCION:{}", port, tasks.size(), o.outputs.size(), o.parts, o.copies,
                        o.spot_check > 0 ? std::format(", y se recalcula aqui el {:.1f} % de cada parte", 100 * o.spot_check) : std::string(), port));
        if (o.on_listen) o.on_listen(port);

        // the decision for one part, after a valid copy arrived (called with mu held; may release it for the spot check)
        auto decide = [&](Task& t, std::unique_lock<std::mutex>& lk) {
            std::map<std::string, std::vector<std::size_t>> groups;
            for (std::size_t i = 0; i < t.copies.size(); ++i) groups[t.copies[i].table].push_back(i);
            if (groups.size() > 1)
                say(std::format("parte {} de {} ({}): hay copias DISTINTAS ({} versiones entre {} copias); se piden mas copias a otros ayudantes",
                                t.part, o.parts, t.stem, groups.size(), t.copies.size()));
            for (auto& [table, idx] : groups) {
                if (idx.size() < o.copies || t.accepted) continue;
                const std::string path = t.copies[idx[0]].path;
                if (o.spot_check > 0) {
                    lk.unlock();
                    SpotCheck sc;
                    std::string err;
                    try {
                        auto f = Brava::open_read(path);
                        sc = brava_spot_check(doc, *f, o.spot_check, 1, o.threads, std::random_device{}(), log);
                    } catch (const std::exception& e) { err = e.what(); }
                    lk.lock();
                    if (t.accepted) return;
                    if (!err.empty() || !sc.wrong.empty()) {
                        std::string who;
                        for (std::size_t i : idx) who += " " + t.copies[i].helper;
                        say(std::format("parte {} de {} ({}): la verificacion aqui NO coincide ({}); las copias de{} se descartan",
                                        t.part, o.parts, t.stem, err.empty() ? std::format("{} trozos distintos", sc.wrong.size()) : err, who));
                        t.rejected_tables.insert(table);
                        std::vector<Copy> keep;
                        for (auto& c : t.copies) { if (c.table == table) std::remove(c.path.c_str()); else keep.push_back(c); }
                        t.copies = std::move(keep);
                        return;
                    }
                }
                std::filesystem::rename(path, t.final_path);
                for (auto& c : t.copies) if (c.path != path) std::remove(c.path.c_str());
                std::string who;
                for (std::size_t i : idx) who += " " + t.copies[i].helper;
                t.copies.clear();
                t.active.clear();
                t.accepted = true;
                const std::size_t left = static_cast<std::size_t>(std::count_if(tasks.begin(), tasks.end(), [](const Task& x) { return !x.accepted; }));
                say(std::format("parte {} de {} ({}) ACEPTADA: {} copia(s) identica(s) de{}; faltan {} parte(s)", t.part, o.parts, t.stem,
                                idx.size(), who, left));
                return;
            }
        };

        auto serve = [&](Socket s) {
            set_timeout(s.fd, 600);
            std::string line;
            if (!recv_line(s.fd, line)) return;
            const auto w = words(line);
            if (w.size() == 2 && w[0] == "PEDIR") {
                const std::string helper = safe_name(w[1]);
                std::unique_lock lk(mu);
                if (all_done()) { send_str(s.fd, "FIN\n"); return; }
                // the part this helper can do that most needs copies (never one it already delivered or is computing)
                Task* best = nullptr;
                long best_need = -1000000;
                for (Task& t : tasks) {
                    if (t.accepted || t.active.count(helper)) continue;
                    if (std::any_of(t.copies.begin(), t.copies.end(), [&](const Copy& c) { return c.helper == helper; })) continue;
                    std::map<std::string, long> g;
                    for (auto& c : t.copies) ++g[c.table];
                    long biggest = 0;
                    for (auto& [k, v] : g) biggest = std::max(biggest, v);
                    const long need = static_cast<long>(o.copies) - biggest - static_cast<long>(t.active.size());
                    if (need > best_need) { best_need = need; best = &t; }
                }
                if (!best) { send_str(s.fd, "ESPERA 10\n"); return; }
                best->active[helper] = std::chrono::steady_clock::now();
                ++out_jobs[helper];
                const std::size_t ti = static_cast<std::size_t>(best - tasks.data());
                const CommunityOutput& out = o.outputs[best->out];
                say(std::format("parte {} de {} ({}) -> {}{}", best->part, o.parts, best->stem, helper, best_need <= 0 ? " (copia de mas: ayuda a terminar antes)" : ""));
                const std::string hdr = std::format("TRABAJO {} {} {} {} {} {} {}\n", ti, out.dsd ? "dsd" : "pcm", out.dsd ? out.multiple : out.rate,
                                                    o.kernel, best->part, o.parts, o.nava_text.size());
                lk.unlock();
                send_str(s.fd, hdr) && send_str(s.fd, o.nava_text);
                return;
            }
            if (w.size() == 4 && w[0] == "ENTREGA") {
                std::uint64_t ti = 0, bytes = 0;
                if (!to_u64(w[1], ti) || !to_u64(w[3], bytes) || ti >= tasks.size()) { send_str(s.fd, "RECHAZADO pedido invalido\n"); return; }
                const std::string helper = safe_name(w[2]);
                std::string tmp, stem;
                std::uint64_t a, b;
                BravaId id;
                {
                    std::lock_guard lk(mu);
                    Task& t = tasks[ti];
                    if (bytes != Brava::file_size(t.id.per, t.a, t.b)) { send_str(s.fd, "RECHAZADO tamano distinto del esperado\n"); return; }
                    tmp = std::format("{}.{}.parte-{}-de-{}.copia-{}-{}.brava", o.base, t.stem, t.part, o.parts, helper, ++counter);
                    a = t.a; b = t.b; id = t.id; stem = t.stem;
                }
                {   // the bytes, to a file of our own name
                    std::ofstream f(tmp, std::ios::binary);
                    std::vector<char> buf(1 << 20);
                    std::uint64_t left = bytes;
                    while (left > 0) {
                        const std::size_t n = static_cast<std::size_t>(std::min<std::uint64_t>(left, buf.size()));
                        if (!recv_all(s.fd, buf.data(), n)) { f.close(); std::remove(tmp.c_str()); return; }
                        f.write(buf.data(), static_cast<std::streamsize>(n));
                        left -= n;
                    }
                    if (!f) { std::remove(tmp.c_str()); send_str(s.fd, "RECHAZADO no se pudo guardar (disco lleno?)\n"); return; }
                }
                std::string why, table;
                try {
                    auto f = Brava::open_read(tmp);
                    if (!f->id().same_values(id)) why = "no es de esta pieza o salida";
                    else if (f->first() != a || f->end() != b) why = "no es el rango de esta parte";
                    else if (f->done_count() != b - a) why = "incompleta";
                    else for (std::uint64_t c = a; c < b && why.empty(); ++c) if (!f->verify(c)) why = std::format("el trozo {} no coincide con su SHA-256", c);
                    if (why.empty()) table = table_hash(*f);
                } catch (const std::exception& e) { why = e.what(); }
                std::unique_lock lk(mu);
                Task& t = tasks[ti];
                t.active.erase(helper);
                if (auto it = out_jobs.find(helper); it != out_jobs.end() && --it->second <= 0) out_jobs.erase(it);
                if (!why.empty() || t.accepted || t.rejected_tables.count(table)) {
                    std::remove(tmp.c_str());
                    if (!why.empty()) {
                        say(std::format("copia de {} para la parte {} de {} ({}) RECHAZADA: {}", helper, t.part, o.parts, stem, why));
                        lk.unlock();
                        send_str(s.fd, "RECHAZADO " + why + "\n");
                    } else {
                        lk.unlock();
                        send_str(s.fd, "ACEPTADO\n");
                    }
                    return;
                }
                if (std::any_of(t.copies.begin(), t.copies.end(), [&](const Copy& c) { return c.helper == helper; })) {
                    std::remove(tmp.c_str());
                    lk.unlock();
                    send_str(s.fd, "ACEPTADO\n");
                    return;
                }
                t.copies.push_back({helper, tmp, table});
                say(std::format("copia de {} para la parte {} de {} ({}) recibida y verificada ({} trozos)", helper, t.part, o.parts, stem, b - a));
                decide(t, lk);
                if (lk.owns_lock()) lk.unlock();
                send_str(s.fd, "ACEPTADO\n");
                return;
            }
            send_str(s.fd, "RECHAZADO pedido desconocido\n");
        };

        // one detached thread per connection (a long session has hundreds of thousands of short ones: keeping them joinable would
        // keep every finished thread's stack); `live` counts them so nothing they reference is destroyed before they end
        std::atomic<int> live{0};
        std::chrono::steady_clock::time_point finished{};
        bool is_finished = false;
        for (;;) {
            {
                std::lock_guard lk(mu);
                if (!is_finished && all_done()) { is_finished = true; finished = std::chrono::steady_clock::now(); say("todas las partes aceptadas"); }
            }
            if (is_finished) {
                const double since = std::chrono::duration<double>(std::chrono::steady_clock::now() - finished).count();
                bool waiting;
                { std::lock_guard lk(mu); waiting = !out_jobs.empty(); }
                if (since >= o.linger_max_seconds || (since >= o.linger_seconds && !waiting)) break;
            }
            if (o.stop && o.stop->load()) break;
            pollfd p{ls.fd, POLLIN, 0};
            if (::poll(&p, 1, 200) > 0 && (p.revents & POLLIN)) {
                const int c = ::accept(ls.fd, nullptr, nullptr);
                if (c >= 0) {
                    ++live;
                    std::thread([&, c] {
                        try { serve(Socket(c)); }
                        catch (const std::exception& e) { say(std::string("error atendiendo una conexion: ") + e.what()); }
                        --live;
                    }).detach();
                }
            }
        }
        while (live.load() > 0) std::this_thread::sleep_for(std::chrono::milliseconds(50));
        std::lock_guard lk(mu);
        for (const Task& t : tasks) {
            for (const Copy& c : t.copies) std::remove(c.path.c_str());
            if (t.accepted) res.files.push_back(t.final_path);
        }
        res.ok = all_done();
        if (!res.ok) res.error = "el coordinador se detuvo antes de aceptar todas las partes (lo aceptado queda guardado: repetir la orden sigue)";
    } catch (const std::exception& e) {
        res.error = e.what();
    }
    return res;
}

// ------------------------------------------------------------------------------------------------ helper
int help_coordinator(const HelperOptions& o, const Log& log) {
    auto say = [&](const std::string& s) { if (log) log(s); };
    std::string name = o.name;
    if (name.empty()) {
        char h[256] = {};
        ::gethostname(h, sizeof h - 1);
        name = h;
    }
    name = safe_name(name);
    int failures = 0, delivered = 0;
    auto pause = [](double s) { std::this_thread::sleep_for(std::chrono::duration<double>(s)); };
    for (;;) {
        Socket s = connect_to(o.host, o.port);
        std::string line;
        if (s.fd < 0 || !send_str(s.fd, "PEDIR " + name + "\n") || !recv_line(s.fd, line)) {
            if (delivered > 0 && failures >= 3) {   // it answered before: it most likely finished and went on to export the audio
                say("el coordinador ya no responde; como antes si respondia, lo mas probable es que haya terminado: gracias");
                return 0;
            }
            if (++failures > o.max_retries) { say("el coordinador no responde: se termina (lo calculado queda guardado y se reanuda)"); return 1; }
            say(std::format("el coordinador {}:{} no responde; se reintenta en {:.0f} s", o.host, o.port, o.retry_seconds));
            pause(o.retry_seconds);
            continue;
        }
        failures = 0;
        const auto w = words(line);
        if (w.size() == 1 && w[0] == "FIN") { say("el coordinador dice que todo esta hecho: gracias"); return 0; }
        if (w.size() == 2 && w[0] == "ESPERA") {
            std::uint64_t sec = 10;
            to_u64(w[1], sec);
            pause(std::min<double>(static_cast<double>(sec), 60.0));
            continue;
        }
        std::uint64_t ti, val, part, parts, size;
        std::uint64_t kernel;
        if (w.size() != 8 || w[0] != "TRABAJO" || !to_u64(w[1], ti) || (w[2] != "dsd" && w[2] != "pcm") || !to_u64(w[3], val) ||
            !to_u64(w[4], kernel) || !to_u64(w[5], part) || !to_u64(w[6], parts) || !to_u64(w[7], size) || size > (64u << 20) ||
            part == 0 || part > parts || val == 0 || val > 0xFFFFFFFFull || kernel == 0 || kernel > 8) {
            say("respuesta del coordinador no valida: " + line.substr(0, 80));
            return 1;
        }
        std::string text(size, '\0');
        if (!recv_all(s.fd, text.data(), size)) { pause(o.retry_seconds); continue; }
        s = Socket();
        auto doc = parse(text);
        if (!doc) { say("el .nava recibido no se puede leer: " + doc.error().message); return 1; }
        const bool dsd = w[2] == "dsd";
        const std::string stem = dsd ? std::format("dsd{}", val) : std::format("pcm-{}", val);
        std::filesystem::create_directories(o.workdir);
        const std::string path = std::format("{}/{}-{}.{}.parte-{}-de-{}.brava", o.workdir, sha256_hex(text).substr(0, 12), stem, stem, part, parts);
        say(std::format("trabajo recibido: {}, parte {} de {} (se guarda en {}; si se corta, al volver se reanuda)", stem, part, parts, path));
        ExportReport r;
        std::ostream no_audio(nullptr);
        if (dsd) {
            DsdTarget t;
            t.multiple = static_cast<unsigned>(val); t.kernel = static_cast<int>(kernel); t.threads = o.threads;
            t.work_path = path; t.work_key = dsd_values_key(t.multiple, t.kernel, text); t.nava_sha = sha256_hex(text);
            t.part = static_cast<unsigned>(part); t.parts = static_cast<unsigned>(parts); t.values_only = true; t.keep_brava = true;
            r = export_dsd(*doc, t, no_audio, log);
        } else {
            PcmTarget t;
            t.rate = static_cast<std::uint32_t>(val); t.threads = o.threads;
            t.work_path = path; t.work_key = pcm_values_key(t.rate, text); t.nava_sha = sha256_hex(text);
            t.part = static_cast<unsigned>(part); t.parts = static_cast<unsigned>(parts); t.values_only = true; t.keep_brava = true;
            r = export_pcm(*doc, t, no_audio, log);
        }
        if (!r.ok) { say("no se pudo calcular la parte: " + r.error); pause(o.retry_seconds); continue; }
        if (o.corrupt_for_test) {   // tests only: a false copy whose own SHA-256 is consistent
            auto b0 = Brava::open_read(path);
            if (b0->end() > b0->first()) {
                std::string what;
                auto b = Brava::create_or_resume(path, b0->id(), b0->first(), b0->end(), true, what);
                const std::uint64_t c = b->first(), n = b->chunk_values(c);
                std::vector<std::vector<double>> cols(b->id().per, std::vector<double>(n));
                std::vector<double*> p(cols.size());
                for (std::size_t k = 0; k < cols.size(); ++k) p[k] = cols[k].data();
                b->get_cols(c, p.data());
                cols[0][n / 2] += 1e-12;
                std::vector<const double*> cp(cols.size());
                for (std::size_t k = 0; k < cols.size(); ++k) cp[k] = cols[k].data();
                b->put_cols(c, cp.data());
                b->mark_done({c});
            }
        }
        const std::uint64_t bytes = std::filesystem::file_size(path);
        for (int attempt = 0;; ++attempt) {
            Socket u = connect_to(o.host, o.port);
            std::string reply;
            bool sent = u.fd >= 0 && send_str(u.fd, std::format("ENTREGA {} {} {}\n", ti, name, bytes));
            if (sent) {
                std::ifstream f(path, std::ios::binary);
                std::vector<char> buf(1 << 20);
                std::uint64_t left = bytes;
                while (sent && left > 0) {
                    const std::size_t n = static_cast<std::size_t>(std::min<std::uint64_t>(left, buf.size()));
                    f.read(buf.data(), static_cast<std::streamsize>(n));
                    sent = static_cast<std::size_t>(f.gcount()) == n && send_all(u.fd, buf.data(), n);
                    left -= n;
                }
            }
            if (sent && recv_line(u.fd, reply)) {
                say(std::format("parte {} de {} entregada: {}", part, parts, reply));
                if (reply == "ACEPTADO") std::remove(path.c_str());
                ++delivered;
                break;
            }
            if (attempt >= o.max_retries) { say("no se pudo entregar la parte; queda en " + path); return 1; }
            pause(o.retry_seconds);
        }
    }
}

}  // namespace nava
