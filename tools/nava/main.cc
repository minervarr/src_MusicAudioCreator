// nava: command line tool.
//   nava info archivo.nava
//   nava renderizar archivo.nava --sin-precision [--tasa HZ] -o salida.wav   (vista previa para escuchar pronto; NO es exportacion)
//   nava renderizar archivo.nava --con-precision -o base ...                 (= nava exportar: la referencia fiel certificada)
//   nava render ...  (nombre viejo de renderizar --sin-precision)
//   nava exportar archivo.nava -o base [--dsd N]... [--pcm BITS@HZ]... [--brava ARCHIVO...] [opciones]
//   nava brava archivo.nava -o base (--dsd N | --pcm BITS@HZ | --dxd)... [--parte K/N]    (solo los valores, docs/24)
//   nava info archivo.brava
//   nava verificar archivo.nava A.brava... [--muestra P]                                  (recalcula trozos al azar, docs/24 etapa C)
//   nava coordinar archivo.nava -o base (--dsd N | --pcm B@HZ | --dxd)... --partes N [--copias C] [--verificar P] [--puerto P]
//   nava ayudar DIRECCION[:PUERTO] [--nombre X] [--hilos N] [--carpeta D]
#include <unistd.h>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <print>
#include <sstream>
#include <string>
#include <vector>

#include "nava/brava.hh"
#include "nava/comunidad.hh"
#include "nava/export.hh"
#include "nava/sha256.hh"
#include "nava/sampler.hh"
#include "nava/parser.hh"
#include "nava/render.hh"
#include "nava/wav.hh"

namespace {
int usage() {
    std::println(stderr,
        "uso:\n"
        "  nava info archivo.nava | archivo.wav | archivo.brava\n"
        "  nava renderizar archivo.nava --sin-precision [--tasa HZ] -o salida.wav\n"
        "    VISTA PREVIA para escuchar pronto (mas o menos lo que dura la musica). NO es una exportacion: la funcion leida en cada\n"
        "    instante de muestra con 53 bits, sin pasabajos medido ni redondeo certificado, WAV de 24 bits (48000 Hz por omision).\n"
        "    El archivo lleva \".sin-precision\" en el nombre y la marca SIN PRECISION dentro (nava info la muestra). Si alguna\n"
        "    muestra pasa de la escala completa, ganancia constante declarada (nunca recorta). Su codigo vive aparte y el camino\n"
        "    preciso no puede usarlo: el programa no se compila si se mezclan (docs/25)\n"
        "  nava renderizar archivo.nava --con-precision -o base [--dsd N]... [--pcm BITS@HZ]... [opciones]\n"
        "  nava exportar archivo.nava -o base [--dsd N]... [--pcm BITS@HZ]... [opciones]\n"
        "    (exportar es la abreviacion de renderizar --con-precision: la referencia fiel, cada valor certificado; LENTO a proposito)\n"
        "    --dsd N          DSD nativo, N x 44100 Hz (64, 128, 256...; por omision 128 si no hay ninguna salida). Se calcula desde la\n"
        "                     referencia fiel (la funcion completa, cada valor certificado): es LENTO a proposito (horas); muestra el\n"
        "                     avance y el tiempo que falta, y si se interrumpe, repetir la misma orden lo reanuda donde quedo\n"
        "    --pcm B@HZ       PCM: B = entero de cualquier ancho (16, 24, 32, 64...) o f32 / f64; HZ = tasa (96000...). Fiel: la funcion\n"
        "                     completa por el pasabajos elegido midiendo (docs/23), cada muestra certificada; LENTO y reanudable como el DSD\n"
        "    --dff            el DSD tambien en DSDIFF (.dff), con los mismos bits que el .dsf (no se recalcula)\n"
        "    --dxd            preajuste DXD: PCM flotante de 32 bits a 352800 Hz (igual que --pcm f32@352800)\n"
        "    --nucleo-dsd K   orden del nucleo B-spline de la integral exacta en DSD (3 por omision)\n"
        "    --orden N        orden del lazo DSD (7)\n"
        "    --hinf X         max|H| del diseno (1.4)\n"
        "    --banda-ceros HZ ceros del ruido hasta esta banda (20k hasta DSD128, 100k mas arriba; 0 = en continua)\n"
        "    --long-double    lazo con long double (64 bits)\n"
        "    --dither si|no   dither TPDF del PCM entero, solo en el archivo (por omision: si hasta 20 bits, no desde 21)\n"
        "    --hilos N        hilos de calculo (todos por omision)\n"
        "    --brava A.brava...  valores ya calculados (en esta u otras computadoras, con `nava brava`): se verifican con su SHA-256,\n"
        "                     se unen y se usan; lo que falte lo calcula esta maquina. Deben ser de la misma pieza y la misma tasa\n"
        "    --guardar-brava  conserva el archivo de valores (base.dsdN.brava / base.pcm-HZ.brava) al terminar, para exportar despues\n"
        "                     otros formatos de la misma tasa en minutos (por omision se borra: ocupa GB)\n"
        "  nava brava archivo.nava -o base (--dsd N | --pcm B@HZ | --dxd)... [--parte K/N] [--nucleo-dsd K] [--hilos N]\n"
        "    calcula SOLO los valores fieles (lo lento) en base.dsdN.brava o base.pcm-HZ.brava, sin audio. Reanudable. Con --parte K/N\n"
        "    calcula la parte K de N (base.dsdN.parte-K-de-N.brava): cada computadora hace una y `nava exportar ... --brava` las une.\n"
        "    Un .brava PCM sirve para todos los formatos de su tasa (los bits de --pcm no importan); nunca para otra tasa ni para DSD\n"
        "  nava info archivo.brava\n"
        "    que contiene un .brava (pieza, tasa, rango, trozos hechos) y verifica cada trozo con su SHA-256\n"
        "  nava verificar archivo.nava A.brava... [--muestra P] [--hilos N]\n"
        "    recalcula AQUI una muestra al azar de los trozos (P %, 2 por omision; 100 = todos) y compara los bytes: descubre una copia\n"
        "    falsa aunque su SHA-256 sea coherente (B2: toda computadora da los mismos bytes)\n"
        "  nava coordinar archivo.nava -o base (--dsd N | --pcm B@HZ | --dxd)... --partes N [--copias C] [--verificar P] [--puerto P]\n"
        "    reparte el calculo entre computadoras (la propia, de la casa o de quien preste la suya): cada una ejecuta `nava ayudar` con\n"
        "    la direccion de esta. Una parte se acepta con C copias identicas de ayudantes distintos (1 por omision; 2 si no se conoce a\n"
        "    todos) y, con --verificar P, recalculando aqui el P % de cada una. Al terminar exporta el audio normalmente. Reanudable:\n"
        "    las partes aceptadas quedan en base.*.parte-K-de-N.brava. Puerto 7737 por omision (abrirlo en el router para ayuda de fuera)\n"
        "  nava ayudar DIRECCION[:PUERTO] [--nombre X] [--hilos N] [--carpeta D]\n"
        "    presta esta computadora a un coordinador: pide una parte, la calcula, la entrega y pide otra hasta que no quede ninguna\n"
        "  nava volcar archivo.nava salida.dsf --desde SEG --bits N --ganancia DB [--nucleo-dsd K] -o ventana.bin\n"
        "    escribe, para medir, N bits del canal izquierdo (+-1) y la entrada ideal u (ganancia aplicada), como doubles");
    return 2;
}

bool parse_pcm(const std::string& s, nava::PcmTarget& t) {
    const auto at = s.find('@');
    if (at == std::string::npos) return false;
    const std::string b = s.substr(0, at);
    const unsigned long rate = std::strtoul(s.c_str() + at + 1, nullptr, 10);
    if (rate == 0) return false;
    t.rate = static_cast<std::uint32_t>(rate);
    if (b == "f32") t.format = {32, true};
    else if (b == "f64") t.format = {64, true};
    else {
        const long bits = std::strtol(b.c_str(), nullptr, 10);
        if (bits < 1 || bits > 64) return false;
        t.format = {static_cast<int>(bits), false};
    }
    return true;
}
}  // namespace

int main(int argc, char** argv) {
    std::string cmd = argc > 1 ? argv[1] : "";
    // renderizar --con-precision = exportar; renderizar --sin-precision = the preview (old name: render). One of the two is REQUIRED:
    // the program never guesses which path the user meant (docs/25).
    std::vector<char*> args(argv, argv + argc);
    if (cmd == "renderizar") {
        int con = 0, sin = 0;
        std::vector<char*> kept;
        for (char* a : args) {
            const std::string x = a;
            if (x == "--con-precision") ++con;
            else if (x == "--sin-precision") ++sin;
            else kept.push_back(a);
        }
        if (con + sin != 1) {
            std::println(stderr, "renderizar necesita UNA de dos: --con-precision (la exportacion fiel, lenta) o --sin-precision (vista previa rapida, no certificada)");
            return 2;
        }
        args = kept;
        cmd = con ? "exportar" : "render";
        static char exportar_name[] = "exportar", render_name[] = "render";
        args[1] = con ? exportar_name : render_name;
        argc = static_cast<int>(args.size());
        argv = args.data();
    }
    if (cmd != "info" && cmd != "render" && cmd != "exportar" && cmd != "volcar" && cmd != "brava" && cmd != "verificar" &&
        cmd != "coordinar" && cmd != "ayudar") return usage();
    if (argc < 3) return usage();
    auto say = [](const std::string& m) { std::println("{}", m); std::fflush(stdout); };
    if (cmd == "ayudar") {
        nava::HelperOptions ho;
        std::string where = argv[2];
        const auto colon = where.rfind(':');
        if (colon != std::string::npos && where.find(':') == colon) {
            ho.port = static_cast<std::uint16_t>(std::strtoul(where.c_str() + colon + 1, nullptr, 10));
            where = where.substr(0, colon);
        }
        ho.host = where;
        ho.workdir = (std::filesystem::path(std::getenv("HOME") ? std::getenv("HOME") : ".") / ".cache" / "nava-ayuda").string();
        for (int i = 3; i < argc; ++i) {
            const std::string a = argv[i];
            auto next = [&]() -> const char* { return i + 1 < argc ? argv[++i] : ""; };
            if (a == "--nombre") ho.name = next();
            else if (a == "--hilos") ho.threads = static_cast<unsigned>(std::strtoul(next(), nullptr, 10));
            else if (a == "--carpeta") ho.workdir = next();
            else { std::println(stderr, "opcion desconocida: {}", a); return usage(); }
        }
        if (ho.port == 0) { std::println(stderr, "puerto invalido"); return 2; }
        say(std::format("ayudando a {}:{} (Ctrl+C para parar; lo calculado se guarda en {} y se reanuda)", ho.host, ho.port, ho.workdir));
        return nava::help_coordinator(ho, say);
    }
    if (cmd == "info" && (std::string(argv[2]).ends_with(".wav") || std::string(argv[2]).ends_with(".WAV"))) {
        // what a WAV is: a preview (marked SIN PRECISION inside, docs/25) or not
        std::ifstream f(argv[2], std::ios::binary);
        std::string head(12, '\0');
        if (!f.read(head.data(), 12) || (head.substr(0, 4) != "RIFF" && head.substr(0, 4) != "RF64") || head.substr(8, 4) != "WAVE") {
            std::println(stderr, "{}: no es un WAV", argv[2]); return 1;
        }
        std::string comment, software;
        for (;;) {
            char h[8];
            if (!f.read(h, 8)) break;
            std::uint64_t n = 0;
            for (int i = 0; i < 4; ++i) n |= std::uint64_t(static_cast<unsigned char>(h[4 + i])) << (8 * i);
            const std::string id(h, 4);
            if (id == "LIST" && n >= 4 && n < (1u << 20)) {
                std::string body(n, '\0');
                if (!f.read(body.data(), static_cast<std::streamsize>(n))) break;
                for (std::size_t p = 4; p + 8 <= body.size();) {
                    std::uint32_t m = 0;
                    for (int i = 0; i < 4; ++i) m |= std::uint32_t(static_cast<unsigned char>(body[p + 4 + i])) << (8 * i);
                    std::string v = body.substr(p + 8, std::min<std::size_t>(m, body.size() - p - 8));
                    v = v.c_str();
                    if (body.compare(p, 4, "ICMT") == 0) comment = v;
                    if (body.compare(p, 4, "ISFT") == 0) software = v;
                    p += 8 + m + (m & 1);
                }
            } else {
                f.seekg(static_cast<std::streamoff>(n + (n & 1)), std::ios::cur);
            }
            if (id == "data") break;
        }
        if (comment.starts_with("SIN PRECISION")) {
            std::println("{}: SIN PRECISION (vista previa de nava para escuchar; NO es una exportacion, ningun valor esta certificado)", argv[2]);
            std::println("  {}", comment);
            if (!software.empty()) std::println("  hecho por {}", software);
        } else {
            std::println("{}: sin la marca SIN PRECISION de nava. Si salio de `nava exportar` (= renderizar --con-precision), su certificado es el", argv[2]);
            std::println("  informe que lo acompana (base.informe.txt, con la huella SHA-256 de cada archivo)");
        }
        return 0;
    }
    if (cmd == "info" && std::string(argv[2]).ends_with(".brava")) {
        try {
            auto b = nava::Brava::open_read(argv[2]);
            const auto& id = b->id();
            std::println("{}: {}", argv[2], nava::brava_describe(id));
            std::println("  pieza (.nava, SHA-256): {}", id.nava_sha.empty() ? "(no anotada)" : id.nava_sha);
            std::println("  clave de los valores:   {}", id.key);
            std::println("  hecho por {} el {}{}", b->program(), b->created(), b->keep() ? " con `nava brava`" : " como archivo de trabajo de `nava exportar`");
            std::println("  matematicas: {}", b->math().empty() ? std::string("las de la libm del sistema (anterior a la etapa B2: puede diferir entre computadoras)")
                                                                : b->math() + " (funciones propias correctamente redondeadas: los mismos bytes en cualquier computadora)");
            std::println("  rango: trozos {} a {} de {} ({}), {} de {} hechos ({:.1f} %), {:.2f} GB completo",
                         b->first(), b->end(), b->chunks(), b->first() == 0 && b->end() == b->chunks() ? "la pieza entera" : "una parte",
                         b->done_count(), b->end() - b->first(), b->end() > b->first() ? 100.0 * double(b->done_count()) / double(b->end() - b->first()) : 100.0,
                         double(b->bytes()) / 1e9);
            std::uint64_t bad = 0;
            for (std::uint64_t c = b->first(); c < b->end(); ++c)
                if (b->done(c) && !b->verify(c)) { if (bad < 10) std::println("  DANADO: el trozo {} no coincide con su SHA-256", c); ++bad; }
            std::println("  verificacion: {}", bad == 0 ? std::string("todos los trozos hechos coinciden con su SHA-256") : std::format("{} trozos danados", bad));
            return bad == 0 ? 0 : 1;
        } catch (const std::exception& e) {
            std::println(stderr, "{}", e.what());
            return 1;
        }
    }
    std::ifstream in(argv[2], std::ios::binary);
    if (!in) { std::println(stderr, "no se puede abrir {}", argv[2]); return 1; }
    std::stringstream buf; buf << in.rdbuf();
    auto doc = nava::parse(buf.str());
    if (!doc) { std::println(stderr, "{}:{}:{}: {}", argv[2], doc.error().line, doc.error().column, doc.error().message); return 1; }

    if (cmd == "verificar") {
        double pct = 2.0;
        unsigned threads = 0;
        std::vector<std::string> files;
        for (int i = 3; i < argc; ++i) {
            const std::string a = argv[i];
            auto next = [&]() -> const char* { return i + 1 < argc ? argv[++i] : ""; };
            if (a == "--muestra") pct = std::atof(next());
            else if (a == "--hilos") threads = static_cast<unsigned>(std::strtoul(next(), nullptr, 10));
            else if (a.starts_with("-")) { std::println(stderr, "opcion desconocida: {}", a); return usage(); }
            else files.push_back(a);
        }
        if (files.empty() || !(pct > 0 && pct <= 100)) return usage();
        int rc = 0;
        for (const auto& f : files) {
            try {
                auto b = nava::Brava::open_read(f);
                const bool dsd = b->id().kind == nava::BravaKind::Dsd;
                const std::string want = dsd ? nava::dsd_values_key(b->id().rate / 44100u, static_cast<int>(b->id().kernel), buf.str())
                                             : nava::pcm_values_key(b->id().rate, buf.str());
                if (b->id().key != want) { std::println("{}: NO es de esta pieza (o de otra tasa o nucleo)", f); rc = 1; continue; }
                std::uint64_t damaged = 0;
                for (std::uint64_t c = b->first(); c < b->end(); ++c) if (b->done(c) && !b->verify(c)) ++damaged;
                if (damaged) { std::println("{}: {} trozos DANADOS (no coinciden con su SHA-256)", f, damaged); rc = 1; continue; }
                const auto t0 = std::chrono::steady_clock::now();
                const nava::SpotCheck sc = nava::brava_spot_check(*doc, *b, pct / 100.0, 1, threads,
                                                                  static_cast<std::uint64_t>(t0.time_since_epoch().count()), say);
                const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (sc.wrong.empty()) std::println("{}: BIEN, {} trozos recalculados aqui dan los mismos bytes ({:.1f} s)", f, sc.checked, secs);
                else {
                    std::println("{}: FALSO, {} de {} trozos recalculados dan otros bytes (el primero: {}); no usarlo", f, sc.wrong.size(), sc.checked, sc.wrong[0]);
                    rc = 1;
                }
            } catch (const std::exception& e) { std::println("{}: {}", f, e.what()); rc = 1; }
        }
        return rc;
    }

    if (cmd == "coordinar") {
        nava::CoordinatorOptions co;
        co.nava_text = buf.str();
        std::vector<std::string> outputs_args;   // repeated to the final export
        for (int i = 3; i < argc; ++i) {
            const std::string a = argv[i];
            auto next = [&]() -> const char* { return i + 1 < argc ? argv[++i] : ""; };
            if (a == "-o") co.base = next();
            else if (a == "--dsd") {
                const std::string v = next();
                co.outputs.push_back({true, static_cast<unsigned>(std::strtoul(v.c_str(), nullptr, 10)), 0});
                outputs_args.insert(outputs_args.end(), {"--dsd", v});
            } else if (a == "--pcm" || a == "--dxd") {
                nava::PcmTarget p;
                std::string v = "f32@352800";
                if (a == "--pcm") v = next();
                if (!parse_pcm(v, p)) { std::println(stderr, "--pcm espera BITS@HZ"); return 2; }
                bool seen = false;
                for (auto& o : co.outputs) seen = seen || (!o.dsd && o.rate == p.rate);
                if (!seen) co.outputs.push_back({false, 0, p.rate});
                outputs_args.insert(outputs_args.end(), {"--pcm", v});
            } else if (a == "--dff") outputs_args.push_back("--dff");
            else if (a == "--dither") outputs_args.insert(outputs_args.end(), {"--dither", next()});
            else if (a == "--nucleo-dsd") { const std::string v = next(); co.kernel = std::atoi(v.c_str()); outputs_args.insert(outputs_args.end(), {"--nucleo-dsd", v}); }
            else if (a == "--partes") co.parts = static_cast<unsigned>(std::strtoul(next(), nullptr, 10));
            else if (a == "--copias") co.copies = static_cast<unsigned>(std::strtoul(next(), nullptr, 10));
            else if (a == "--verificar") co.spot_check = std::atof(next()) / 100.0;
            else if (a == "--puerto") co.port = static_cast<std::uint16_t>(std::strtoul(next(), nullptr, 10));
            else if (a == "--hilos") co.threads = static_cast<unsigned>(std::strtoul(next(), nullptr, 10));
            else { std::println(stderr, "opcion desconocida: {}", a); return usage(); }
        }
        if (co.base.empty() || co.outputs.empty() || co.parts == 0 || co.copies == 0 || co.spot_check < 0 || co.spot_check > 1) {
            std::println(stderr, "nava coordinar necesita -o base, al menos una salida (--dsd N, --pcm B@HZ o --dxd) y --partes N");
            return 2;
        }
        for (auto& o : co.outputs) if (o.dsd && (o.multiple == 0 || o.multiple > 4096)) { std::println(stderr, "--dsd espera N (64, 128...)"); return 2; }
        const nava::CoordinatorResult r = nava::coordinate(co, say);
        if (!r.ok) { std::println(stderr, "{}", r.error); return 1; }
        say("todas las partes estan aceptadas: ahora se exporta el audio en esta computadora (une las partes; solo queda lo rapido)");
        std::vector<std::string> args = {"nava", "exportar", argv[2], "-o", co.base};
        args.insert(args.end(), outputs_args.begin(), outputs_args.end());
        if (co.threads) args.insert(args.end(), {"--hilos", std::to_string(co.threads)});
        args.push_back("--brava");
        args.insert(args.end(), r.files.begin(), r.files.end());
        std::vector<char*> cargs;
        for (auto& x : args) cargs.push_back(x.data());
        cargs.push_back(nullptr);
        ::execv("/proc/self/exe", cargs.data());
        std::println(stderr, "no se pudo iniciar la exportacion; hagala con: nava exportar {} -o {} ... --brava {}.*.parte-*.brava", argv[2], co.base, co.base);
        return 1;
    }

    if (cmd == "volcar") {
        if (argc < 4) return usage();
        double from = 0, gdb = 0; unsigned long nbits = 1u << 20; int k = 3; std::string outp;
        for (int i = 4; i < argc; ++i) {
            const std::string a = argv[i];
            auto next = [&]() -> const char* { return i + 1 < argc ? argv[++i] : ""; };
            if (a == "--desde") from = std::atof(next());
            else if (a == "--bits") nbits = std::strtoul(next(), nullptr, 10);
            else if (a == "--ganancia") gdb = std::atof(next());
            else if (a == "--nucleo-dsd") k = std::atoi(next());
            else if (a == "-o") outp = next();
        }
        std::ifstream f(argv[3], std::ios::binary);
        std::string h(92, '\0');
        if (!f.read(h.data(), 92) || h.substr(0, 4) != "DSD ") { std::println(stderr, "no es un DSF"); return 1; }
        auto rd = [&](size_t at, int n) { std::uint64_t v = 0; for (int i = 0; i < n; ++i) v |= std::uint64_t(static_cast<unsigned char>(h[at + i])) << (8 * i); return v; };
        const std::uint32_t rate = static_cast<std::uint32_t>(rd(56, 4));
        const std::uint64_t total = rd(64, 8);
        const std::uint64_t first = static_cast<std::uint64_t>(from * rate) / 8 * 8;
        if (first + nbits > total) { std::println(stderr, "la ventana se sale del archivo ({} bits)", total); return 1; }
        std::vector<double> bits(nbits), u(nbits), r(nbits);
        for (std::uint64_t n = 0; n < nbits; ++n) {
            const std::uint64_t pos = first + n, by = pos / 8;
            f.seekg(static_cast<std::streamoff>(92 + (by / 4096) * 8192 + by % 4096));
            const int c = f.get();
            bits[n] = ((c >> (pos % 8)) & 1) ? 1.0 : -1.0;
        }
        nava::Sampler s(*doc, rate, nava::SamplerOptions{k, 0.0});
        s.eval(first, nbits, u.data(), r.data());
        const double g = std::pow(10.0, gdb / 20.0);
        for (auto& v : u) v *= g;
        std::ofstream o(outp, std::ios::binary);
        o.write(reinterpret_cast<const char*>(bits.data()), static_cast<std::streamsize>(nbits * 8));
        o.write(reinterpret_cast<const char*>(u.data()), static_cast<std::streamsize>(nbits * 8));
        std::println("{} bits desde {:.3f} s a {} Hz", nbits, double(first) / rate, rate);
        return 0;
    }

    if (cmd == "exportar" || cmd == "brava") {
        const bool values_only = cmd == "brava";
        std::string base;
        std::vector<unsigned> dsds;
        std::vector<nava::PcmTarget> pcms;
        std::vector<std::string> inputs;
        nava::DsdTarget dt;
        unsigned threads = 0, part = 0, parts = 0;
        int dither = -1;
        bool dff = false, keep = false;
        for (int i = 3; i < argc; ++i) {
            const std::string a = argv[i];
            auto next = [&]() -> const char* { return i + 1 < argc ? argv[++i] : ""; };
            if (a == "-o") base = next();
            else if (a == "--dsd") dsds.push_back(static_cast<unsigned>(std::strtoul(next(), nullptr, 10)));
            else if (a == "--pcm") { nava::PcmTarget p; if (!parse_pcm(next(), p)) { std::println(stderr, "--pcm espera BITS@HZ (p. ej. 24@96000, f32@192000)"); return 2; } pcms.push_back(p); }
            else if (a == "--dff") dff = true;
            else if (a == "--dxd") { nava::PcmTarget p; p.format = nava::WavFormat{32, true}; p.rate = 352800; pcms.push_back(p); }
            else if (a == "--nucleo-dsd") dt.kernel = std::atoi(next());
            else if (a == "--orden") dt.order = std::atoi(next());
            else if (a == "--hinf") dt.h_inf = std::atof(next());
            else if (a == "--banda-ceros") dt.zeros_band_hz = std::atof(next());
            else if (a == "--long-double") dt.long_double = true;
            else if (a == "--dither") { const std::string v = next(); if (v == "si") dither = 1; else if (v == "no") dither = 0; else { std::println(stderr, "--dither espera si o no"); return 2; } }
            else if (a == "--hilos") threads = static_cast<unsigned>(std::strtoul(next(), nullptr, 10));
            else if (a == "--guardar-brava" && !values_only) keep = true;
            else if (a == "--brava" && !values_only) {
                while (i + 1 < argc && argv[i + 1][0] != '-') inputs.push_back(argv[++i]);
                if (inputs.empty()) { std::println(stderr, "--brava espera uno o mas archivos .brava"); return 2; }
            }
            else if (a == "--parte" && values_only) {
                const std::string v = next();
                const auto sl = v.find('/');
                part = static_cast<unsigned>(std::strtoul(v.c_str(), nullptr, 10));
                parts = sl == std::string::npos ? 0 : static_cast<unsigned>(std::strtoul(v.c_str() + sl + 1, nullptr, 10));
                if (parts == 0 || part == 0 || part > parts) { std::println(stderr, "--parte espera K/N con 1 <= K <= N (p. ej. 2/4)"); return 2; }
            }
            else { std::println(stderr, "opcion desconocida: {}", a); return usage(); }
        }
        if (base.empty()) { std::println(stderr, "falta -o base"); return 2; }
        if (values_only && dsds.empty() && pcms.empty()) { std::println(stderr, "nava brava: diga que valores calcular (--dsd N, --pcm B@HZ o --dxd)"); return 2; }
        if (dsds.empty() && pcms.empty()) dsds.push_back(128);
        if (values_only) {   // the values of PCM depend only on the rate: one .brava per rate
            std::vector<nava::PcmTarget> uniq;
            for (auto& p : pcms) {
                bool seen = false;
                for (auto& q : uniq) seen = seen || q.rate == p.rate;
                if (!seen) uniq.push_back(p);
            }
            if (!pcms.empty()) std::println("PCM: los valores dependen solo de la tasa; el .brava sirve para todos los formatos a esa tasa (los bits de --pcm no importan)");
            pcms = uniq;
        }
        dt.threads = threads;
        const std::string nava_sha = nava::sha256_hex(buf.str());
        const std::string suffix = parts > 0 ? std::format(".parte-{}-de-{}", part, parts) : std::string();
        // the identity of each output's values (the same keys as the earlier .trabajo: an interrupted export continues)
        auto dsd_key = [&](unsigned m) { return nava::dsd_values_key(m, dt.kernel, buf.str()); };
        auto pcm_key = [&](std::uint32_t rate) { return nava::pcm_values_key(rate, buf.str()); };
        // every --brava file must belong to one of the outputs asked for
        std::vector<std::pair<std::string, std::string>> in_keys;   // (path, key)
        for (auto& f : inputs) {
            try {
                auto b = nava::Brava::open_read(f);
                bool used = false;
                for (unsigned m : dsds) used = used || b->id().key == dsd_key(m);
                for (auto& p : pcms) used = used || b->id().key == pcm_key(p.rate);
                if (!used) {
                    std::println(stderr, "{} contiene {}, que no corresponde a ninguna salida pedida de esta pieza (otra tasa, otro nucleo u otra version del .nava)",
                                 f, nava::brava_describe(b->id()));
                    return 2;
                }
                in_keys.push_back({f, b->id().key});
            } catch (const std::exception& e) { std::println(stderr, "{}", e.what()); return 2; }
        }
        auto inputs_for = [&](const std::string& key, const std::string& work) {
            std::vector<std::string> out;
            std::error_code ec;
            for (auto& [f, k] : in_keys)
                if (k == key && !(std::filesystem::exists(work) && std::filesystem::equivalent(f, work, ec))) out.push_back(f);
            return out;
        };
        // the local .brava is deleted after a finished export, unless it was made by `nava brava` or --guardar-brava is given
        auto keep_file = [&](const std::string& path) {
            if (keep || values_only) return true;
            try { return nava::Brava::open_read(path)->keep(); } catch (...) { return false; }
        };
        auto log = [](const std::string& s) { std::println("  {}", s); std::fflush(stdout); };
        int failures = 0;
        std::vector<std::string> report;
        auto finish = [&](const std::string& path, const nava::ExportReport& r, double secs) {
            report.push_back("== " + path);
            for (auto& s : r.info) report.push_back("   " + s);
            for (auto& w : r.warnings) { std::println(stderr, "aviso: {}", w); report.push_back("   AVISO: " + w); }
            if (!r.ok) { std::println(stderr, "ERROR: {}", r.error); report.push_back("   ERROR: " + r.error); ++failures; }
            else if (values_only) { std::println("{}: listo en {:.1f} s", path, secs); report.push_back(std::format("   tiempo de calculo {:.1f} s", secs)); }
            else {
                std::println("{}: listo en {:.1f} s (ganancia constante declarada: {:.2f} dB)", path, secs, r.gain_db);
                report.push_back(std::format("   ganancia constante declarada: {:.2f} dB; tiempo de calculo {:.1f} s", r.gain_db, secs));
                // the certificate of the file (docs/25): which path made it, from which piece, and its fingerprint
                report.push_back("   CON PRECISION: referencia fiel, cada valor certificado (nada del camino sin precision: el programa no se compila si se mezclan)");
                report.push_back("   pieza (.nava, SHA-256): " + nava_sha);
                for (const std::string& f : {path, path.ends_with(".dsf") ? path.substr(0, path.size() - 4) + ".dff" : std::string()}) {
                    if (f.empty() || !std::filesystem::exists(f)) continue;
                    std::ifstream in(f, std::ios::binary);
                    nava::Sha256 h;
                    std::vector<char> buf(1 << 20);
                    while (in) { in.read(buf.data(), static_cast<std::streamsize>(buf.size())); h.update(buf.data(), static_cast<std::size_t>(in.gcount())); }
                    const std::string hx = h.hex();
                    report.push_back("   huella SHA-256 de " + std::filesystem::path(f).filename().string() + ": " + hx);
                    std::println("  huella SHA-256: {}", hx);
                }
            }
        };
        auto clock = [] { return std::chrono::steady_clock::now(); };
        std::ostream no_audio(nullptr);   // `nava brava` writes no audio
        for (unsigned m : dsds) {
            nava::DsdTarget t = dt; t.multiple = m;
            const std::string stem = base + ".dsd" + std::to_string(m);
            const std::string path = values_only ? stem + suffix + ".brava" : stem + ".dsf";
            t.work_path = stem + suffix + ".brava";
            t.work_key = dsd_key(m);
            t.legacy_path = parts > 0 ? std::string() : stem + ".trabajo";
            t.nava_sha = nava_sha;
            t.inputs = inputs_for(t.work_key, t.work_path);
            t.part = part; t.parts = parts; t.values_only = values_only; t.keep_brava = values_only;
            std::println("{}", path);
            auto t0 = clock();
            nava::ExportReport r;
            if (values_only) {
                r = nava::export_dsd(*doc, t, no_audio, log);
            } else {
                std::ofstream out(path, std::ios::binary);
                const std::string dff_path = stem + ".dff";
                std::ofstream dout;
                if (dff) { dout.open(dff_path, std::ios::binary); t.dff = &dout; std::println("{}", dff_path); }
                r = nava::export_dsd(*doc, t, out, log);
                out.close();
                if (dff) { dout.close(); if (!r.ok) std::remove(dff_path.c_str()); }
                if (r.ok && !keep_file(t.work_path)) std::remove(t.work_path.c_str());   // done: the values (GBs) are not needed any more
                else if (r.ok) std::println("  valores conservados en {} (para otra exportacion de DSD{} sin recalcular)", t.work_path, m);
            }
            finish(path, r, std::chrono::duration<double>(clock() - t0).count());
        }
        for (std::size_t k = 0; k < pcms.size(); ++k) {
            nava::PcmTarget p = pcms[k];
            p.threads = threads; p.dither = dither;
            const std::string stem = base + ".pcm-" + std::to_string(p.rate);
            const std::string path = values_only ? stem + suffix + ".brava"
                                                 : base + (p.format.is_float ? ".f" : ".pcm") + std::to_string(p.format.bits) + "-" + std::to_string(p.rate) + ".wav";
            // the faithful values depend only on the .nava and the rate: one .brava per rate serves every format at that rate
            p.work_path = stem + suffix + ".brava";
            p.work_key = pcm_key(p.rate);
            p.legacy_path = parts > 0 ? std::string() : stem + ".trabajo";
            p.nava_sha = nava_sha;
            p.inputs = inputs_for(p.work_key, p.work_path);
            p.part = part; p.parts = parts; p.values_only = values_only; p.keep_brava = values_only;
            std::println("{}", path);
            auto t0 = clock();
            nava::ExportReport r;
            if (values_only) {
                r = nava::export_pcm(*doc, p, no_audio, log);
            } else {
                std::ofstream out(path, std::ios::binary);
                r = nava::export_pcm(*doc, p, out, log);
                out.close();
                bool later = false;   // another PCM of this run at the same rate still needs the values
                for (std::size_t j = k + 1; j < pcms.size(); ++j) later = later || pcms[j].rate == p.rate;
                if (r.ok && !later && !keep_file(p.work_path)) std::remove(p.work_path.c_str());
                else if (r.ok && !later) std::println("  valores conservados en {} (cualquier otro formato a {} Hz sale en minutos)", p.work_path, p.rate);
            }
            finish(path, r, std::chrono::duration<double>(clock() - t0).count());
        }
        if (values_only && failures == 0 && parts > 0) {
            std::string globs;
            for (unsigned m : dsds) globs += std::format(" {}.dsd{}.parte-*-de-{}.brava", base, m, parts);
            for (auto& p : pcms) globs += std::format(" {}.pcm-{}.parte-*-de-{}.brava", base, p.rate, parts);
            std::println("parte {} de {} lista. Cuando esten todas en esta carpeta:\n  nava exportar {} -o {} <las salidas que quiera> --brava{}",
                         part, parts, argv[2], base, globs);
        }
        std::ofstream rep(base + (values_only ? suffix + ".brava.informe.txt" : ".informe.txt"));
        for (auto& l : report) rep << l << "\n";
        return failures ? 1 : 0;
    }

    unsigned rate = 48000; std::string outp;
    for (int i = 3; i < argc; ++i) {
        std::string a = argv[i];
        if ((a == "--rate" || a == "--tasa") && i + 1 < argc) rate = static_cast<unsigned>(std::strtoul(argv[++i], nullptr, 10));
        else if (a == "-o" && i + 1 < argc) outp = argv[++i];
        else if (cmd == "render") { std::println(stderr, "opcion desconocida para --sin-precision: {}", a); return 2; }
    }
    auto frames = nava::duration_frames(*doc, rate);
    if (cmd == "info") {
        std::println("{} tonos, {} notas de organo, {} de piano ({} tramos de pedal), {} de viola, {} de sinte; {} cuadros a {} Hz = {:.3f} s",
                     doc->tones.size(), doc->organo.size(), doc->piano.size(), doc->pedales.size(), doc->viola.size(), doc->sinte.size(), frames, rate,
                     double(frames) / rate);
        return 0;
    }
    if (outp.empty() || rate == 0) { std::println(stderr, "falta -o salida.wav o --tasa invalida"); return 2; }
    // the name always says what the file is
    if (outp.find(".sin-precision") == std::string::npos) {
        const auto dot = outp.rfind('.');
        const bool ext = dot != std::string::npos && outp.find('/', dot) == std::string::npos;
        outp = ext ? outp.substr(0, dot) + ".sin-precision" + outp.substr(dot) : outp + ".sin-precision.wav";
    }
    std::println("SIN PRECISION: vista previa para escuchar pronto. NO es una exportacion: la funcion se lee en cada instante de muestra con\n"
                 "53 bits, sin el pasabajos medido ni el redondeo certificado. Para un archivo fiel: nava renderizar ... --con-precision (o nava exportar).");
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<double> pcm(2 * frames);
    auto rep = nava::render(*doc, rate, 0, frames, pcm);
    std::size_t band_notes = 0;
    for (auto& w : rep.warnings) {
        if (w.find("series de Fourier infinitas") != std::string::npos || w.find("fuera de la banda") != std::string::npos) { ++band_notes; continue; }
        if (w.find("supera el maximo") != std::string::npos) continue;   // handled below with the declared gain
        std::println(stderr, "aviso: {}", w);
    }
    if (band_notes) std::println("aviso: {} tonos tienen armonicos por encima de {} Hz (la mitad de esta tasa); en esta vista previa se omiten, el maestro los conserva", band_notes, rate / 2);
    const double gdb = nava::preview_gain_db(pcm);
    const double gain = gdb < 0.0 ? std::pow(10.0, gdb / 20.0) : 1.0;
    if (gdb < 0.0) std::println("aviso: alguna muestra pasa de la escala completa: ganancia constante declarada {:.2f} dB para toda la vista previa (nada se recorta)", gdb);
    std::ofstream out(outp, std::ios::binary);
    try { nava::write_preview_wav24(out, pcm, rate, gain, std::format("{} Hz, 24 bits, ganancia {:.2f} dB", rate, gdb)); }
    catch (const std::exception& e) { std::println(stderr, "{}", e.what()); return 1; }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::println("{}: {} cuadros ({:.1f} s de musica), {} Hz, 24 bits, estereo, SIN PRECISION; hecho en {:.1f} s", outp, frames, double(frames) / rate, rate, secs);
    return 0;
}
