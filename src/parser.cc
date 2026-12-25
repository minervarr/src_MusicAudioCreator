#include "nava/parser.hh"
#include "instrumentos/organo/organo_formato.hh"
#include "instrumentos/piano/piano_formato.hh"
#include "instrumentos/viola/viola_formato.hh"
#include "instrumentos/sinte/sinte_formato.hh"

#include <charconv>
#include <cmath>
#include <stdexcept>

namespace nava {
namespace {

struct Token { std::string_view text; int line; int col; };
struct Err { ParseError e; };

[[noreturn]] void fail(int line, int col, std::string msg) { throw Err{{line, col, std::move(msg)}}; }

bool is_space(char c) { return c == ' ' || c == '\t'; }

std::vector<Token> tokenize(std::string_view line, int lineno) {
    std::vector<Token> out;
    size_t i = 0;
    while (i < line.size()) {
        while (i < line.size() && is_space(line[i])) ++i;
        if (i >= line.size()) break;
        size_t j = i;
        while (j < line.size() && !is_space(line[j])) ++j;
        out.push_back({line.substr(i, j - i), lineno, static_cast<int>(i) + 1});
        i = j;
    }
    return out;
}

Rational rat(std::string_view s, int line, int col) {
    auto r = parse_rational(s);
    if (!r) fail(line, col, "fraccion o numero mal escrito: '" + std::string(s) + "'");
    return *r;
}

double dbl(std::string_view s, int line, int col) {
    if (!s.empty() && s[0] == '+') s.remove_prefix(1);
    double v = 0;
    auto [p, ec] = std::from_chars(s.data(), s.data() + s.size(), v);
    if (s.empty() || ec != std::errc{} || p != s.data() + s.size() || !std::isfinite(v))
        fail(line, col, "numero mal escrito: '" + std::string(s) + "'");
    return v;
}

std::vector<std::string_view> split(std::string_view s, char sep) {
    std::vector<std::string_view> out;
    size_t i = 0;
    for (;;) {
        auto k = s.find(sep, i);
        if (k == std::string_view::npos) { out.push_back(s.substr(i)); return out; }
        out.push_back(s.substr(i, k - i));
        i = k + 1;
    }
}

Rational times(Rational a, Rational b, int line, int col) {
    try { return a * b; } catch (const std::exception&) { fail(line, col, "valor demasiado grande"); }
}

double bounded(std::string_view val, int line, int col, double lo, double hi, const char* what) {
    double v = dbl(val, line, col);
    if (v < lo || v > hi) fail(line, col, std::string(what) + " fuera de rango");
    return v;
}

Dest parse_dest(std::string_view v, int line, int col) {
    if (v == "tono") return Dest::Pitch;
    if (v == "volumen") return Dest::Volume;
    if (v == "corte") return Dest::Cutoff;
    if (v == "ancho") return Dest::Width;
    if (v == "posicion") return Dest::Position;
    fail(line, col, "destino desconocido: '" + std::string(v) + "' (tono, volumen, corte, ancho, posicion)");
}

// returns true if the key was one of the synthesis keys (format version 1)
bool parse_synth_key(Tone& t, std::string_view key, std::string_view val, int line, int col) {
    Synth& s = t.synth;
    if (key == "onda") {
        if (val == "senoidal") s.wave = Wave::Sine;
        else if (val == "sierra") s.wave = Wave::Saw;
        else if (val == "cuadrada") s.wave = Wave::Square;
        else if (val == "triangular") s.wave = Wave::Triangle;
        else if (val == "ruido") fail(line, col, "onda=ruido ERRADICADA (mensaje 69): el ruido por muestras es discreto desde su definicion");
        else fail(line, col, "onda desconocida: '" + std::string(val) + "' (senoidal, sierra, cuadrada, triangular)");
        s.active = true;
    } else if (key == "ancho") s.width = bounded(val, line, col, 0.05, 0.95, "ancho");
    else if (key == "unison") s.unison = static_cast<int>(bounded(val, line, col, 1, 16, "unison"));
    else if (key == "desafinacion") s.detune_cents = bounded(val, line, col, 0, 1200, "desafinacion");
    else if (key == "sub") s.sub = bounded(val, line, col, 0, 4, "sub");
    else if (key == "filtro") {
        if (val == "pasabajos") s.filter = FilterKind::LowPass;
        else if (val == "pasaaltos") s.filter = FilterKind::HighPass;
        else if (val == "pasabanda") s.filter = FilterKind::BandPass;
        else fail(line, col, "filtro desconocido: '" + std::string(val) + "' (pasabajos, pasaaltos, pasabanda)");
    } else if (key == "corte") s.cutoff_hz = bounded(val, line, col, 5, 100000, "corte");
    else if (key == "resonancia") s.resonance = bounded(val, line, col, 0.5, 100, "resonancia");
    else if (key == "distorsion") fail(line, col, "distorsion ERRADICADA (mensaje 69): su definicion usa un limite o un paso; no se admite");
    else if (key == "lfo") {
        auto parts = split(val, ':');
        if (parts.size() < 3 || parts.size() > 4) fail(line, col, "lfo: destino:frecuencia:profundidad[:forma]");
        Modulator m; m.is_lfo = true; m.dest = parse_dest(parts[0], line, col);
        m.frequency = bounded(parts[1], line, col, 0.0, 20000, "frecuencia del lfo");
        m.depth = dbl(parts[2], line, col);
        if (parts.size() == 4) {
            if (parts[3] == "senoidal") m.shape = LfoShape::Sine;
            else if (parts[3] == "triangular") m.shape = LfoShape::Triangle;
            else if (parts[3] == "cuadrada") m.shape = LfoShape::Square;
            else if (parts[3] == "sierra") m.shape = LfoShape::Saw;
            else fail(line, col, "forma de lfo desconocida: '" + std::string(parts[3]) + "'");
        }
        s.mods.push_back(m);
    } else if (key == "curva") {
        auto parts = split(val, ':');
        if (parts.size() != 3) fail(line, col, "curva: destino:ataque,decaimiento,sostenido,liberacion:profundidad");
        Modulator m; m.is_lfo = false; m.dest = parse_dest(parts[0], line, col);
        auto e = split(parts[1], ',');
        if (e.size() != 4) fail(line, col, "curva: la envolvente lleva ataque,decaimiento,sostenido,liberacion");
        Rational v[4];
        for (int i = 0; i < 4; ++i) {
            v[i] = rat(e[i], line, col);
            if (v[i].num < 0) fail(line, col, "valor de curva negativo");
        }
        if (v[2] > Rational{1, 1}) fail(line, col, "el nivel de sostenido va de 0 a 1");
        m.env = {v[0], v[1], v[3], to_double(v[2])};
        m.depth = dbl(parts[2], line, col);
        s.mods.push_back(m);
    } else {
        return false;
    }
    return true;
}

Tone parse_tone(const std::vector<Token>& toks, Rational unit, int version) {
    Tone t;
    bool has_start = false, has_dur = false, has_freq = false;
    for (size_t k = 1; k < toks.size(); ++k) {
        const Token& tk = toks[k];
        auto eq = tk.text.find('=');
        if (eq == std::string_view::npos || eq == 0 || eq + 1 == tk.text.size())
            fail(tk.line, tk.col, "se esperaba clave=valor, y llego '" + std::string(tk.text) + "'");
        std::string_view key = tk.text.substr(0, eq), val = tk.text.substr(eq + 1);
        int vcol = tk.col + static_cast<int>(eq) + 1;
        if (key == "inicio") {
            Rational r = rat(val, tk.line, vcol);
            if (r.num < 0) fail(tk.line, vcol, "inicio no puede ser negativo");
            t.start = times(r, unit, tk.line, vcol); has_start = true;
        } else if (key == "duracion") {
            Rational r = rat(val, tk.line, vcol);
            if (r.num <= 0) fail(tk.line, vcol, "duracion debe ser mayor que 0");
            t.duration = times(r, unit, tk.line, vcol); has_dur = true;
        } else if (key == "frecuencia") {
            Rational r = rat(val, tk.line, vcol);
            if (r.num <= 0) fail(tk.line, vcol, "frecuencia debe ser mayor que 0");
            t.frequency = r; has_freq = true;
        } else if (key == "volumen") {
            if (val.size() >= 2 && (val.substr(val.size() - 2) == "dB" || val.substr(val.size() - 2) == "db"))
                val.remove_suffix(2);
            t.volume_db = dbl(val, tk.line, vcol);
        } else if (key == "posicion") {
            t.position = dbl(val, tk.line, vcol);
            if (t.position < -1.0 || t.position > 1.0) fail(tk.line, vcol, "posicion debe estar entre -1 y 1");
        } else if (key == "armonicos") {
            t.harmonics.clear();
            int off = 0;
            for (auto part : split(val, ',')) {
                auto c = part.find(':');
                int pcol = vcol + off;
                if (c == std::string_view::npos) fail(tk.line, pcol, "armonico debe ser n:amplitud");
                auto nstr = part.substr(0, c);
                int n = 0;
                auto [p, ec] = std::from_chars(nstr.data(), nstr.data() + nstr.size(), n);
                if (nstr.empty() || ec != std::errc{} || p != nstr.data() + nstr.size() || n < 1 || n > 1024)
                    fail(tk.line, pcol, "numero de armonico invalido");
                Rational a = rat(part.substr(c + 1), tk.line, pcol + static_cast<int>(c) + 1);
                t.harmonics.push_back({n, to_double(a)});
                off += static_cast<int>(part.size()) + 1;
            }
        } else if (key == "envolvente") {
            auto parts = split(val, ',');
            if (parts.size() != 4) fail(tk.line, vcol, "envolvente: ataque,decaimiento,sostenido,liberacion");
            int off = 0; Rational v[4];
            for (int i = 0; i < 4; ++i) {
                v[i] = rat(parts[i], tk.line, vcol + off);
                if (v[i].num < 0) fail(tk.line, vcol + off, "valor de envolvente negativo");
                off += static_cast<int>(parts[i].size()) + 1;
            }
            if (v[2] > Rational{1, 1}) fail(tk.line, vcol, "el nivel de sostenido va de 0 a 1");
            t.envelope = {v[0], v[1], v[3], to_double(v[2])};
        } else {
            bool synth_key = key == "onda" || key == "ancho" || key == "unison" || key == "desafinacion" ||
                             key == "sub" || key == "filtro" || key == "corte" || key == "resonancia" ||
                             key == "distorsion" || key == "lfo" || key == "curva";
            if (synth_key && version < 1)
                fail(tk.line, tk.col, "la clave '" + std::string(key) + "' pide la cabecera 'NAVA 1'");
            if (!synth_key || !parse_synth_key(t, key, val, tk.line, vcol))
                fail(tk.line, tk.col, "clave desconocida: '" + std::string(key) + "'");
        }
    }
    {
        const Synth& sy = t.synth;
        bool uses = sy.filter != FilterKind::None || !sy.mods.empty() || sy.unison > 1 || sy.sub > 0;
        if (uses && !sy.active) fail(toks[0].line, toks[0].col, "las claves de sintesis piden 'onda='");
    }
    if (!has_start) fail(toks[0].line, toks[0].col, "falta 'inicio'");
    if (!has_dur) fail(toks[0].line, toks[0].col, "falta 'duracion'");
    if (!has_freq) fail(toks[0].line, toks[0].col, "falta 'frecuencia'");
    return t;
}

}  // namespace

std::expected<Document, ParseError> parse(std::string_view text) {
    try {
        if (text.starts_with("\xEF\xBB\xBF")) text.remove_prefix(3);
        Document doc;
        std::vector<Token> stmt;  // statement being accumulated
        bool seen_header = false, seen_tone = false, seen_unit = false;
        auto flush = [&] {
            if (stmt.empty()) return;
            const Token& head = stmt[0];
            if (head.text == "unidad") {
                if (seen_tone) fail(head.line, head.col, "'unidad' debe ir antes del primer tono");
                if (seen_unit) fail(head.line, head.col, "'unidad' solo puede aparecer una vez");
                if (stmt.size() != 2) fail(head.line, head.col, "uso: unidad <fraccion>");
                Rational u = rat(stmt[1].text, stmt[1].line, stmt[1].col);
                if (u.num <= 0) fail(stmt[1].line, stmt[1].col, "la unidad debe ser mayor que 0");
                doc.unit = u; seen_unit = true;
            } else if (head.text == "tono") {
                doc.tones.push_back(parse_tone(stmt, doc.unit, doc.version)); seen_tone = true;
            } else if (head.text == "organo" || head.text == "expresion" || head.text == "piano" || head.text == "pedal" ||
                       head.text == "viola" || head.text == "sinte") {
                // digital instruments (docs/26): each instrument reads its own line
                if (doc.version < 1) fail(head.line, head.col, "'" + std::string(head.text) + "' pide la cabecera 'NAVA 1'");
                std::vector<inst::ClaveValor> kv;
                for (size_t k = 1; k < stmt.size(); ++k) {
                    const Token& tk = stmt[k];
                    auto eq = tk.text.find('=');
                    if (eq == std::string_view::npos || eq == 0 || eq + 1 == tk.text.size())
                        fail(tk.line, tk.col, "se esperaba clave=valor, y llego '" + std::string(tk.text) + "'");
                    kv.push_back({tk.text.substr(0, eq), tk.text.substr(eq + 1), tk.line, tk.col + static_cast<int>(eq) + 1});
                }
                const inst::ClaveValor cabeza{head.text, {}, head.line, head.col};
                try {
                    if (head.text == "organo") inst::leer_organo(kv, doc.unit, cabeza, doc);
                    else if (head.text == "expresion") inst::leer_expresion(kv, doc.unit, cabeza, doc);
                    else if (head.text == "piano") inst::leer_piano(kv, doc.unit, cabeza, doc);
                    else if (head.text == "pedal") inst::leer_pedal(kv, doc.unit, cabeza, doc);
                    else if (head.text == "viola") inst::leer_viola(kv, doc.unit, cabeza, doc);
                    else inst::leer_sinte(kv, doc.unit, cabeza, doc);
                } catch (const inst::ErrorFormato& e) { fail(e.linea, e.col, e.msg); }
                seen_tone = true;
            } else {
                fail(head.line, head.col, "instruccion desconocida: '" + std::string(head.text) + "'");
            }
            stmt.clear();
        };
        int lineno = 0;
        size_t pos = 0;
        while (pos <= text.size()) {
            auto nl = text.find('\n', pos);
            std::string_view line = text.substr(pos, nl == std::string_view::npos ? std::string_view::npos : nl - pos);
            pos = nl == std::string_view::npos ? text.size() + 1 : nl + 1;
            ++lineno;
            if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
            if (auto h = line.find('#'); h != std::string_view::npos) line = line.substr(0, h);
            auto toks = tokenize(line, lineno);
            if (!seen_header) {
                if (toks.empty()) { if (nl == std::string_view::npos) break; continue; }
                if (toks.size() != 2 || toks[0].text != "NAVA" || (toks[1].text != "0" && toks[1].text != "1"))
                    fail(lineno, toks[0].col, "el archivo debe empezar con 'NAVA 0' o 'NAVA 1'");
                doc.version = toks[1].text == "1" ? 1 : 0;
                seen_header = true;
                continue;
            }
            if (toks.empty()) continue;
            bool continuation = is_space(line[0]);
            if (continuation) {
                if (stmt.empty()) fail(lineno, toks[0].col, "linea de continuacion sin instruccion previa");
                stmt.insert(stmt.end(), toks.begin(), toks.end());
            } else {
                flush();
                stmt = std::move(toks);
            }
        }
        if (!seen_header) fail(1, 1, "el archivo debe empezar con 'NAVA 0' o 'NAVA 1'");
        flush();
        return doc;
    } catch (const Err& e) {
        return std::unexpected(e.e);
    }
}

}  // namespace nava
