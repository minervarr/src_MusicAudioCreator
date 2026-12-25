#include "instrumentos/organo/organo_formato.hh"

namespace nava::inst {

namespace {
Rational por_unidad(const ClaveValor& kv, Rational r, Rational u) {
    try { return r * u; } catch (...) { falla(kv, "valor demasiado grande"); }
}
}  // namespace

void leer_organo(const std::vector<ClaveValor>& kvs, Rational unidad, const ClaveValor& cabeza, Document& doc) {
    NotaOrgano n;
    bool ini = false, dur = false, fre = false;
    for (const ClaveValor& kv : kvs) {
        if (kv.clave == "inicio") { n.inicio = por_unidad(kv, tiempo_no_negativo(kv), unidad); ini = true; }
        else if (kv.clave == "duracion") {
            const Rational r = racional(kv);
            if (r.num <= 0) falla(kv, "duracion debe ser mayor que 0");
            n.duracion = por_unidad(kv, r, unidad); dur = true;
        } else if (kv.clave == "frecuencia") {
            const Rational r = racional(kv);
            if (r.num <= 0) falla(kv, "frecuencia debe ser mayor que 0 (cualquier altura vale)");
            n.frecuencia = r; fre = true;
        } else if (kv.clave == "volumen") { double db; if (!decibelios(kv, kv.valor, db)) falla(kv, "volumen=-inf no suena"); n.volumen_db = db; }
        else if (kv.clave == "posicion") n.posicion = numero_en(kv, -1.0, 1.0, "posicion");
        else if (kv.clave == "ataque") n.ataque = tiempo_no_negativo(kv);
        else if (kv.clave == "liberacion") n.liberacion = tiempo_no_negativo(kv);
        else if (kv.clave == "registros") {
            for (std::string_view reg : partes(kv.valor, ',')) {
                const auto p = partes(reg, ':');
                if (p.size() < 2 || p.size() > 4) falla(kv, "registro: tipo:pies[:dB[>dB]][:brillo]");
                Registro r;
                if (p[0] == "flauta") r.tipo = RegistroTipo::Flauta;
                else if (p[0] == "tapada") r.tipo = RegistroTipo::Tapada;
                else if (p[0] == "principal") r.tipo = RegistroTipo::Principal;
                else if (p[0] == "lengueta") r.tipo = RegistroTipo::Lengueta;
                else falla(kv, "registro desconocido: '" + std::string(p[0]) + "' (flauta, tapada, principal, lengueta)");
                r.pies = racional(kv, p[1]);
                if (r.pies.num <= 0) falla(kv, "los pies deben ser mayores que 0 (cualquier racional vale)");
                if (p.size() >= 3) {
                    const auto [a, b] = de_a(p[2]);
                    r.sonido0 = decibelios(kv, a, r.db0);
                    r.sonido1 = decibelios(kv, b, r.db1);
                }
                if (p.size() == 4) {
                    r.brillo = numero(kv, p[3]);
                    if (r.brillo < 0.0 || r.brillo > 0.95) falla(kv, "brillo va de 0 a 0.95");
                }
                n.registros.push_back(r);
            }
        } else falla(kv, "clave desconocida para organo: '" + std::string(kv.clave) + "'");
    }
    if (!ini) falla(cabeza, "falta 'inicio'");
    if (!dur) falla(cabeza, "falta 'duracion'");
    if (!fre) falla(cabeza, "falta 'frecuencia'");
    if (n.registros.empty()) n.registros.push_back(Registro{});
    doc.organo.push_back(n);
}

void leer_expresion(const std::vector<ClaveValor>& kvs, Rational unidad, const ClaveValor& cabeza, Document& doc) {
    TramoExpresion t;
    bool ini = false, fin = false;
    for (const ClaveValor& kv : kvs) {
        if (kv.clave == "inicio") { t.inicio = por_unidad(kv, tiempo_no_negativo(kv), unidad); ini = true; }
        else if (kv.clave == "fin") { t.fin = por_unidad(kv, tiempo_no_negativo(kv), unidad); fin = true; }
        else if (kv.clave == "desde") t.sonido0 = decibelios(kv, kv.valor, t.db0);
        else if (kv.clave == "hasta") t.sonido1 = decibelios(kv, kv.valor, t.db1);
        else falla(kv, "clave desconocida para expresion: '" + std::string(kv.clave) + "'");
    }
    if (!ini || !fin) falla(cabeza, "expresion necesita inicio y fin");
    if (!(t.inicio < t.fin)) falla(cabeza, "expresion: fin debe ser mayor que inicio");
    for (const TramoExpresion& o : doc.expresion)
        if (t.inicio < o.fin && o.inicio < t.fin) falla(cabeza, "los tramos de expresion no pueden solaparse");
    // the box is continuous (docs/26): where two stretches touch, they must meet at the same level
    auto igual = [](bool s0, double d0, bool s1, double d1) { return s0 == s1 && (!s0 || d0 == d1); };
    for (const TramoExpresion& o : doc.expresion) {
        if (o.fin == t.inicio && !igual(o.sonido1, o.db1, t.sonido0, t.db0))
            falla(cabeza, "la caja expresiva no puede saltar: este tramo empieza donde otro termina, con otro nivel ('desde' debe ser el 'hasta' del anterior)");
        if (t.fin == o.inicio && !igual(t.sonido1, t.db1, o.sonido0, o.db0))
            falla(cabeza, "la caja expresiva no puede saltar: este tramo termina donde otro empieza, con otro nivel ('hasta' debe ser el 'desde' del siguiente)");
    }
    doc.expresion.push_back(t);
}

}  // namespace nava::inst
