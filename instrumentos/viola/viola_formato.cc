#include "instrumentos/viola/viola_formato.hh"

namespace nava::inst {

void leer_viola(const std::vector<ClaveValor>& kvs, Rational unidad, const ClaveValor& cabeza, Document& doc) {
    NotaViola n;
    bool ini = false, dur = false, fre = false;
    auto por_unidad = [](const ClaveValor& kv, Rational r, Rational u) {
        try { return r * u; } catch (...) { falla(kv, "valor demasiado grande"); }
    };
    auto par01 = [](const ClaveValor& kv, double& a, double& b, const char* que) {
        const auto [x, y] = de_a(kv.valor);
        a = numero(kv, x); b = numero(kv, y);
        if (a < 0.0 || a > 1.0 || b < 0.0 || b > 1.0) falla(kv, std::string(que) + " va de 0 a 1");
    };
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
        else if (kv.clave == "tipo") n.tipo = std::string(kv.valor);
        else if (kv.clave == "presion") par01(kv, n.presion0, n.presion1, "presion");
        else if (kv.clave == "arco") par01(kv, n.arco0, n.arco1, "arco");
        else if (kv.clave == "vibrato") n.vibrato_cents = numero_en(kv, 0.0, 1200.0, "vibrato (centesimas)");
        else if (kv.clave == "vibrato_frecuencia") n.vibrato_hz = numero_en(kv, 0.0, 1e5, "vibrato_frecuencia");
        else if (kv.clave == "vibrato_retraso") n.vibrato_retraso = tiempo_no_negativo(kv);
        else if (kv.clave == "ligado") n.ligado = tiempo_no_negativo(kv);
        else if (kv.clave == "desde") {
            const Rational r = racional(kv);
            if (r.num <= 0) falla(kv, "desde (Hz) debe ser mayor que 0");
            n.desde = r;
        } else if (kv.clave == "ataque") n.ataque = tiempo_no_negativo(kv);
        else if (kv.clave == "liberacion") n.liberacion = tiempo_no_negativo(kv);
        else falla(kv, "clave desconocida para viola: '" + std::string(kv.clave) + "'");
    }
    if (!ini) falla(cabeza, "falta 'inicio'");
    if (!dur) falla(cabeza, "falta 'duracion'");
    if (!fre) falla(cabeza, "falta 'frecuencia'");
    if ((n.ligado.num > 0) != (n.desde.num > 0)) falla(cabeza, "ligado y desde van juntos (desde que altura y en cuanto tiempo)");
    if (n.ligado > n.duracion) falla(cabeza, "el ligado no puede durar mas que la nota");
    doc.viola.push_back(n);
}

}  // namespace nava::inst
