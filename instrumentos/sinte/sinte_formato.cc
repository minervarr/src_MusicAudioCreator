#include "instrumentos/sinte/sinte_formato.hh"

namespace nava::inst {

void leer_sinte(const std::vector<ClaveValor>& kvs, Rational unidad, const ClaveValor& cabeza, Document& doc) {
    NotaSinte n;
    bool ini = false, dur = false, fre = false;
    auto por_unidad = [](const ClaveValor& kv, Rational r, Rational u) {
        try { return r * u; } catch (...) { falla(kv, "valor demasiado grande"); }
    };
    auto par = [](const ClaveValor& kv, double& a, double& b, double lo, double hi, const char* que) {
        const auto [x, y] = de_a(kv.valor);
        a = numero(kv, x); b = numero(kv, y);
        if (a < lo || a > hi || b < lo || b > hi) falla(kv, std::string(que) + " fuera de rango");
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
        else if (kv.clave == "onda") {
            if (kv.valor == "sierra") n.onda = OndaSinte::Sierra;
            else if (kv.valor == "pulso") n.onda = OndaSinte::Pulso;
            else if (kv.valor == "cuadrada") { n.onda = OndaSinte::Pulso; n.ancho0 = n.ancho1 = 0.5; }
            else if (kv.valor == "seno") n.onda = OndaSinte::Seno;
            else falla(kv, "onda desconocida (sierra, pulso, cuadrada o seno)");
        } else if (kv.clave == "ancho") par(kv, n.ancho0, n.ancho1, 0.01, 0.99, "ancho (de 0.01 a 0.99)");
        else if (kv.clave == "brillo") par(kv, n.brillo0, n.brillo1, 0.0, 0.98, "brillo (de 0 a 0.98)");
        else if (kv.clave == "brillo_tiempo") n.brillo_tiempo = tiempo_no_negativo(kv);
        else if (kv.clave == "voces") {
            const double v = numero_en(kv, 1.0, 16.0, "voces (de 1 a 16)");
            if (v != static_cast<int>(v)) falla(kv, "voces debe ser entero");
            n.voces = static_cast<int>(v);
        } else if (kv.clave == "desafinar") n.desafinar = numero_en(kv, 0.0, 1200.0, "desafinar (centesimas)");
        else if (kv.clave == "abrir") n.abrir = numero_en(kv, 0.0, 1.0, "abrir");
        else if (kv.clave == "sub") n.sub = decibelios(kv, kv.valor, n.sub_db);
        else if (kv.clave == "vibrato") n.vibrato_cents = numero_en(kv, 0.0, 1200.0, "vibrato (centesimas)");
        else if (kv.clave == "vibrato_frecuencia") n.vibrato_hz = numero_en(kv, 0.0, 1e5, "vibrato_frecuencia");
        else if (kv.clave == "vibrato_retraso") n.vibrato_retraso = tiempo_no_negativo(kv);
        else if (kv.clave == "ligado") n.ligado = tiempo_no_negativo(kv);
        else if (kv.clave == "desde") {
            const Rational r = racional(kv);
            if (r.num <= 0) falla(kv, "desde (Hz) debe ser mayor que 0");
            n.desde = r;
        } else if (kv.clave == "ataque") n.ataque = tiempo_no_negativo(kv);
        else if (kv.clave == "caida") n.caida = tiempo_no_negativo(kv);
        else if (kv.clave == "sostenido") n.sostenido = numero_en(kv, 0.0, 1.0, "sostenido");
        else if (kv.clave == "liberacion") n.liberacion = tiempo_no_negativo(kv);
        else falla(kv, "clave desconocida para sinte: '" + std::string(kv.clave) + "'");
    }
    if (!ini) falla(cabeza, "falta 'inicio'");
    if (!dur) falla(cabeza, "falta 'duracion'");
    if (!fre) falla(cabeza, "falta 'frecuencia'");
    if ((n.ligado.num > 0) != (n.desde.num > 0)) falla(cabeza, "ligado y desde van juntos (desde que altura y en cuanto tiempo)");
    if (n.ligado > n.duracion) falla(cabeza, "el ligado no puede durar mas que la nota");
    if (n.voces == 1 && n.desafinar > 0.0) falla(cabeza, "desafinar pide voces de 2 en adelante");
    // continuity (docs/28): the amplitude never jumps
    if (n.ataque.num <= 0) falla(cabeza, "el ataque debe ser mayor que 0 (si no, la nota empezaria con un salto)");
    if (n.liberacion.num <= 0) falla(cabeza, "la liberacion debe ser mayor que 0 (si no, la nota terminaria con un salto)");
    if (n.caida.num <= 0 && n.sostenido < 1.0) falla(cabeza, "un sostenido menor que 1 pide una caida mayor que 0 (si no, saltaria)");
    doc.sinte.push_back(n);
}

}  // namespace nava::inst
