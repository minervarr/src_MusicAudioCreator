#include "instrumentos/piano/piano_formato.hh"

namespace nava::inst {

namespace {
Rational por_unidad_p(const ClaveValor& kv, Rational r, Rational u) {
    try { return r * u; } catch (...) { falla(kv, "valor demasiado grande"); }
}
}  // namespace

void leer_piano(const std::vector<ClaveValor>& kvs, Rational unidad, const ClaveValor& cabeza, Document& doc) {
    NotaPiano n;
    bool ini = false, dur = false, fre = false;
    for (const ClaveValor& kv : kvs) {
        if (kv.clave == "inicio") { n.inicio = por_unidad_p(kv, tiempo_no_negativo(kv), unidad); ini = true; }
        else if (kv.clave == "duracion") {
            const Rational r = racional(kv);
            if (r.num <= 0) falla(kv, "duracion (tecla pulsada) debe ser mayor que 0");
            n.duracion = por_unidad_p(kv, r, unidad); dur = true;
        } else if (kv.clave == "frecuencia") {
            const Rational r = racional(kv);
            if (r.num <= 0) falla(kv, "frecuencia debe ser mayor que 0 (cualquier altura vale)");
            n.frecuencia = r; fre = true;
        } else if (kv.clave == "fuerza") {
            n.fuerza = numero(kv);
            if (!(n.fuerza > 0.0) || n.fuerza > 1.0) falla(kv, "fuerza va de 0 (sin incluir) a 1");
        } else if (kv.clave == "volumen") { double db; if (!decibelios(kv, kv.valor, db)) falla(kv, "volumen=-inf no suena"); n.volumen_db = db; }
        else if (kv.clave == "posicion") n.posicion = numero_en(kv, -1.0, 1.0, "posicion");
        else if (kv.clave == "caida") {
            n.caida = numero(kv);
            if (!(n.caida > 0.0) || n.caida > 1e6) falla(kv, "caida (segundos) debe ser mayor que 0: nunca es infinita (eso es el organo)");
        } else if (kv.clave == "apagado") {
            n.apagado = numero(kv);
            if (!(n.apagado > 0.0) || n.apagado > 1e6) falla(kv, "apagado (segundos) debe ser mayor que 0");
        } else falla(kv, "clave desconocida para piano: '" + std::string(kv.clave) + "'");
    }
    if (!ini) falla(cabeza, "falta 'inicio'");
    if (!dur) falla(cabeza, "falta 'duracion'");
    if (!fre) falla(cabeza, "falta 'frecuencia'");
    doc.piano.push_back(n);
}

void leer_pedal(const std::vector<ClaveValor>& kvs, Rational unidad, const ClaveValor& cabeza, Document& doc) {
    TramoPedal t;
    bool ini = false, fin = false;
    for (const ClaveValor& kv : kvs) {
        if (kv.clave == "tipo") {
            if (kv.valor == "derecho") t.tipo = PedalTipo::Derecho;
            else if (kv.valor == "tonal") t.tipo = PedalTipo::Tonal;
            else if (kv.valor == "suave") t.tipo = PedalTipo::Suave;
            else falla(kv, "pedal desconocido: '" + std::string(kv.valor) + "' (derecho, tonal, suave)");
        } else if (kv.clave == "inicio") { t.inicio = por_unidad_p(kv, tiempo_no_negativo(kv), unidad); ini = true; }
        else if (kv.clave == "fin") { t.fin = por_unidad_p(kv, tiempo_no_negativo(kv), unidad); fin = true; }
        else if (kv.clave == "subida") t.subida = tiempo_no_negativo(kv);
        else if (kv.clave == "bajada") t.bajada = tiempo_no_negativo(kv);
        else if (kv.clave == "profundidad") t.profundidad = numero_en(kv, 0.0, 1.0, "profundidad");
        else if (kv.clave == "desde") t.desde_hz = numero_en(kv, 0.0, 1e300, "desde");
        else if (kv.clave == "hasta") t.hasta_hz = numero_en(kv, 0.0, 1e300, "hasta");
        else falla(kv, "clave desconocida para pedal: '" + std::string(kv.clave) + "'");
    }
    if (!ini || !fin) falla(cabeza, "pedal necesita inicio y fin");
    if (!(t.inicio < t.fin)) falla(cabeza, "pedal: fin debe ser mayor que inicio");
    if (t.fin - t.inicio < t.subida + t.bajada) falla(cabeza, "pedal: subida + bajada no caben entre inicio y fin");
    for (const TramoPedal& o : doc.pedales)
        if (o.tipo == t.tipo && t.inicio < o.fin && o.inicio < t.fin)
            falla(cabeza, "dos tramos del mismo pedal no pueden solaparse (escriba uno solo con su forma)");
    doc.pedales.push_back(t);
}

}  // namespace nava::inst
