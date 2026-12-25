// The digital piano (docs/26): what a .nava line `piano ...` and `pedal ...` say. Data only.
#pragma once
#include <limits>
#include <vector>

#include "nava/rational.hh"

namespace nava {

struct NotaPiano {
    Rational inicio{0, 1}, duracion{1, 1}, frecuencia{440, 1};   // duracion: the key is held this long
    double fuerza = 0.7;           // 0 < v <= 1: brightness and level of the strike
    double volumen_db = -12.0, posicion = 0.0;
    double caida = 0.0;            // T (s) of the slow stage's 60 dB fall; 0: the natural one for this pitch
    double apagado = 0.12;         // T (s) of the damper's 60 dB fall
};

enum class PedalTipo { Derecho, Tonal, Suave };

// One stretch of a pedal: a trapezoid from inicio (rising during subida) to fin (falling during bajada).
struct TramoPedal {
    PedalTipo tipo = PedalTipo::Derecho;
    Rational inicio{0, 1}, fin{1, 1}, subida{0, 1}, bajada{0, 1};
    double profundidad = 1.0;      // 0..1
    double desde_hz = 0.0, hasta_hz = std::numeric_limits<double>::infinity();   // notes it acts on
};

}  // namespace nava
