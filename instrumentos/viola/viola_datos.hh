// The digital viola (docs/26; the bowed string under its primigenial name, author's msg 123). Data only.
#pragma once
#include <string>

#include "nava/rational.hh"

namespace nava {

struct NotaViola {
    Rational inicio{0, 1}, duracion{1, 1}, frecuencia{440, 1};
    double volumen_db = -12.0, posicion = 0.0;
    std::string tipo = "violin";              // a label only (violin, viola, violonchelo, contrabajo...): no wood, free pitch
    double presion0 = 0.6, presion1 = 0.6;    // 0..1: brightness, linear during the note
    double arco0 = 1.0, arco1 = 1.0;          // 0..1: bow speed (amplitude), linear during the note
    double vibrato_cents = 0.0, vibrato_hz = 5.5;
    Rational vibrato_retraso{3, 10};          // seconds for the vibrato to reach its depth (linear)
    Rational ligado{0, 1};                    // seconds of glide from `desde`
    Rational desde{0, 1};                     // hertz the glide starts from (0: no glide)
    Rational ataque{1, 20}, liberacion{3, 25};
};

}  // namespace nava
