// The digital organ (docs/26): what a .nava line `organo ...` and `expresion ...` say. Data only.
#pragma once
#include <vector>

#include "nava/rational.hh"

namespace nava {

enum class RegistroTipo { Flauta, Tapada, Principal, Lengueta };

struct Registro {
    RegistroTipo tipo = RegistroTipo::Principal;
    Rational pies{8, 1};            // any positive rational: the stop sounds at (8 / pies) times the note
    double db0 = 0.0, db1 = 0.0;    // level at the note's start and at its release (linear in amplitude between them)
    bool sonido0 = true, sonido1 = true;   // false: -inf (silence) at that end
    double brillo = -1.0;           // rho of the series; < 0: the kind's own
};

struct NotaOrgano {
    Rational inicio{0, 1}, duracion{1, 1}, frecuencia{440, 1};   // seconds (already times the file's unit), hertz
    double volumen_db = -12.0, posicion = 0.0;
    std::vector<Registro> registros;                             // empty: principal 8
    Rational ataque{1, 50}, liberacion{1, 20};                   // seconds
};

// The swell box: one line of time for every organ of the file. Linear in amplitude inside each stretch, 1 outside.
struct TramoExpresion {
    Rational inicio{0, 1}, fin{1, 1};
    double db0 = 0.0, db1 = 0.0;
    bool sonido0 = true, sonido1 = true;
};

}  // namespace nava
