// The digital synthesizer (docs/28; author's msgs 144-145): the IDEAL oscillator, not a simulated analogue machine. Data only.
// Sawtooth, pulse of any width (square at 1/2) or sine, each an infinite series in closed form; the brightness rho (the
// "filter") is a function of time; unison copies with exact detune; a sine sub-oscillator; glide and vibrato with the exact
// phase integral; an ADSR amplitude made of straight lines. No drift, no noise, no saturation: those would be simulation.
#pragma once
#include "nava/rational.hh"

namespace nava {

enum class OndaSinte { Sierra, Pulso, Seno };

struct NotaSinte {
    Rational inicio{0, 1}, duracion{1, 1}, frecuencia{440, 1};   // seconds (already times the file's unit), hertz
    double volumen_db = -12.0, posicion = 0.0;
    OndaSinte onda = OndaSinte::Sierra;
    double ancho0 = 0.5, ancho1 = 0.5;         // pulse width (0.01..0.99), linear during the note
    double brillo0 = 0.7, brillo1 = 0.7;       // rho (0..0.98): linear from brillo0 to brillo1 in brillo_tiempo, then held
    Rational brillo_tiempo{0, 1};              // seconds; 0 = the whole duration
    int voces = 1;                             // unison copies (1..16)
    double desafinar = 0.0;                    // cents: the copies spread evenly from -desafinar to +desafinar
    double abrir = 0.0;                        // 0..1: the copies spread in the stereo field around `posicion`
    bool sub = false; double sub_db = 0.0;     // a sine one octave below, at `sub_db` relative to the note
    double vibrato_cents = 0.0, vibrato_hz = 5.5;
    Rational vibrato_retraso{0, 1};            // seconds for the vibrato to reach its depth (linear)
    Rational ligado{0, 1}, desde{0, 1};        // glide: seconds, and the hertz it starts from
    Rational ataque{1, 200}, caida{0, 1}, liberacion{1, 20};   // seconds
    double sostenido = 1.0;                    // 0..1: level after the decay
};

}  // namespace nava
