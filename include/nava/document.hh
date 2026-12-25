// In-memory form of a .nava file (format version 0).
#pragma once
#include <string>
#include <vector>

#include "nava/rational.hh"
#include "instrumentos/organo/organo_datos.hh"
#include "instrumentos/piano/piano_datos.hh"
#include "instrumentos/viola/viola_datos.hh"
#include "instrumentos/sinte/sinte_datos.hh"

namespace nava {

struct Harmonic { int n = 1; double amplitude = 1.0; };  // n >= 1

// Linear ADSR. Times are exact seconds; sustain is a level 0..1.
struct Envelope {
    Rational attack{0, 1}, decay{0, 1}, release{0, 1};
    double sustain = 1.0;
};

// --- Synthesis chain (format version 1): syntax only. Its renderer was eradicated (msg 69), see docs/18. ---
enum class Wave { Sine, Saw, Square, Triangle };
enum class FilterKind { None, LowPass, HighPass, BandPass };
enum class Dest { Pitch, Volume, Cutoff, Width, Position };  // cents, dB, octaves, 0..1, -1..1
enum class LfoShape { Sine, Triangle, Square, Saw };

struct Modulator {
    Dest dest = Dest::Pitch;
    bool is_lfo = true;       // true: lfo (bipolar), false: envelope curve (0..1)
    double frequency = 1.0;   // lfo, hertz
    LfoShape shape = LfoShape::Sine;
    Envelope env;             // curve
    double depth = 0.0;
};

struct Synth {
    bool active = false;
    Wave wave = Wave::Sine;
    double width = 0.5;
    int unison = 1;
    double detune_cents = 0.0;
    double sub = 0.0;
    FilterKind filter = FilterKind::None;
    double cutoff_hz = 1000.0, resonance = 0.7071;
    std::vector<Modulator> mods;
};

struct Tone {
    Rational start{0, 1};      // seconds (already multiplied by the file's unit)
    Rational duration{1, 1};   // seconds
    Rational frequency{440, 1};// hertz
    double volume_db = -6.0;
    double position = 0.0;     // -1 left .. +1 right
    std::vector<Harmonic> harmonics{{1, 1.0}};
    Envelope envelope;
    Synth synth;
};

struct Document {
    int version = 0;      // 0 or 1 (the header number)
    Rational unit{1, 1};  // seconds per time unit of the file
    std::vector<Tone> tones;
    // digital instruments (docs/26), each defined in instrumentos/<name>/
    std::vector<NotaOrgano> organo;
    std::vector<TramoExpresion> expresion;   // the swell box of every organ
    std::vector<NotaPiano> piano;
    std::vector<TramoPedal> pedales;         // the pedals of every piano
    std::vector<NotaViola> viola;
    std::vector<NotaSinte> sinte;   // the digital synthesizer (docs/28)
};

}  // namespace nava
