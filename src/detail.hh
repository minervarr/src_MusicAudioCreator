// Private helpers shared by the renderer files (not installed).
#pragma once
#include <cstdint>
#include <span>
#include <string>
#include <vector>

#include "nava/document.hh"
#include "nava/precision.hh"

namespace nava::detail {
__extension__ typedef __int128 i128;

// floor / ceil of r * fs, clamped to >= 0
inline std::int64_t floor_frames(Rational r, std::uint32_t fs) {
    i128 n = (i128)r.num * fs;
    i128 q = n / r.den;
    if (n % r.den != 0 && n < 0) --q;
    return q < 0 ? 0 : static_cast<std::int64_t>(q);
}
inline std::int64_t ceil_frames(Rational r, std::uint32_t fs) {
    i128 n = (i128)r.num * fs;
    i128 q = n / r.den;
    if (n % r.den != 0 && n > 0) ++q;
    return q < 0 ? 0 : static_cast<std::int64_t>(q);
}

inline double envelope_level(const Envelope& e, double t, double dur) {
    const double a = to_double(e.attack), d = to_double(e.decay), r = to_double(e.release);
    auto sustain_phase = [&](double x) {
        if (x < a) return a > 0 ? x / a : 1.0;
        if (x < a + d) return 1.0 - (1.0 - e.sustain) * ((x - a) / d);
        return e.sustain;
    };
    if (t < dur) return sustain_phase(t);
    if (r <= 0) return 0.0;
    double lvl = sustain_phase(dur);
    double k = 1.0 - (t - dur) / r;
    return k > 0 ? lvl * k : 0.0;
}

// ---- the same envelope in double-double (PCM wider than 53 bits): exact rationals for the times, ~1e-32 for the rest
inline Dd dd_from_rational(Rational r) { return Dd::from_int(r.num) / Dd::from_int(r.den); }
inline bool dd_is_zero(Dd v) { return v.hi == 0.0 && v.lo == 0.0; }
inline Dd envelope_level_dd(const Envelope& e, Dd t, Dd dur) {
    const Dd a = dd_from_rational(e.attack), d = dd_from_rational(e.decay), r = dd_from_rational(e.release);
    const Dd one(1.0), sus(e.sustain);
    auto sustain_phase = [&](Dd x) {
        if (x < a) return e.attack.num > 0 ? x / a : one;
        if (x < a + d) return one - (one - sus) * ((x - a) / d);
        return sus;
    };
    if (t < dur) return sustain_phase(t);
    if (e.release.num <= 0) return Dd(0.0);
    const Dd lvl = sustain_phase(dur);
    const Dd k = one - (t - dur) / r;
    return Dd(0.0) < k ? lvl * k : Dd(0.0);
}
}  // namespace nava::detail
