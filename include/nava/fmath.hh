// Own mathematical functions (stage B2 of docs/24): the same result on ANY computer.
//
// The system's libm (glibc) does not promise the same last bit across versions, nor across CPUs (it picks variants with or
// without FMA at run time). Everything that defines a value of an export (synthesis parameters, the DSD loop design, the gains,
// the Gauss nodes, the continuous peak) goes through these functions instead: they are computed in the project's own
// double-double (include/nava/precision.hh, ~1e-31) with IEEE basic operations only (+ - * / sqrt fma, no FMA contraction:
// -ffp-contract=off), which every x86-64 computer does identically, and rounded to the nearest double. So a .brava made on another
// computer has the same bytes, and a part can be checked by recomputing it. Correctly rounded except in the astronomically rare
// case of a value within ~1e-31 of a midpoint between two doubles; deterministic always.
#pragma once
#include "nava/precision.hh"

namespace nava::fm {

// The set of functions the values are computed with (stage B2 of docs/24), recorded in every .brava. A correctly rounded function has
// one right answer, so this only changes if a function is added or one is found to be wrong (then old files are recomputed).
inline constexpr const char* kMathId = "fm-1";


double sin(double x);
double cos(double x);
void sincos(double x, double& s, double& c);
double exp(double x);
double exp2(double x);
double log(double x);              // x > 0
double log10(double x);            // x > 0
double pow(double x, double y);    // x > 0, or any x with an integer y
double pow10_over20(double db);    // 10^(db/20)
double hypot(double x, double y);

// long double (the DSD loop can run in long double): from the same double-double values
long double sin(long double x);
long double cos(long double x);
long double hypot(long double x, long double y);

// double-double helpers
Dd dd_log(Dd x);                   // x > 0
Dd dd_sin(Dd x);                   // radians
Dd dd_cos(Dd x);

}  // namespace nava::fm
