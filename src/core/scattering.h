#pragma once
#include <QString>
#include <cmath>

namespace xrd {
double f0(const QString &element, double s);   // neutral atom, s = sin θ / λ (Å⁻¹); NaN for an unknown element
struct Dispersion { double mass = NAN, f1 = NAN, f2 = NAN, mu = NAN; };   // g/mol, f', f'', cm²/g; NaN: not tabulated
Dispersion dispersion(const QString &element, double lambda);   // at Kα1 of a Cr, Fe, Co, Cu, Mo or Ag tube (within 0.5 %)
bool knownElement(const QString &element);
}  // namespace xrd
