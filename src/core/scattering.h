#pragma once
#include <QString>

namespace xrd {
double f0(const QString &element, double s);   // neutral atom, s = sin θ / λ (Å⁻¹); NaN for an unknown element
bool knownElement(const QString &element);
}  // namespace xrd
