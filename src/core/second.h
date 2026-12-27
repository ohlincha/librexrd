#pragma once
// A second phase of the same structure type with another cell (a solid solution of two compositions): shoulders, doubled
// or asymmetric lines beside those of a phase found, seen from the profile of the scan, not from the list of peaks.
#include "core/phase.h"

namespace xrd {

struct SecondCell {
    enum State { None, Suspected, Found } state = None;   // Suspected: the lines are not those of one cell, but the share is not fixed
    int match = -1;                       // the phase it belongs to
    double share = NAN, sShare = NAN;     // its part of the intensity of both (0...1), 1 σ
    std::array<double, 3> main{NAN, NAN, NAN}, cell{NAN, NAN, NAN}, sMain{NAN, NAN, NAN}, sCell{NAN, NAN, NAN};   // a, b, c (Å) of both, 1 σ
    int lines = 0, tested = 0;            // lines that carry it, of those tested
    double offset = NAN;                  // °2θ, the zero offset of both sets in the fit (the match's shift may lean towards one set)
    double chiOne = NAN, chiTwo = NAN;    // fit with one cell and any broadening, and with two cells
    QString cellText() const;             // "a 4.195, c 6.1 Å", equal axes once
    QString system;
    double strongest = 0;                 // σ
};
SecondCell secondCell(const Pattern &pt, const QVector<Match> &ms, int match);

}  // namespace xrd
