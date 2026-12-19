#pragma once
// One scan's analysis: peaks, phases with refined cells and sizes, layer series, and the findings (verdict and
// what to do), shared by the window and librexrd-cli.
#include "core/phase.h"

namespace xrd {

struct Finding {
    enum Level { Stop, Warning, Note } level = Note;
    QString where, what, todo;
};

struct Options {
    double instFwhm = NAN;   // ° 2θ: the instrument's own peak width (from a standard); NaN: unknown
    double K = 0.9;          // Scherrer constant
    double minSnr = 5;       // peak detection threshold (counting-noise σ)
};

struct PhaseSize {           // crystallite size and strain of one phase from its own, unshared lines
    int lines = 0;
    double scherrerNm = NAN, scherrerSpread = NAN;   // mean over the lines, and their standard deviation
    bool lowerLimit = true;
    double whNm = NAN, whStrain = NAN, whR2 = NAN;    // Williamson–Hall: β cosθ = Kλ/D + 4 ε sinθ (needs ≥ 3 lines)
};

struct Result {
    Pattern pt;
    QVector<Match> matches;
    QVector<CellFit> cells;    // per match (ok only for those found and refined)
    QVector<PhaseSize> sizes;  // per match
    QVector<Basal> basal;
    QVector<int> unexplained, stronger;
    QStringList kbeta;         // unexplained peaks that are Kβ or W Lα lines of strong peaks, as text
    QVector<Finding> findings;
    QString verdict() const;   // Not reportable / Usable, with care / Usable
};

Result analyseScan(const Scan &scan, const QVector<Phase> &refs, const Options &o = Options());
QString reportText(const QVector<Result> &results, const Options &o);

}  // namespace xrd
