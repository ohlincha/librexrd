#pragma once
// Reference phases: a crystal structure read from a CIF (COD or your own), its calculated powder pattern,
// matching against a measured pattern, and refinement of the cell from the measured peak positions.
#include "core/peaks.h"

#include <QMap>
#include <QSet>
#include <array>
#include <complex>

namespace xrd {

struct Reflection { int h, k, l, mult; double d, tth, intensity; };   // intensity: strongest = 100

struct Atom { QString label, element; double x = 0, y = 0, z = 0, occ = 1, B = 0.5; bool adp = false; };   // adp: B (or U) from the file, else 0.5 Å² assumed
struct SymOp { std::array<std::array<double, 3>, 3> r{}; std::array<double, 3> t{}; };

struct Phase {
    QString name, formula, source;   // source: file (and the database id when the CIF gives one)
    double a = NAN, b = NAN, c = NAN, alpha = 90, beta = 90, gamma = 90;
    QString system;                  // cubic, tetragonal, hexagonal, orthorhombic, monoclinic, triclinic (from the cell)
    QVector<SymOp> ops;
    QVector<Atom> atoms;             // the asymmetric unit as the CIF gives it
    QVector<Reflection> sticks;      // a reference card's lines (d, I, hkl; hkl 0 0 0 when the card gives none)
    QStringList notes;
    bool airSensitive = false;       // a phase that does not last in air: only clear evidence counts
    // a solid solution between two phases of one structure: the cells of its end members (first: no Li). Empty for an ordinary phase
    QVector<std::array<double, 3>> ends;
    QStringList endNames;
    QString mixElement;             // the element whose amount changes between them
    double iic = NAN;               // a card's I/Ic (strongest line against corundum's, 1:1 by weight); NaN: the card gives none
    bool cellRefined = false;        // a card's cell refined on a scan: its lines move with it
    bool builtIn = false;            // shipped with the program (resources/phases)
    double volume() const;
    double d(int h, int k, int l) const;
};


bool readCif(const QString &path, QVector<Phase> *phases, QString *error);   // every data block with a cell
bool parseCif(const QString &text, QVector<Phase> *phases, QString *error);
// a reference card as a table of lines: ICDD PDF card exports (text/CSV), AMCSD .dif, or your own list.
// Columns found by their headers (d, 2θ, I, h k l); cell and PDF number read from the lines above the table.
bool readCard(const QString &path, QVector<Phase> *phases, QString *error);
bool parseCard(const QString &text, const QString &fallbackName, QVector<Phase> *phases, QString *error);
bool readReference(const QString &path, QVector<Phase> *phases, QString *error);   // by content: CIF or card
bool validCell(const Phase &p);   // lengths, angles and metric make a real cell
// index.csv (file,name,note) and its CIFs in a folder. Note "air": does not last in air. A line
// "mix,name,formula,element,file without it,file with it" is a solid solution between two of them.
QVector<Phase> phasesIn(const QString &folder);
Phase solidSolution(const Phase &without, const Phase &with, const QString &element, const QString &name, const QString &formula);
QString ownPhaseFolder();         // LibreXRD/phases in the user's data folder
// the same structure: same crystal system and number of symmetry operations, cell lengths within 1 %, angles within 1°, the
// same atoms per cell (within 2 %) and the same calculated lines (intensities within 4 %) (structures only; cards and
// solid solutions never)
bool sameCrystal(const Phase &a, const Phase &b);
// removes each built-in phase that a phase not built in (the user's folder, a CIF given) repeats: the user's file is kept
void dropBuiltInRepeats(QVector<Phase> *phases);
QVector<Phase> builtInPhases();   // the COD structures shipped with the program (resources/phases), then the user's own
QVector<Reflection> powderPattern(const Phase &p, double lambda, double tthMax, double tthMin = 0);
// the same lines on an absolute scale: |F|² × multiplicity × LP / V² (e²/Å⁶), with the dispersion corrections of the
// tube's wavelength. For amounts. Empty for a card and for a wavelength without tabulated corrections.
QVector<Reflection> absolutePattern(const Phase &p, double lambda, double tthMax, double tthMin = 0);
// m|F|² of each reflection (no LP, no volume), with the tube's dispersion corrections where tabulated (*dispersion: whether);
// empty for a card. For the Rietveld refinement.
QVector<Reflection> structureLines(const Phase &p, double lambda, double tthMax, double tthMin = 0, bool *dispersion = nullptr);
// The reflections for the Rietveld refinement, the cell-independent part of F kept so that |F|² can be calculated again for
// any cell: every reflection with qMin ≤ 1/d ≤ qMax at the phase's cell, grouped by symmetry orbit (the phase's operators,
// with Friedel mates); per group the representative h k l, the multiplicity, and per scatterer kind (element, B) the sum
// A = Σ occ·exp(2πi h·r). F(h) = Σ (f0(s) + f′ + i f″)·exp(−B s²)·A; F(−h) the same with A conjugated.
struct StructureTerms {
    QStringList el;                          // per scatterer kind
    QVector<double> B;                       // Å², per kind
    QVector<std::complex<double>> fp;        // f′ + i f″ per kind (0 without tabulated dispersion)
    struct Group { int h, k, l, mult; QVector<std::complex<double>> A; };
    QVector<Group> groups;                   // systematic absences (|F|² ≈ 0 at the cell) left out
    QSet<qint64> all;                        // every h k l enumerated (hklKey), absences included
    bool dispersion = false;
    double qMin = 0, qMax = 0;
    static qint64 hklKey(int h, int k, int l) { return (qint64(h + 2048) << 24) | (qint64(k + 2048) << 12) | qint64(l + 2048); }
    double f2(int g, double s) const;        // mult·(|F(h)|² + |F(−h)|²)/2 at s = sin θ / λ
};
StructureTerms structureTerms(const Phase &p, double lambda, double qMin, double qMax);
struct CellContent { double mass = NAN; QMap<QString, double> atoms; bool known = true; QStringList added; };   // g/mol per cell, atoms per cell
CellContent cellContent(const Phase &p);   // from the sites and occupancies; elements only the formula names (H, often) are added
QMap<QString, double> formulaAtoms(const QString &formula);   // "Al2 O3", "Al₂O₃", "Ni(OH)2"; empty when not readable

struct Match {
    enum Verdict { Absent, Possible, Present } verdict = Absent;
    int phase = -1;
    int lines = 0, found = 0;   // resolvable lines expected in range (≥ 2 % of the strongest), and found
    double chance = 1;          // probability that this many lines fall on measured peaks by coincidence
    double cover = 0;           // the mean chance for one line to land on a measured peak
    int peaksHit = 0;           // measured peaks its expected lines fall on
    int consistent = 0;         // of those, the most whose observed/calculated intensity agree within 4×
    Phase cell;                 // the phase with the cell the match used (refined when the lines allowed it)
    int strongLines = 0;        // > 0: the lines found are its strongest (this many, all strong ones in range), judged on them alone
    QStringList missingStrong;  // strong calculated lines (≥ 30 %) without a measured peak, as "hkl 2θ"
    QString why;                // the verdict in words
    QString twinOf;             // a stronger match that accounts for the same peaks
    QStringList twins;          // the same, as separate names
    QStringList orElse;         // references that fit the same peaks as well: one or the other
    QStringList settled;        // look-alikes (cells within 1.5 %) that the cell or the intensities rule out
    int own = -1;               // peaks that only this phase explains, beside a clear one; -1: not judged that way
    bool ruledOut = false;      // a solid solution or its end member, when the other is the answer: not judged again
    double x = NAN;             // solid solution: the share of the second end member, from the cell volume (volume linear in x)
    QString textured;           // cubic: the one line family (h00, hh0 or hhh) scaled apart, e.g. "220 4.8× stronger"
    int texFamily = 0;          // that family (1 h00, 2 hh0, 3 hhh; 4: several, identified by positions alone), 0 when none was needed
    double texScale = 1;        // its observed/calculated intensity relative to the other lines
    double texBase = NAN;       // observed area / calculated intensity on the other lines (texture only)
    QSet<int> texPeaks;         // the measured peaks of that family
    QVector<int> explains;      // the measured peaks this phase accounts for (position and intensity)
    double score = 0;         // 0…1: share of the calculated intensity (in range) found among the measured peaks
    double explained = 0;     // share of the measured peaks this phase accounts for
    double shift = 0;         // common 2θ offset applied (°)
    double cellOff = 0;       // the largest relative change of an axis from the reference to the cell used
    QVector<int> peakOf;      // per calculated reflection in range: index of the measured peak, or -1
    QVector<Reflection> refl; // the calculated reflections in the measured range
};
// every phase is tried with one zero shift for the whole scan (taken from the clearest phase, within ±0.3°)
QVector<Match> matchPhases(const Pattern &pt, const QVector<Phase> &phases, double tol = 0.12);
QVector<int> explainedBy(const Pattern &pt, const Match &m, const QSet<int> &shared = {});   // peaks the phase accounts for, intensity included; shared: peaks other phases hold (left out of its scale)
// peaks on a line of a found phase but over 3× stronger than it predicts (texture, or a second phase there)
QVector<int> strongerThanPredicted(const Pattern &pt, const QVector<Match> &ms);
QVector<int> unexplainedPeaks(const Pattern &pt, const QVector<Match> &m, double tol = 0.12);   // indices into pt.peaks

struct CellFit {
    bool ok = false;
    double a = NAN, b = NAN, c = NAN, alpha = NAN, beta = NAN, gamma = NAN, zero = 0, volume = NAN;
    double sa = NAN, sb = NAN, sc = NAN, salpha = NAN, sbeta = NAN, sgamma = NAN, szero = NAN, svolume = NAN;
    double displacement = 0, sdisplacement = NAN;   // s in s·cos θ (°), when a displaced sample was fitted
    int used = 0;             // reflections used
    bool zeroFixed = false;
    int parameters = 0;       // fitted (cell terms + zero)   // too few lines to fit the zero shift too: held at the matched one
    double rms = NAN;         // °2θ, observed − calculated
    QString why;
};
CellFit refineCell(const Pattern &pt, const Phase &p, const Match &m, const QSet<int> &exclude = {});   // exclude: peaks of other phases
// the same for the cell reported: with the sample displacement (s·cos θ) where the lines show one
CellFit refineSampleCell(const Pattern &pt, const Phase &p, const Match &m, const QSet<int> &exclude = {});

}  // namespace xrd
