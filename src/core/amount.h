#pragma once
// How much of each phase: weight % of the crystalline phases found, from the peak areas and the calculated absolute
// intensities, and the atomic % of the elements that follow from it. Semi-quantitative: no refinement of a whole pattern.
#include "core/second.h"

namespace xrd {

struct PhaseAmount {
    int match = -1;              // index into the matches
    QString name, formula, cod;  // cod: the COD number, empty for another source
    double wt = NAN, sWt = NAN;  // % by weight of the crystalline phases found; 1 σ (NaN for the only phase found)
    double mol = NAN, sMol = NAN;   // % of the formula units, as the structure file writes the formula (NaN when one phase has none)
    double unitMass = NAN;       // g/mol of that formula unit
    int lines = 0;               // peaks that are mostly this phase's and strong enough to judge it by
    double scatter = NAN;        // relative scatter of observed / calculated intensity between them
    QString texture;             // the direction (hkl) of the preferred orientation taken into account, else empty
    double march = 1, moved = 0;
    double textureFactor = 1;      // its share after the texture correction / before it
    bool marchEdge = false;        // the March–Dollase number found is at the end of the range tried: the texture is beyond the correction   // its March–Dollase number; relative error of the share from it: half of the change, or the difference to other directions that fit as well
    double absorption = NAN;     // linear absorption coefficient, 1/cm
    QStringList orElse;          // phases with nearly the same lines: the amount is that of one of them
    bool orDiffers = false;      // and with one of them the amounts or the elements would be others
    int secondOf = -1;           // a second phase of the same structure type with another cell: the match it stands beside (match is -1)
    std::array<double, 3> cell{NAN, NAN, NAN}, sCell{NAN, NAN, NAN};   // of such a phase (and of the phase it stands beside): a, b, c (Å), 1 σ
    bool poor() const { return lines < 2 || scatter > 0.6; }   // the lines judge it badly: ± at least 40 % of the amount
    QString mark() const;        // " (1 line)" and the like after the amount of such a phase, else empty
};
struct ElementAmount { QString element; double at = NAN, sAt = NAN; };   // atomic %, 1 σ
struct PhaseLimit { QString name, formula; double wt = NAN; bool possible = false; int match = -1; double absentAt = NAN; double ifPresent = NAN; bool clash = false; };   // absentAt: °2θ of its strongest line that is not there, clear of the lines of others
//   // ifPresent: a possible phase, the wt % its lines found give if it is there (not an amount: it is not confirmed)
//   // clash: its lines found give more than its missing lines allow (ifPresent then NaN): they do not fit together
//   // not found: less than wt %; NaN: could be more than half, its lines lie under those of a phase found, or are out of range

struct Amounts {
    enum Verdict { Report, Check, None } verdict = None;
    bool shown() const { return verdict != None; }
    struct Reason { bool stops = false; QString what, todo, brief, phase; };   // brief: for a table cell; phase: the one it is about, empty for the scan
    QVector<Reason> reasons;          // why not "Can be reported", the most important first
    QVector<PhaseAmount> phases;      // the phases found (wt NaN when no amounts are given)
    QVector<ElementAmount> elements;  // empty when no amounts are given
    QString limitsBasis;              // nothing found: what the limits are measured against
    QVector<PhaseLimit> limits;       // the references not found, "possible" ones first
    double unexplained = NAN;         // share of the peak intensity beyond what the amounts of the phases give (Result::assigned asks for the positions, and 3× of the strength)
    double elsewhere() const { return unexplained - tooStrong; }   // the part where the phases found have no line
    double tooStrong = NAN;           // the part of it that is on lines of these phases
    QStringList weak;                 // light elements XRD sees badly in these phases (H, Li ... beside heavier ones)
    QStringList notes;                // what the numbers rest on
    double grain = NAN;               // µm: the uncertainty holds for grains up to this size; NaN: it does not matter here
    double monoTwoTheta = NAN;        // 2θ of the monochromator crystal the calculated intensities allow for; NaN: none
    QString monochromator;            // a sentence: with or without it, and why (the file, or set by hand); empty: not stated, none used
    QString verdictText() const;
    QString statement() const;        // one sentence with the numbers: of what they are, what they leave out, when ± holds
    static QString number(double v, double s);           // "38.2 ± 2.9"
    QString molCell(int match, QString *why) const;      // the same in mol%; empty for the phases not found
    QString cell(int match, QString *why) const;         // the table cell of one reference; why: what it means
    static QString basis();           // of what the percentages are
    static QString notSeen();         // what they leave out
};
// minSnr: the threshold of the peak search
// Microabsorption (Brindley 1945, as used by Taylor, Powder Diffr. 6 (1991) 2): a grain of phase i absorbs more or less than
// the mixture around it, and its lines change by tau_i = (1/V) ∫ exp(−(µ_i − µ̄) x) dV over the grain (x: path in the grain).
// Rietveld amounts are divided by tau_i. Grain size: diameter in µm, 0 switches the correction off.
void setGrainSize(double um);
double grainSize();
double brindleyTau(double dmuR);   // (µ_i − µ̄)·R, R the grain radius: a sphere, the path in and out at back reflection
double linearAbsorption(const Phase &p, double wavelength);   // 1/cm; NaN when not known
// tau of each phase from its µ (1/cm), density (g/cm³) and amount (any scale): µ̄ of the solid from the amounts after the correction
QVector<double> brindleyFactors(const QVector<double> &mu, const QVector<double> &rho, const QVector<double> &amount);
// monoTwoTheta: 2θ (°) of a monochromator crystal, its polarisation applied to the calculated intensities (not to a card's
// measured I/Ic); NaN or 0: none. monoWhy: the sentence shown beside the amounts.
Amounts quantify(const Pattern &pt, const QVector<Match> &matches, double minSnr = 5, const QVector<SecondCell> &seconds = {},
                 double monoTwoTheta = NAN, const QString &monoWhy = {});
double monochromatorFactor(double tth, double monoTwoTheta);   // intensity with the crystal / without, at 2θ (°); 1 without one
double graphiteMonochromator(double lambda);                   // 2θ (°) of graphite 002 (d = 3.354 Å) for this wavelength
// how much stronger a line is when the crystals lie with the normal of the plane `axis` (hkl) along that of the flat sample
double marchDollase(const Phase &p, const Reflection &line, const std::array<double, 3> &axis, double r);
double corundumRatio(const Phase &p, double lambda);   // I/Ic: strongest line against corundum's strongest, 1:1 by weight

}  // namespace xrd
