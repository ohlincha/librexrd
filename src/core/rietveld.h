#pragma once
// Rietveld refinement: the whole scan fitted point by point with the patterns calculated from the crystal structures,
// and the amounts by Hill & Howard (ZMV). Design and formulas: docs/rietveld.md.
#include "core/phase.h"

#include <functional>

namespace xrd {

// the instrument and sample terms shared by all phases, and the per-phase Lorentzian width (crystallite size)
struct RietveldProfile {
    double zero = 0, displacement = 0;   // ° 2θ: zero error, and D in D·cos θ (sample displacement)
    double U = 0, V = 0, W = 0.004;      // Gaussian: H_G² = U tan²θ + V tan θ + W (°²)
    double X = 0;                        // Lorentzian: H_L = X tan θ + Y_p / cos θ (°)
    double asymmetry = 0;                // P in 1 − P·sign(Δ)·Δ²/tan θ (°⁻²)
    QVector<double> Y;                   // per phase (°); missing entries count as 0
    QVector<double> march;               // per phase March–Dollase number (1: none); missing: 1
    QVector<std::array<double, 3>> axis; // per phase texture direction (hkl); missing: none
};

struct RietveldOptions {
    double monochromator = NAN;   // 2θ of a monochromator crystal (°), e.g. 26.6 for graphite with Cu; NaN or 0: none
    QString monochromatorNote;    // the sentence said with the result: with or without it, and why
    int background = 6;           // Chebyshev terms
    bool texture = false;         // step 4: March–Dollase, one direction per phase (the axis below, or 001)
    QVector<std::array<double, 3>> axis;   // per phase; empty: 0 0 1
    double tthMin = NAN, tthMax = NAN;     // range used; NaN: the whole scan
    int maxIterations = 40;       // per step
    double zero = NAN;            // start of the zero error (°), e.g. the offset the phase search found
    double cellRange = 1.5;       // how far a cell may move from the structure file: lengths ± this %, angles ± this in degrees
                                  // (a cell held at that limit is warned of: cell-limit)
    QVector<Phase> reference;     // per phase its structure file as read: the cell range is measured from it, while the
                                  // refinement starts from the cell given (the search's); empty or another phase: the one given
    QStringList foil;             // phases the search recognised by their line positions alone (a rolled foil): their line
                                  // intensities are no powder's, so no amounts beside them (texture-limit)
};

// wt%: added (in quadrature) to the statistical ESD of an amount for the ± shown. Counting statistics give 0.05-0.2 wt%; on the
// weighed IUCr round-robin mixtures 1b-1h (Madsen et al., J. Appl. Cryst. 34 (2001) 409) the refined amounts were off by 0.1-0.9
// wt% (rms 0.44): with this floor 2/3 of them lie within ± and all within 2 ±. Grain size, microabsorption, structure files and
// weighing are in it; a phase not refined, texture or an amorphous part are not.
constexpr double kAmountFloor = 0.5;

struct RietveldPhase {
    QString name, formula, source;
    double scale = NAN, sScale = NAN;         // S on m|F|²·LP/V²
    double wt = NAN, sWt = NAN;               // % by weight of the phases refined (Hill & Howard), 1 σ from counting statistics
    double uWt = NAN;                         // the ± shown: √(sWt² + kAmountFloor²), what amounts really scatter by
    double a = NAN, b = NAN, c = NAN, alpha = NAN, beta = NAN, gamma = NAN;
    double sa = NAN, sb = NAN, sc = NAN, salpha = NAN, sbeta = NAN, sgamma = NAN;
    double volume = NAN, sVolume = NAN;       // Å³
    double Y = NAN, sY = NAN;                 // Lorentzian width term (°)
    double march = 1, sMarch = NAN;           // March–Dollase number (1: not refined)
    double cellMass = NAN;                    // g/mol of the cell content (ZM)
    double unitMass = NAN;                    // g/mol of the formula unit: the cell content reduced by the greatest common divisor
                                              // of its atom counts (NaN when a count is not near a whole number)
    double tau = 1;                           // Brindley microabsorption factor the amount was divided by
    int lines = 0, own = 0;                   // lines in range (≥ 1 % of the strongest), and of those clear of other phases' lines
    bool dispersion = false;                  // f′, f″ of the tube used
};

struct RietveldParam { QString name; double value = NAN, esd = NAN; bool refined = false, atBound = false; };

struct Rietveld {
    bool ok = false;               // a result (it may still carry warnings)
    bool converged = false;        // every step settled
    QString error;                 // why there is no result
    QString monochromator;         // RietveldOptions::monochromatorNote: said with the amounts
    QVector<RietveldPhase> phases;
    RietveldProfile profile;
    double sZero = NAN, sDisplacement = NAN;
    QVector<double> tth, obs, calc, bg;   // the range refined
    double rwp = NAN, rexp = NAN, rp = NAN, gof = NAN;
    double esdFactor = 1;          // Bérar–Lelann correction applied to every ESD
    int points = 0, parameters = 0;
    QVector<RietveldParam> params; // every parameter at the end
    QStringList steps;             // one line per step: what was refined, Rwp, converged or not
    // id (stable, for programs): not-settled, singular, not-detected (amount not above 3 statistical σ; limit: the upper limit,
    // wt%), uncertain-amount (seen, but not above 2 × the ± shown), few-own-lines, texture, no-adp, no-dispersion, correlated,
    // at-limit, texture-limit (a foil, or a texture parameter at its limit: no amounts), cell-limit (a cell held at the range allowed), zero-displacement (displacement held at 0: it cannot be told
    // apart from the zero error), misfit, not-refined (rietveldMissing)
    struct Warning { QString phase, what, todo, id; double limit = NAN; };
    QVector<Warning> warnings;     // the result cannot be fully trusted because ...
    QStringList skipped;           // phases not refined (no structure) and why
    bool singular = false;         // parameters depend on each other: no ESDs (NaN), amounts of the phases named not determined
    QStringList dependent;         // the phases concerned
    QVector<double> weight;        // the weight of each point in the fit (1/variance), for rietveldMissing
};

// the calculated pattern without background (tests, synthetic scans): scales per phase, Kα1/Kα2
QVector<double> rietveldPattern(const QVector<Phase> &phases, const QVector<double> &scales, const RietveldProfile &prof,
                                const QVector<double> &tth, double l1, double l2, double ratio, double monochromator = NAN);
Rietveld refineRietveld(const Pattern &pt, const QVector<Phase> &phases, const RietveldOptions &o = RietveldOptions());
// Phases not refined whose lines stand in the difference curve (measured − fit): each is added to r.warnings with
// "tick it and refine again". A linear scale of each candidate's pattern against the difference; it counts when that scale is
// positive, at least 5 σ, and takes away at least 1 % of χ². Returns the names found.
QStringList rietveldMissing(Rietveld *r, const Pattern &pt, const QVector<Phase> &candidates, double monochromator = NAN);
QString rietveldText(const Rietveld &r);   // plain text: amounts, cells, fit, warnings
QString rietveldJson(const Rietveld &r);   // the same as JSON (no curves)
// several scans: {"program", "content", "format", "scans": [ {"scan": name, ...as above} ]}, as the amounts JSON of several scans
QString rietveldJson(const QVector<Rietveld> &rs, const QStringList &scans);

// work() on up to n threads (the caller's one of them) until it returns on each; all joined before return. A thread that
// cannot be started (a thread quota) is skipped: the threads that did start, and the caller, finish the work. An exception
// from work() is passed on after all are joined. failAfter ≥ 0: a test pretends the start fails after that many threads.
void runParallel(int n, const std::function<void()> &work, int failAfter = -1);

}  // namespace xrd
