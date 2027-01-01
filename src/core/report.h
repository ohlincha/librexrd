#pragma once
// One scan's analysis: peaks, phases with refined cells and sizes, layer series, and the findings (verdict and
// what to do), shared by the window and librexrd-cli.
#include "core/amount.h"

#include <QJsonObject>

namespace xrd {

struct Finding {
    enum Level { Stop, Warning, Note } level = Note;
    QString where, what, todo;
    bool answer = false;   // a note about what the phase is: shown at once
    QString place() const;    // `where` in full words, for people
    bool detail = false;   // changes no answer: listed in the report, and in the window on request
};

struct Options {
    double instFwhm = NAN;   // ° 2θ: the instrument's own peak width (from a standard); NaN: unknown
    double K = kScherrerK;   // Scherrer constant, with the integral breadth
    QStringList ask;         // phases asked for: a verdict with a limit for each, found or not
    double minSnr = 5;       // peak detection threshold (counting-noise σ)
    enum Mono { MonoAsFile, MonoOn, MonoOff } mono = MonoAsFile;   // monochromator polarisation in the amounts from peak areas
};
// 2θ (°) of the monochromator the amounts allow for (NaN: none) and the sentence said beside them
double monochromatorUsed(const Options &o, const Scan &scan, double lambda, QString *why);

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
    QVector<SecondCell> seconds;   // a second phase of the same structure type beside one found (suspected or found)
    struct Asked { QString name, text; Match::Verdict verdict = Match::Absent; double wt = NAN, sWt = NAN, below = NAN, absentAt = NAN; bool known = false; double ifPresent = NAN; bool clash = false; };
    QVector<Asked> asked;      // the answers to Options::ask
    QVector<Basal> basal;
    QVector<int> unexplained, stronger;
    QStringList kbeta;         // unexplained peaks that are Kβ or W Lα lines of strong peaks, as text
    QVector<Finding> findings;
    double assigned = NAN;     // share of the crystalline peak intensity (Kα1 areas) on peaks the phases explain
    QVector<int> confirmed;    // peaks the phases found (Present) explain
    enum PeakClass { ByPhase, ByPossible, TubeLine, TooStrong, Unexplained };
    QVector<int> peakClass;    // per peak: what accounts for it (one classification for every view)
    Amounts amounts;           // how much of each phase found, by weight, and of each element
    bool named = false;        // references were compared
    double detect = NAN;       // the weakest peak that would be found, as a share of the strongest peak's height
    QStringList hidden;        // phases whose lines all sit under those of a phase found ("LiF under Al")
    QString answer() const;    // the same in words that need no key: what the phases found account for (window, report)
    QString verdict() const;   // Not reportable / Phases not identified / Phases identified in part / Usable, with care / Usable
};

Result analyseScan(const Scan &scan, const QVector<Phase> &refs, const Options &o = Options());
QString seriesTable(const QVector<Result> &results, bool csv);   // rows: scans; what is new against the first
QJsonObject amountsObject(const Result &r);                 // the amounts of one scan for another program
QByteArray amountsJson(const QVector<Result> &results);
QString reportHead(const Options &o);   // what holds for the whole report
QString reportText(const QVector<Result> &results, const Options &o);

}  // namespace xrd
