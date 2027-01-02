// librexrd-cli [--peaks | --report [--inst FWHM]] [--cif FILE]... SCAN...
//   prints what was read (format, range, wavelength); --peaks the reflections; with --cif the phase matches
//   and the refined cell of each matched phase
#include "core/rietveld.h"
#include "core/clinumber.h"
#include "core/peaks.h"
#include "core/phase.h"
#include "core/report.h"
#include "core/demo.h"
#include "gui/remoteclient.h"

#include <QCoreApplication>
#include <QRegularExpression>
#include <QDir>
#include <QElapsedTimer>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QLocalSocket>
#include <QSet>
#include <cstdio>

// --remote COMMAND [arguments]: to the window that is open; its answer as JSON. 0 done, 1 refused, 2 no window (gui/remoteclient.h)

int main(int argc, char **argv) {
    QCoreApplication app(argc, argv);
    if (app.arguments().value(1) == QLatin1String("--remote")) return xrdRemote(app.arguments().mid(2));
    if (app.arguments().size() < 2) {
        std::printf("librexrd-cli --report [--library] [--cif FILE]... [--inst FWHM] SCAN...   phases, cells, sizes, what to do (FWHM: instrument peak width, degrees 2theta)\n"
                    "librexrd-cli --json [--library] [--cif FILE]... SCAN...                    wt%% of the phases, at.%% of the elements, what XRD does not see\n"
                    "librexrd-cli --series [--library] [--cif FILE]... [--csv|--json] SCAN...  one row per scan: amounts, cells, unexplained share, what is new against the first\n"
                    "  --limits NAME,NAME...: with --report or --json, an answer for each of these phases: amount, or \"not found, < x wt%%\"\n"
                    "librexrd-cli --rietveld [--json] [--library] [--cif FILE]... [--mono 2THETA] [--texture] [--grain UM] [--cell-range PCT] SCAN...  Rietveld refinement of the phases found (or of all phases given with --cif): amounts, cells, fit\n"
                    "  --cell-range PCT: how far a refined cell may move from the structure file (lengths ± PCT %, angles ± PCT°; default 1.5, at most 3), with --rietveld\n"
                    "  --grain UM: grain diameter for the microabsorption correction of the amounts (Brindley; default 5, 0: off), with --rietveld\n"
                    "librexrd-cli --peaks SCAN...                                              positions, d, widths of the peaks\n"
                    "librexrd-cli --report --library --example                                 the calculated example\n"
                    "  --variable-slit: the scans were made with a variable (automatic) slit and the files do not say so\n"
                    "  --monochromator fitted|none|file: a monochromator (graphite) in the amounts, also --rietveld; default: as the file says (--mono 2THETA: another crystal, for --rietveld)\n"
                    "librexrd-cli --remote COMMAND [arguments]                                 drives the open window; --remote help lists the commands\n"
                    "  numbers (--inst, --grain, --cell-range, --mono): a point or one comma as the decimal sign (0.05 or 0,05); anything else stops\n");
        return 1;
    }
    int bad = 0;
    bool peaks = qEnvironmentVariableIsSet("LIBREXRD_PEAKS"), report = false, json = false, variable = false, series = false, csv = false;
    QVector<xrd::Result> forJson;
    xrd::Options opt;
    bool rietveld = false, library = false, monoGiven = false;
    xrd::RietveldOptions ropt;
    QVector<xrd::Phase> phases;
    QStringList scans;
    const QStringList a = app.arguments().mid(1);
    // All options are read and checked first, before any file is opened or anything printed: an option that takes a
    // value and has none (at the end, or followed by another option), a number option given twice, a value that is
    // not a number or out of range stops the command here with exit 2.
    // an option name is "--" followed by a letter ("-1" is a value)
    auto isOpt = [](const QString &w) { return w.size() > 2 && w.startsWith(QLatin1String("--")) && w[2].isLetter(); };
    auto valueOf = [&a, &isOpt](int *i, QString *out) {   // the value after option a[*i]; missing if the next word is an option
        if (*i + 1 >= a.size() || isOpt(a[*i + 1])) {
            std::fprintf(stderr, "%s: the value is missing\n", qPrintable(a[*i]));
            return false;
        }
        if (a[*i + 1].trimmed().isEmpty()) {
            std::fprintf(stderr, "%s: the value is empty\n", qPrintable(a[*i]));
            return false;
        }
        *out = a[++*i];
        return true;
    };
    QSet<QString> seen;   // number options and --monochromator: once only
    auto number = [&](int *i, double lo, double hi, double *out) {
        const QString name = a[*i];
        QString text, why;
        if (seen.contains(name)) {
            std::fprintf(stderr, "%s: given twice\n", qPrintable(name));
            return false;
        }
        seen << name;
        if (!valueOf(i, &text)) return false;
        if (clinum::number(name, text, out, &why, lo, hi)) return true;
        std::fprintf(stderr, "%s\n", qPrintable(why));
        return false;
    };
    static const QStringList numberOptions{QStringLiteral("--grain"), QStringLiteral("--cell-range"), QStringLiteral("--mono"), QStringLiteral("--inst")};
    QStringList sources;   // "--library" or a CIF path, in the order given; read after all options are checked
    for (int i = 0; i < a.size(); ++i) {
        if (numberOptions.contains(a[i])) {
            const QString name = a[i];
            double v = 0;
            if (name == QLatin1String("--grain")) {   // µm; 0: no correction
                if (!number(&i, 0, 1000, &v)) return 2;
                xrd::setGrainSize(v);
            } else if (name == QLatin1String("--cell-range")) {   // % and degrees, at most 3
                if (!number(&i, 0.01, 3, &v)) return 2;
                ropt.cellRange = v;
            } else if (name == QLatin1String("--mono")) {   // 2θ of the monochromator crystal; 0: none
                if (!number(&i, 0, 180, &v)) return 2;
                ropt.monochromator = v, monoGiven = true;
            } else {   // ° 2θ, the instrument's own peak width
                if (!number(&i, 0, 10, &v)) return 2;
                opt.instFwhm = v;
            }
        }
        else if (a[i] == QLatin1String("--peaks")) peaks = true;
        else if (a[i] == QLatin1String("--report")) report = true;
        else if (a[i] == QLatin1String("--json")) json = true;
        else if (a[i] == QLatin1String("--series")) series = true;
        else if (a[i] == QLatin1String("--rietveld")) rietveld = true;
        else if (a[i] == QLatin1String("--texture")) ropt.texture = true;
        else if (a[i] == QLatin1String("--monochromator")) {
            QString v;
            if (seen.contains(a[i])) return std::fprintf(stderr, "--monochromator: given twice\n"), 2;
            seen << a[i];
            if (!valueOf(&i, &v)) return 2;
            if (v == QLatin1String("fitted")) opt.mono = xrd::Options::MonoOn;
            else if (v == QLatin1String("none")) opt.mono = xrd::Options::MonoOff;
            else if (v == QLatin1String("file")) opt.mono = xrd::Options::MonoAsFile;
            else return std::fprintf(stderr, "--monochromator: fitted, none or file, not %s\n", qPrintable(v)), 2;
        }
        else if (a[i] == QLatin1String("--csv")) csv = true;
        else if (a[i] == QLatin1String("--limits")) {   // a list: given twice, both lists count
            QString v;
            if (!valueOf(&i, &v)) return 2;
            int named = 0;   // names separated by commas or semicolons
            for (const QString &n : v.split(QRegularExpression(QStringLiteral("[,;]")), Qt::SkipEmptyParts))
                if (!n.trimmed().isEmpty()) opt.ask << n.trimmed(), ++named;
            if (named == 0) return std::fprintf(stderr, "--limits: no phase named in \"%s\"\n", qPrintable(v)), 2;
        }
        else if (a[i] == QLatin1String("--variable-slit")) variable = true;
        else if (a[i] == QLatin1String("--library")) sources << a[i];
        else if (a[i] == QLatin1String("--example")) scans << QStringLiteral(":example");
        else if (a[i] == QLatin1String("--cif")) {   // a list: every file given is read
            QString v;
            if (!valueOf(&i, &v)) return 2;
            sources << v;
        } else if (isOpt(a[i])) {
            return std::fprintf(stderr, "%s: not an option of librexrd-cli\n", qPrintable(a[i])), 2;
        } else scans << a[i];
    }
    // options that belong to one mode only
    for (const char *o : {"--cell-range", "--mono", "--texture"})
        if (!rietveld && a.contains(QLatin1String(o))) return std::fprintf(stderr, "%s: only with --rietveld\n", o), 2;
    if (csv && !series) return std::fprintf(stderr, "--csv: only with --series\n"), 2;
    for (const QString &src : sources) {
        if (src == QLatin1String("--library")) { if (!library) phases += xrd::builtInPhases(); library = true; }   // given twice: loaded once
        else {
            QString e;
            if (!xrd::readCif(src, &phases, &e)) std::fprintf(stderr, "%s: %s\n", qPrintable(src), qPrintable(e)), ++bad;
        }
    }
    if (!opt.ask.isEmpty() && !json && !series) report = true;
    if (report && !json && !series) std::fputs(xrd::reportHead(opt).toUtf8().constData(), stdout);
    // refinement: phases named with --cif (and no --library) are all refined; otherwise the search picks from the library.
    // Decided once, here, so that every scan is treated the same.
    xrd::dropBuiltInRepeats(&phases);   // a CIF given that repeats a built-in phase: listed once, as the file given
    const bool givenCifs = rietveld && !phases.isEmpty() && !library;
    if (rietveld && phases.isEmpty()) phases = xrd::builtInPhases();
    QVector<xrd::Rietveld> rietResults;
    QStringList rietScans;
    for (const QString &p : scans) {
        xrd::Scan s;
        QString e;
        if (p == QLatin1String(":example")) {   // the calculated example, against the built-in library
            s = xrd::demoScan();
            if (phases.isEmpty()) phases = xrd::builtInPhases();
        } else if (!xrd::readScan(p, &s, &e)) {
            std::fprintf(json || series ? stderr : stdout, "%s\tnot read: %s\n", p.toUtf8().constData(), e.toUtf8().constData());
            ++bad;
            continue;
        }
        if (variable) s.slit = xrd::Scan::SlitVariable;
        if (rietveld) {   // the phases found (present), each with the cell its lines gave, refined over the whole scan
            const bool given = givenCifs;
            const xrd::Pattern pt = xrd::analyse(s);
            QVector<xrd::Phase> found = given ? phases : QVector<xrd::Phase>();
            double zero = 0;
            QStringList foil;
            QVector<xrd::Phase> reference;
            if (!given) for (const xrd::Match &m : xrd::matchPhases(pt, phases))
                if (m.verdict == xrd::Match::Present && m.twinOf.isEmpty() && m.phase >= 0) {
                    found << (validCell(m.cell) ? m.cell : phases[m.phase]), reference << phases[m.phase], zero = m.shift;
                    if (m.texFamily == 4) foil << found.last().name;
                }
            xrd::RietveldOptions o = ropt;
            o.zero = zero, o.foil = foil, o.reference = reference;
            if (monoGiven) o.monochromatorNote = std::isfinite(o.monochromator) && o.monochromator > 0 ? QStringLiteral("Monochromator at 2θm = %1°, given with --mono.").arg(o.monochromator, 0, 'f', 1) : QStringLiteral("No monochromator (--mono 0).");
            else o.monochromator = xrd::monochromatorUsed(opt, s, pt.l1, &o.monochromatorNote);   // as the amounts from peak areas
            xrd::Rietveld r = xrd::refineRietveld(pt, found, o);
            if (!given) xrd::rietveldMissing(&r, pt, phases, o.monochromator);   // a phase the search missed, seen in the difference
            if (json) rietResults << r, rietScans << (s.name.isEmpty() ? p : s.name);
            else std::printf("%s\n%s", qPrintable(p), xrd::rietveldText(r).toUtf8().constData());
            if (!r.ok) ++bad;
            continue;
        }
        if (json || series) {
            forJson << xrd::analyseScan(s, phases, opt);
            continue;
        }
        if (report) {
            std::fputs(xrd::reportText({xrd::analyseScan(s, phases, opt)}, opt).toUtf8().constData(), stdout);
            continue;
        }
        double mx = 0;
        for (double c : s.counts) mx = std::max(mx, c);
        std::printf("%s\t%s\t%d pts\t%.4f-%.4f step %.5f\tλ1 %.5f λ2 %.5f ratio %.3f\tt %.3g\tmax %.0f\t%s\n", p.toUtf8().constData(), s.format.toUtf8().constData(),
                    int(s.tth.size()), s.tth.first(), s.tth.last(), s.step(), s.lambda1, s.lambda2, s.ratio, s.timePerStep, mx,
                    s.notes.join("; ").toUtf8().constData());
        if (!peaks && phases.isEmpty()) continue;
        const xrd::Pattern pt = xrd::analyse(s);
        for (const auto &b : xrd::basalSeries(pt)) {
            QStringList o;
            for (int l : b.orders) o << QString::number(l);
            std::printf("  layer series d001 %.3f ± %.3f Å  orders %s  CV %.2f %%  χ²ν %.1f  %s\n", b.d001, b.sigma, qPrintable(o.join(',')), b.cv, b.chi2,
                        b.rational ? "rational" : "not rational (mixed layers, or a line that does not belong)");
        }
        if (peaks) {
            for (const auto &k : pt.broad) std::printf("  broad %8.2f fwhm %.1f snr %.0f\n", k.tth, k.fwhm, k.snr);
            for (const auto &k : pt.peaks) {
                const auto sz = xrd::scherrer(k, pt.l1, opt.instFwhm);
                std::printf("  %8.3f ±%.3f  d %7.4f  h %8.0f  fwhm %.3f  η %.2f  snr %6.1f  %s  Scherrer size %.1f nm (%s)%s\n", k.tth, k.sigmaTth, k.d, k.height, k.fwhm, k.eta, k.snr,
                            k.fitted ? "fit" : "---", sz.nm, qPrintable(xrd::scherrerBasis()), sz.lowerLimit ? " (lower limit: instrument peak width not given)" : "");
            }
        }
        const auto ms = xrd::matchPhases(pt, phases);
        for (const auto &m : ms) {
            const xrd::Phase &ph = phases[m.phase];
            std::printf("  %-8s %-24s %-12s score %.2f  chance %.1e  %s  shift %+.2f°", m.verdict == xrd::Match::Present ? "PRESENT" : m.verdict == xrd::Match::Possible ? "possible" : "absent",
                        qPrintable(ph.name), qPrintable(ph.system), m.score, m.chance, qPrintable(m.why), m.shift);
            if (m.verdict != xrd::Match::Absent) {
                QSet<int> others;   // peaks another phase's lines fall on: not used for this cell (as in the report)
                for (const auto &o2 : ms)
                    if (&o2 != &m && o2.verdict != xrd::Match::Absent && o2.twinOf.isEmpty())
                        for (int i = 0; i < o2.refl.size(); ++i) if (o2.peakOf.value(i, -1) >= 0 && o2.refl[i].intensity >= 2) others << o2.peakOf[i];
                const auto f = xrd::refineSampleCell(pt, m.cell, m, others);
                if (f.ok) std::printf("  a %.5f(%.0f) b %.5f c %.5f  V %.2f  zero shift %+.3f°  lines used %d  misfit rms %.4f° 2θ", f.a, 1e5 * f.sa, f.b, f.c, f.volume, f.zero, f.used, f.rms);
                else std::printf("  cell: %s", qPrintable(f.why));
            }
            std::printf("\n");
            if (qEnvironmentVariableIsSet("LIBREXRD_LINES") && m.verdict != xrd::Match::Absent)
                for (int i = 0; i < m.refl.size(); ++i)
                    if (m.refl[i].intensity >= 2)
                        std::printf("      %d%d%d %7.3f I %5.1f -> %s\n", m.refl[i].h, m.refl[i].k, m.refl[i].l, m.refl[i].tth + m.shift, m.refl[i].intensity,
                                    m.peakOf[i] >= 0 ? qPrintable(QString::number(pt.peaks[m.peakOf[i]].tth, 'f', 3)) : "-");
        }
        if (!phases.isEmpty()) {
            QStringList u;
            for (int k : xrd::unexplainedPeaks(pt, ms)) u << QString::number(pt.peaks[k].tth, 'f', 2);
            if (!u.isEmpty()) std::printf("  peaks no phase explains (° 2θ): %s\n", qPrintable(u.join(QStringLiteral(", "))));
            QStringList x;
            for (int k : xrd::strongerThanPredicted(pt, ms)) x << QString::number(pt.peaks[k].tth, 'f', 2);
            if (!x.isEmpty()) std::printf("  peaks stronger than their phase predicts (° 2θ): %s\n", qPrintable(x.join(QStringLiteral(", "))));
        }
    }
    if (series && !json) std::fputs(xrd::seriesTable(forJson, csv).toUtf8().constData(), stdout);
    if (json && !rietveld) std::fputs(xrd::amountsJson(forJson).constData(), stdout);
    if (json && rietveld) std::fputs((rietResults.size() == 1 && scans.size() == 1 ? xrd::rietveldJson(rietResults[0]) : xrd::rietveldJson(rietResults, rietScans)).toUtf8().constData(), stdout);
    return bad ? 1 : 0;
}
