#include "core/report.h"

#include <QJsonArray>
#include <QJsonDocument>

#include <QMap>
#include <QSet>
#include <algorithm>

namespace xrd {
namespace {
constexpr double kPi = 3.14159265358979323846, kDeg = kPi / 180;
QString f(double v, int d) { return QString::asprintf("%.*f", d, v); }
void add(QVector<Finding> &out, Finding::Level l, const QString &where, const QString &what, const QString &todo) { out.push_back({l, where, what, todo}); }
bool sameStructure(const Phase &p, const Phase &q) {   // same symmetry and nearly the same cell (another composition)
    auto near = [](double x, double y) { return std::abs(x - y) < 0.025 * y; };
    return p.system == q.system && !p.ops.isEmpty() && p.ops.size() == q.ops.size() && p.atoms.size() > 1 && q.atoms.size() > 1
        && near(p.a, q.a) && near(p.b, q.b) && near(p.c, q.c);
}
}  // namespace

QString Finding::place() const {
    static const QMap<QString, QString> words{{QStringLiteral("assigned"), QStringLiteral("Peak intensity explained")}, {QStringLiteral("positions"), QStringLiteral("Line positions")},
        {QStringLiteral("sizes"), QStringLiteral("Crystallite sizes")}, {QStringLiteral("intensities"), QStringLiteral("Line intensities")},
        {QStringLiteral("phases"), QStringLiteral("Phases")}, {QStringLiteral("file"), QStringLiteral("Scan file")}};
    return words.value(where, where);
}

QString Result::answer() const {
    const QString v = verdict();
    if (v == QLatin1String("Not reportable")) return QStringLiteral("No result from this scan");
    if (!named) return QStringLiteral("Peaks found: %1; no references compared").arg(pt.peaks.size());
    if (v == QLatin1String("Phases not identified")) return QStringLiteral("None of the references was found");
    if (!std::isfinite(assigned)) return v;
    const QString share = assigned >= 0.995 && assigned < 1 ? QStringLiteral("over 99") : f(100 * assigned, 0);
    if (assigned < 0.5) return QStringLiteral("Phases found explain only %1 % of the peak intensity").arg(share);
    return QStringLiteral("Phases found explain %1 % of the peak intensity").arg(share)
         + (v == QLatin1String("Usable") ? QString() : QStringLiteral("; read the warnings"));
}

QString Result::verdict() const {
    bool warn = false;
    for (const Finding &x : findings) {
        if (x.level == Finding::Stop) return QStringLiteral("Not reportable");
        warn |= x.level == Finding::Warning;
    }
    if (named) {   // what the scan is asked first: which phases
        const bool any = std::any_of(matches.cbegin(), matches.cend(), [](const Match &m) { return m.verdict == Match::Present; });
        if (!any) return QStringLiteral("Phases not identified");
        if (assigned < 0.5) return QStringLiteral("Phases identified in part");
    }
    return warn ? QStringLiteral("Usable, with care") : QStringLiteral("Usable");
}

namespace {
// a phase found: why some of its lines are not seen, and which lines are clearly stronger or weaker than in a powder
void explainPhase(const Pattern &pt, const Match &m, const QString &name, QVector<Finding> &F, const QSet<int> &others) {   // others: peaks other phases found share
    auto hklOf = [](const Reflection &r) {   // "104"; with an index of 10 or more, spaced: "1 0 10"
        const bool wide = std::abs(r.h) > 9 || std::abs(r.k) > 9 || std::abs(r.l) > 9;
        return wide ? QStringLiteral("%1 %2 %3").arg(r.h).arg(r.k).arg(r.l) : QStringLiteral("%1%2%3").arg(r.h).arg(r.k).arg(r.l);
    };
    auto label = [&](const Reflection &r) {   // unindexed card lines by their position
        return r.h == 0 && r.k == 0 && r.l == 0 ? QStringLiteral("%1°").arg(f(r.tth + m.shift, 2)) : hklOf(r);
    };
    auto addF = [&](const QString &what, const QString &todo) { F.append(Finding{Finding::Note, name, what, todo}); };
    QStringList missing;
    double weakest = 0;   // the strongest of the lines not seen, % of the phase's strongest
    int basalFound = 0, otherFound = 0, otherMissing = 0;
    QMap<int, double> calc;
    QMap<int, QString> hklAt;
    // lines as the matching counts them: reflections within 0.12° merge into one line, their intensities summed
    QVector<int> order;
    for (int i = 0; i < m.refl.size(); ++i) order << i;
    std::sort(order.begin(), order.end(), [&](int a, int b) { return m.refl[a].tth < m.refl[b].tth; });
    for (int g = 0; g < order.size();) {
        int e = g + 1;
        while (e < order.size() && m.refl[order[e]].tth - m.refl[order[e - 1]].tth < 0.12) ++e;
        double I = 0;
        bool basal = true, seen = false;
        QStringList names;
        for (int q = g; q < e; ++q) {
            const Reflection &r = m.refl[order[q]];
            I += r.intensity;
            basal = basal && r.h == 0 && r.k == 0 && r.l != 0;
            seen = seen || m.peakOf.value(order[q], -1) >= 0;
            bool sameD = false;   // symmetry-equivalent entries (100 and 010): one name
            for (int z = g; z < q; ++z) sameD = sameD || std::abs(m.refl[order[z]].d - r.d) < 1e-4 * r.d;
            if (r.intensity >= 0.5 && !sameD && !names.contains(label(r))) names << label(r);
        }
        if (I >= 2 && !names.isEmpty()) {
            if (!seen) {
                missing << names.join(QStringLiteral("+"));
                weakest = std::max(weakest, I);
                if (!basal) ++otherMissing;
            } else {
                (basal ? basalFound : otherFound)++;
                for (int q = g; q < e; ++q) {
                    const int k = m.peakOf.value(order[q], -1);
                    if (k < 0) continue;
                    calc[k] += m.refl[order[q]].intensity;
                    const QString n = label(m.refl[order[q]]);
                    if (!hklAt.value(k).split(QLatin1Char('+')).contains(n)) hklAt[k] = hklAt.contains(k) ? hklAt[k] + QStringLiteral("+") + n : n;
                }
            }
        }
        g = e;
    }
    const int notSeen = int(missing.size());
    const bool layered = m.cell.system == QLatin1String("hexagonal") || m.cell.system == QLatin1String("tetragonal")
        || m.cell.system == QLatin1String("monoclinic");
    if (notSeen > 0 && layered && basalFound >= 2 && otherFound <= 1 && otherMissing >= 2)
        addF(QStringLiteral("Mostly its 00l lines are seen (%1 of %2 lines seen; not seen: %3). This fits crystals lying flat in the sample "
                            "(flakes or plates), which strengthens the 00l lines and weakens the others, as is usual for "
                            "layered materials in a film or a pressed sample.").arg(m.found).arg(m.lines).arg(missing.mid(0, 6).join(QStringLiteral(", ")) + (missing.size() > 6 ? QStringLiteral(", …") : QString())),
             QStringLiteral("Nothing to do for a film or a sheet. For a powder, grind finer and side-load to see the other lines."));
    else if (notSeen > 0 && weakest <= 15)
        addF(QStringLiteral("%1 of its %2 lines not seen (%3): all weak (at most %4 % of its strongest line), probably too weak to show.")
                 .arg(notSeen).arg(m.lines).arg(missing.mid(0, 6).join(QStringLiteral(", ")) + (missing.size() > 6 ? QStringLiteral(", …") : QString())).arg(weakest, 0, 'f', 0),
             QStringLiteral("Nothing to do; a longer scan may show them."));
    // intensities: each line against the phase's own scale (median observed/calculated); over 2× off is named
    QVector<double> ratio;
    for (auto it = calc.cbegin(); it != calc.cend(); ++it)
        if (pt.peaks[it.key()].area > 0 && !m.texPeaks.contains(it.key()) && !others.contains(it.key())) ratio << pt.peaks[it.key()].area / it.value();
    if (ratio.size() < 3) return;
    std::sort(ratio.begin(), ratio.end());
    const double scale = ratio.size() % 2 ? ratio[ratio.size() / 2] : (ratio[ratio.size() / 2 - 1] + ratio[ratio.size() / 2]) / 2;
    QStringList off;
    for (auto it = calc.cbegin(); it != calc.cend(); ++it) {
        if (m.texPeaks.contains(it.key()) || others.contains(it.key()) || !(pt.peaks[it.key()].area > 0)) continue;
        const double x = pt.peaks[it.key()].area / it.value() / scale;
        if (x >= 2 || x <= 0.5)
            off << QStringLiteral("%1 %2× %3").arg(hklAt[it.key()], std::max(x, 1 / x) > 20 ? QStringLiteral("over 20") : f(std::max(x, 1 / x), 1))
                       .arg(x >= 1 ? QStringLiteral("stronger") : QStringLiteral("weaker"));
    }
    if (!off.isEmpty())
        addF(QStringLiteral("Line intensities differ from a powder: %1. Usual causes: preferred orientation (a foil, flat crystals) or "
                            "another phase on that line.").arg(off.join(QStringLiteral(", "))),
             QStringLiteral("Fine for identifying the phase; do not quantify from these intensities."));
}
}  // namespace

double monochromatorUsed(const Options &o, const Scan &scan, double lambda, QString *why) {
    const bool on = o.mono == Options::MonoOn || (o.mono == Options::MonoAsFile && scan.mono == Scan::MonoFitted);
    const double m = on ? graphiteMonochromator(lambda) : NAN;
    if (why) {
        const QString ref = QStringLiteral("a graphite crystal, 2θm = %1°").arg(m, 0, 'f', 1);
        *why = on && std::isfinite(m) ? (o.mono == Options::MonoOn ? QStringLiteral("Monochromator set by hand: calculated intensities with its polarisation (%1).").arg(ref)
                                                                   : QStringLiteral("Monochromator fitted, as the file says: calculated intensities with its polarisation (%1).").arg(ref))
             : o.mono == Options::MonoOff ? (scan.mono == Scan::MonoFitted ? QStringLiteral("No monochromator, set by hand (the file says one is fitted).") : QStringLiteral("No monochromator, set by hand."))
             : o.mono == Options::MonoAsFile && scan.mono == Scan::MonoNotStated ? QStringLiteral("The file does not say whether a monochromator was fitted: calculated without one.")
             : QString();
    }
    return m;
}

Result analyseScan(const Scan &scan, const QVector<Phase> &refs, const Options &o) {
    Result r;
    PeakOptions po;
    po.minSnr = o.minSnr;
    r.pt = analyse(scan, po);
    const Pattern &pt = r.pt;
    auto &F = r.findings;
    for (const QString &n : pt.notes)
        if (n.startsWith(QLatin1String("Cu"))) add(F, Finding::Warning, QStringLiteral("wavelength"), QStringLiteral("The file gives no wavelength: Cu Kα assumed."), QStringLiteral("Check the anode; d-spacings and cells scale with λ."));
        else if (n.startsWith(QLatin1String("too few"))) add(F, Finding::Stop, QStringLiteral("scan"), QStringLiteral("Too few points for an analysis."), QStringLiteral("Open the full scan."));
        else if (n.startsWith(QLatin1String("step too fine"))) add(F, Finding::Stop, QStringLiteral("scan"), QStringLiteral("The step is too fine for this range to analyse here."), QStringLiteral("Rebin the scan (fewer points) and open it again."));
    for (const QString &n : pt.scan.notes) if (!n.startsWith(QLatin1String("no wavelength")))   // (that has its own warning)
        // what the reader found in the file (a refinement export, points left out)
        add(F, Finding::Note, QStringLiteral("file"), n.endsWith(QLatin1Char('.')) ? n : n + QLatin1Char('.'), n.startsWith(QLatin1String("from a refinement")) ? QStringLiteral("Analyse the scan as measured if you have it.") : QStringLiteral("Check that nothing you need is missing.")), F.last().answer = true;
    if (pt.scan.converted()) {
        add(F, Finding::Note, QStringLiteral("slit"), QStringLiteral("Variable divergence slit%1: intensities divided by sin θ, as with a fixed slit.")
                .arg(pt.scan.illuminated > 0 ? QStringLiteral(" (%1 mm illuminated)").arg(pt.scan.illuminated) : QString()),
            QStringLiteral("Below 2θ of about 5°, or if the sample is shorter than the illuminated length, do not rely on intensities."));
        F.last().answer = true;
    }
    if (pt.scan.tth.size() < 20 || pt.bg.isEmpty()) return r;   // not analysed (the reason is above)
    if (pt.peaks.isEmpty()) {
        add(F, Finding::Stop, QStringLiteral("peaks"), QStringLiteral("No reflections above the counting noise."),
            QStringLiteral("Count longer or use more sample; an amorphous sample gives only broad humps."));
    }
    double topSnr = 0, medFwhm = 0;
    QVector<double> w;
    for (const Peak &p : pt.peaks) topSnr = std::max(topSnr, p.snr), w << p.fwhm;
    if (!w.isEmpty()) {
        std::sort(w.begin(), w.end());
        medFwhm = w[w.size() / 2];
    }
    if (!pt.peaks.isEmpty() && topSnr < 20)
        add(F, Finding::Warning, QStringLiteral("counts"), QStringLiteral("Weak pattern: the strongest peak stands %1σ above the background.").arg(f(topSnr, 0)),
            QStringLiteral("Count longer or use more sample; weak lines and sizes are uncertain."));
    const double step = std::abs(pt.scan.step());
    if (medFwhm > 0 && step > medFwhm / 4)
        add(F, Finding::Warning, QStringLiteral("step"), QStringLiteral("Step %1° is coarse for peaks %2° wide.").arg(f(step, 3), f(medFwhm, 3)),
            QStringLiteral("Use a step of a fifth of the peak width or less for widths and sizes."));
    for (const Peak &h : pt.broad)
        add(F, Finding::Note, QStringLiteral("%1°").arg(f(h.tth, 1)), QStringLiteral("Broad hump at 2θ ≈ %1° (%2° wide): amorphous or poorly ordered material, or the holder.").arg(f(h.tth, 1), f(h.fwhm, 0)),
            QStringLiteral("Compare with a scan of the empty holder."));
    int unfitted = 0;
    for (const Peak &p : pt.peaks) unfitted += !p.fitted;
    if (unfitted)
        add(F, Finding::Note, QStringLiteral("peaks"), QStringLiteral("%1 peak(s) could not be fitted; their positions are from the search only.").arg(unfitted),
            QStringLiteral("Treat their widths and sizes as rough."));

    QSet<int> ofSecond;   // peaks on the lines of a second cell
    // phases
    r.matches = matchPhases(pt, refs);
    {   // when most peaks belong to no phase found, a few lines of any phase fit by luck
        QSet<int> known;
        for (const Match &m : r.matches) if (m.verdict == Match::Present) for (int k : m.explains) known << k;
        const int n = int(pt.peaks.size());
        if (n >= 15 && n - known.size() > 0.7 * n)
            for (Match &m : r.matches)
                if (m.verdict == Match::Present && m.found < 8 && (m.found < 0.8 * m.lines || m.lines < 4)) {   // eight lines and more are no luck
                    m.verdict = Match::Possible;
                    m.why += QStringLiteral("; most peaks of this scan belong to something not among the references, so these lines may fit by chance");
                    if (refs[m.phase].airSensitive) m.verdict = Match::Absent, m.why += QStringLiteral("; not named on weak evidence, because it does not last in air");
                }
    }
    const auto dropByChance = [&] {
        for (Match &m : r.matches)   // strong lines missing, and the rest expected by chance with this many references tried: not worth naming
            if (m.verdict == Match::Possible && m.twinOf.isEmpty() && m.found < 8 && !m.missingStrong.isEmpty() && m.chance * r.matches.size() >= 0.5)
                m.verdict = Match::Absent, m.why += QStringLiteral("; easily met by chance among %1 references").arg(r.matches.size());
    };
    dropByChance();
    for (Match &m : r.matches) {   // hidden only by phases that are not named after all: no longer hidden
        const auto named = [&](const QString &o) { return std::any_of(r.matches.cbegin(), r.matches.cend(), [&](const Match &c) { return c.cell.name == o && c.verdict != Match::Absent; }); };
        if (m.twinOf.isEmpty() || std::any_of(m.twins.cbegin(), m.twins.cend(), named)) continue;
        m.why = m.why.section(QStringLiteral("; its lines are accounted for by"), 0, 0);
        m.twins.clear(), m.twinOf.clear();
    }
    dropByChance();   // what is no longer hidden is judged like the others
    std::stable_sort(r.matches.begin(), r.matches.end(), [](const Match &x, const Match &y) { return int(x.verdict) > int(y.verdict); });
    for (const Match &m : r.matches) {
        QSet<int> others;   // peaks that a line of another phase found also falls on: not used for this cell or its sizes
        for (const Match &o2 : r.matches)
            if (&o2 != &m && o2.verdict != Match::Absent && o2.twinOf.isEmpty())
                for (int i = 0; i < o2.refl.size(); ++i) if (o2.peakOf.value(i, -1) >= 0 && o2.refl[i].intensity >= 2) others << o2.peakOf[i];
        r.cells << (m.verdict != Match::Absent ? refineSampleCell(pt, m.cell, m, others) : CellFit());
        CellFit &cf = r.cells.last();
        if (cf.ok && m.verdict == Match::Possible && (cf.sa > 0.005 * cf.a || cf.sb > 0.005 * cf.b || cf.sc > 0.005 * cf.c))
            cf.ok = false, cf.why = QStringLiteral("the lines found do not fix the cell (error above 0.5 %)");   // numbers that mean nothing
        PhaseSize s;
        if (m.verdict != Match::Absent) {   // sizes from the phase's own lines: matched, not shared, fitted, one spacing per peak
            QMap<int, QVector<double>> per;   // peak -> d of its matched reflections (same-d entries are one line)
            for (int i = 0; i < m.refl.size(); ++i) if (m.peakOf.value(i, -1) >= 0 && m.refl[i].intensity >= 2) per[m.peakOf[i]] << m.refl[i].d;
            QVector<double> sz, X, Y;
            bool lower = true;
            for (auto it = per.cbegin(); it != per.cend(); ++it) {
                const Peak &p = pt.peaks[it.key()];
                const auto [dlo, dhi] = std::minmax_element(it.value().cbegin(), it.value().cend());
                if (*dhi - *dlo > 1e-4 * *dlo || others.contains(it.key()) || !p.fitted) continue;
                const Size z = scherrer(p, pt.l1, o.instFwhm, o.K);
                if (std::isfinite(z.nm)) sz << z.nm, lower = z.lowerLimit;
                const double b = sampleBreadth(p, o.instFwhm);
                if (!std::isfinite(b)) continue;
                const double th = p.tth / 2 * kDeg;
                X << 4 * std::sin(th), Y << b * kDeg * std::cos(th);
            }
            s.lines = sz.size();
            s.lowerLimit = lower;
            if (!sz.isEmpty()) {
                double mean = 0, v = 0;
                for (double x : sz) mean += x;
                mean /= sz.size();
                for (double x : sz) v += (x - mean) * (x - mean);
                s.scherrerNm = mean, s.scherrerSpread = sz.size() > 1 ? std::sqrt(v / (sz.size() - 1)) : NAN;
            }
            // W–H needs the instrument's width removed: its own breadth grows with tan θ and would read as strain
            if (X.size() >= 3 && o.instFwhm > 0) {   // straight line Y = a + b X
                double sx = 0, sy = 0, sxx = 0, sxy = 0, syy = 0;
                const int n = X.size();
                for (int k = 0; k < n; ++k) sx += X[k], sy += Y[k], sxx += X[k] * X[k], sxy += X[k] * Y[k], syy += Y[k] * Y[k];
                const double den = n * sxx - sx * sx;
                if (den > 0) {
                    const double b = (n * sxy - sx * sy) / den, a = (sy - b * sx) / n;
                    const double ss = syy - sy * sy / n, res = ss - b * (sxy - sx * sy / n);
                    // negative strain or intercept has no physical meaning: no W–H result then
                    if (b >= 0 && a > 0) {
                        s.whR2 = ss > 0 ? 1 - res / ss : NAN;
                        s.whStrain = b;
                        s.whNm = o.K * pt.l1 / a / 10;
                    }
                }
            }
        }
        r.sizes << s;
    }
    for (int i = 0; i < r.matches.size(); ++i) {   // doubled or asymmetric lines: a second cell of the same structure
        if (r.matches[i].verdict != Match::Present || r.matches[i].explained < 0.2) continue;
        const SecondCell c = secondCell(pt, r.matches, i);
        if (c.state == SecondCell::None) continue;
        r.seconds << c;
        Match &m = r.matches[i];
        if (c.state == SecondCell::Found) {   // the peaks on its lines are explained
            Phase q = m.cell;
            q.a = c.cell[0], q.b = c.cell[1], q.c = c.cell[2];
            for (const Reflection &l : powderPattern(q, pt.l1, pt.scan.tth.last(), pt.scan.tth.first()))
                for (int k = 0; k < pt.peaks.size() && l.intensity >= 1; ++k)
                    if (std::abs(pt.peaks[k].tth - l.tth - m.shift) < std::max(0.08, 0.4 * pt.peaks[k].fwhm) && !m.explains.contains(k)) m.explains << k, ofSecond << k;
        }
        add(F, Finding::Warning, m.cell.name, c.state == SecondCell::Found
                ? QStringLiteral("A second %1 with another cell (%2) holds %3 of the intensity of both: the same structure, another composition.").arg(m.cell.name, c.cellText(), Amounts::number(100 * c.share, 100 * c.sShare) + QStringLiteral(" %"))
                : QStringLiteral("The lines of %1 are asymmetric or doubled, as from a second %1 with another cell (about %2).").arg(m.cell.name, c.cellText()),
            QStringLiteral("Do not take the sample for one composition; sizes and strain from these lines are too small and too large."));
    }
    {   // a layer series counts only where the phases found do not already account for its lines
        QSet<int> known;
        for (const Match &m : r.matches)
            if (m.verdict == Match::Present) for (int k : m.explains) known << k;
        for (const Basal &b : basalSeries(pt)) {
            int own = 0;
            for (int k : b.peaks) own += !known.contains(k);
            // orders that do not agree with one spacing are met by chance in any pattern with many lines (the tolerance is
            // wide): such a series is shown only when it holds most of the peaks the phases leave over
            if (2 * own > b.peaks.size() && (b.rational || own > 0.6 * (pt.peaks.size() - known.size()))) r.basal << b;
        }
    }
    r.unexplained = unexplainedPeaks(pt, r.matches);
    const QVector<int> beforeTube = r.unexplained;
    r.stronger = strongerThanPredicted(pt, r.matches);
    for (int k : ofSecond) r.unexplained.removeAll(k), r.stronger.removeAll(k);

    // unexplained peaks that are other lines of the tube: Cu Kβ (1.39222 Å) or W Lα1 (1.47642 Å). Such a line comes
    // with every strong peak, so it is claimed only when at least two of the five strongest peaks show it (≤ 30 % as high)
    QVector<int> &left = r.unexplained;   // tube lines are taken off the unexplained peaks
    if (std::abs(pt.l1 - 1.540598) < 1e-3) {
        QVector<int> strongest;
        for (int k = 0; k < pt.peaks.size(); ++k) strongest << k;
        std::sort(strongest.begin(), strongest.end(), [&](int a, int b) { return pt.peaks[a].height > pt.peaks[b].height; });
        strongest.resize(std::min(5, int(strongest.size())));
        for (const auto &[lam, name] : {std::pair{1.39222, "Cu Kβ"}, std::pair{1.47642, "W Lα"}}) {
            QMap<int, int> companion;   // peak index -> its parent
            for (int q : strongest) {
                const double t = twoTheta(pt.peaks[q].d, lam);
                for (int k = 0; k < pt.peaks.size() && std::isfinite(t); ++k)
                    if (std::abs(pt.peaks[k].tth - t) < 0.1 && pt.peaks[k].height <= 0.3 * pt.peaks[q].height) companion[k] = q;
            }
            if (companion.size() < 2) continue;
            for (auto it = companion.cbegin(); it != companion.cend(); ++it)
                if (left.removeAll(it.key()))
                    r.kbeta << QStringLiteral("%1° is the %2 line of the %3° peak").arg(f(pt.peaks[it.key()].tth, 2), QString::fromUtf8(name), f(pt.peaks[it.value()].tth, 2));
        }
    }
    if (!r.kbeta.isEmpty())
        add(F, Finding::Warning, QStringLiteral("tube lines"), r.kbeta.join(QStringLiteral("; ")) + QLatin1Char('.'),
            QStringLiteral("Check the Kβ filter or monochromator (W lines: an aged tube); these are not phases."));

    if (refs.isEmpty()) {
        add(F, Finding::Note, QStringLiteral("phases"), QStringLiteral("No references: peaks, d-spacings and sizes only."),
            QStringLiteral("Add the expected phases as CIFs (COD, ICSD) or ICDD cards."));
        return r;
    }
    r.named = true;
    int present = 0;
    QStringList notNeeded, offsets;
    // where the calculated lines of the phases found stand closer than 1° the background never comes down between them:
    // a low swelling there says nothing about amorphous material
    for (const Peak &h : pt.broad) {
        const auto at = std::lower_bound(pt.scan.tth.cbegin(), pt.scan.tth.cend(), h.tth) - pt.scan.tth.cbegin();
        double top = 0;   // the highest line there
        for (const Peak &q : pt.peaks) if (std::abs(q.tth - h.tth) < h.fwhm / 2) top = std::max(top, q.height);
        if (h.height > std::max(0.5 * top, 0.7 * pt.bg.value(int(at)))) continue;
        int lines = 0;
        for (const Match &m : r.matches)
            if (m.verdict == Match::Present) for (const Reflection &q : m.refl) lines += q.intensity >= 0.5 && std::abs(q.tth - h.tth) < h.fwhm / 2;
        if (lines > h.fwhm) F.removeIf([&](const Finding &x) { return x.level == Finding::Note && x.where == QStringLiteral("%1°").arg(f(h.tth, 1)) && x.what.startsWith(QLatin1String("Broad hump")); });
    }
    for (int i = 0; i < r.matches.size(); ++i) {
        const Match &m = r.matches[i];
        const QString &name = refs[m.phase].name;
        if (m.verdict == Match::Present) {
            ++present;
            if (refs[m.phase].airSensitive) {
                add(F, Finding::Note, name, QStringLiteral("Does not last in air: right only if the sample was measured without air contact."),
                    QStringLiteral("If it was in air, look for another phase with these lines."));
                F.last().answer = true;
            }
            // an oxide of the element that changes its charge, beside the solid solution: some of it has left the structure
            QString oxide;
            if (std::isfinite(m.x))
                for (const Match &q : r.matches) {
                    const auto e = formulaAtoms(refs[q.phase].formula);
                    if (q.verdict == Match::Present && e.size() == 2 && e.contains(QStringLiteral("Fe")) && e.contains(QStringLiteral("O")) && refs[m.phase].formula.contains(QLatin1String("Fe")))
                        oxide = refs[q.phase].name;
                }
            if (!oxide.isEmpty()) {
                add(F, Finding::Warning, name, QStringLiteral("No %1 content from the cell: %2 stands beside it, so this phase has lost iron.").arg(refs[m.phase].mixElement, oxide),
                    QStringLiteral("The volume is linear in x only with all iron in place. Determine it by chemical analysis."));
                F.last().answer = true;
            } else if (std::isfinite(m.x)) {
                add(F, Finding::Note, name, QStringLiteral("%1 roughly %2 per formula unit (x), from the cell volume %3 Å³.").arg(refs[m.phase].mixElement, f(m.x, 1), f(r.cells.value(i).ok ? r.cells.value(i).volume : m.cell.volume(), 1)),
                    QStringLiteral("An estimate: it assumes that the volume is linear in x between %1 and %2 and that nothing else differs. "
                                   "It does not hold when iron has left the phase, for example as an oxide below the detection limit. "
                                   "Confirm by chemical analysis.").arg(refs[m.phase].endNames.value(0), refs[m.phase].endNames.value(1)));
                F.last().answer = true;
            }
            if (!m.missingStrong.isEmpty())
                add(F, Finding::Note, name, QStringLiteral("Strong line(s) missing: %1.").arg(m.missingStrong.join(QStringLiteral(", "))),
                    QStringLiteral("Preferred orientation (grind finer, side-load) or another phase; do not quantify from intensities."));
            if (!m.orElse.isEmpty())
                add(F, Finding::Warning, name, QStringLiteral("%1 or %2: check first. Their cells are nearly the same, and a displaced sample moves the lines as much as the difference.").arg(name, m.orElse.join(QStringLiteral(" or "))),
                    QStringLiteral("Measure again with the sample height set, up to 120° 2θ or with an internal standard whose lines are elsewhere, or find the elements by another method."));
            if (!m.textured.isEmpty())
                add(F, Finding::Note, name, QStringLiteral("Textured: %1 than in a powder. Consistent with preferred orientation, as a rolled sheet "
                                                           "gives, or with another phase on those lines.").arg(m.textured),
                    QStringLiteral("Expected for rolled metal; if this should be a powder, grind it and side-load. Do not quantify from intensities."));
            {
                QSet<int> others;
                for (const Match &o2 : r.matches)
                    if (&o2 != &m && o2.verdict == Match::Present && o2.twinOf.isEmpty())
                        for (int q = 0; q < o2.refl.size(); ++q) if (o2.peakOf.value(q, -1) >= 0 && o2.refl[q].intensity >= 2) others << o2.peakOf[q];
                explainPhase(pt, m, name, F, others);
            }
        } else if (m.verdict == Match::Possible && !m.twinOf.isEmpty()) {
            notNeeded << name;
            continue;
        } else if (m.verdict == Match::Possible) {
            add(F, Finding::Note, name, QStringLiteral("Possible: %1.").arg(m.why), m.lines <= 2 ? QStringLiteral("Confirm with a wider 2θ range or another technique.")
                                                                                         : QStringLiteral("Confirm with a longer scan, a wider range or another technique."));
        }
        if (m.verdict != Match::Absent && std::abs(m.shift) > 0.1) offsets << QStringLiteral("%1 %2°").arg(name, QString::asprintf("%+.2f", m.shift));
        const PhaseSize &s = r.sizes[i];
        if (m.verdict == Match::Present && std::isfinite(s.scherrerNm) && s.scherrerNm > 100)
            add(F, Finding::Note, name, QStringLiteral("Crystallites above ~100 nm: peak widths no longer measure size."), QStringLiteral("Report the size as > 100 nm."));
    }
    QMap<QString, QStringList> sameKind;
    for (const Match &m : r.matches) {
        if (m.verdict != Match::Possible || m.twinOf.isEmpty() || !m.missingStrong.isEmpty()) continue;   // a strong line missing rules it out
        bool underFound = true;   // every phase it sits under is one found (Present)
        for (const QString &o : m.twins)
            for (const Match &c : r.matches) if (c.cell.name == o && c.verdict != Match::Present) underFound = false;
        for (const Match &c : r.matches)   // the same structure with nearly the same cell: another composition of what was found, not one more phase
            if (underFound && c.verdict == Match::Present && c.twinOf.isEmpty() && m.twins.contains(c.cell.name) && sameStructure(m.cell, c.cell)) {
                sameKind[c.cell.name] << m.cell.name;
                underFound = false;
            }
        if (underFound) r.hidden << QStringLiteral("%1 under %2").arg(m.cell.name, m.twinOf);
    }
    for (auto it = sameKind.cbegin(); it != sameKind.cend(); ++it) {
        add(F, Finding::Note, it.key(),
            QStringLiteral("Same kind of structure, nearly the same cell: %1 has lines at almost the same angles. The cell is a guide, but it also changes with the composition.")
                .arg(it.value().join(QStringLiteral(", "))),
            QStringLiteral("Name the structure from this scan and the composition from an analysis (ICP, EDS) or from what was weighed in."));
        F.last().answer = true;
    }
    if (!r.hidden.isEmpty())
        add(F, Finding::Note, QStringLiteral("phases"),
            QStringLiteral("Could be present, hidden: %1. Their lines fall on the lines of a phase already found, so this scan can neither "
                           "show nor rule them out.").arg(r.hidden.join(QStringLiteral("; "))),
            QStringLiteral("Report them as \"not determinable by XRD (lines overlap)\", not as found or absent. If it matters: a slow scan of the "
                           "high-angle lines, where such pairs may separate%1.")
                .arg(r.hidden.join(QString()).contains(QLatin1String("LiF")) ? QStringLiteral("; for a LiF surface layer, XPS (a few nanometres are far below what XRD sees)") : QString()));
    {   // how much of the pattern is assigned: by phases found (Present), only by possible ones, tube lines, the rest
        QSet<int> conf, tent, hit;
        auto sharedFor = [&](const Match &m) {   // peaks the other phases found hold
            QSet<int> sh;
            for (const Match &o2 : r.matches)
                if (&o2 != &m && o2.verdict == Match::Present && o2.twinOf.isEmpty())
                    for (int q = 0; q < o2.refl.size(); ++q) if (o2.peakOf.value(q, -1) >= 0 && o2.refl[q].intensity >= 2) sh << o2.peakOf[q];
            return sh;
        };
        for (const Match &m : r.matches) {
            if (!m.twinOf.isEmpty() || m.verdict == Match::Absent) continue;
            for (int q = 0; q < m.refl.size(); ++q) if (m.peakOf.value(q, -1) >= 0 && m.refl[q].intensity >= 2) hit << m.peakOf[q];
            if (m.verdict == Match::Present) for (int k : explainedBy(pt, m, sharedFor(m))) conf << k;
        }
        for (const Match &m : r.matches)
            if (m.twinOf.isEmpty() && m.verdict == Match::Possible) for (int k : explainedBy(pt, m, sharedFor(m))) if (!conf.contains(k)) tent << k;
        QSet<int> tube;
        for (int k : beforeTube) if (!r.unexplained.contains(k)) tube << k;
        double all = 0, a = 0, t = 0, u = 0;
        for (int k = 0; k < pt.peaks.size(); ++k) {
            const double A = pt.peaks[k].area;
            if (!(A > 0)) continue;
            all += A;
            if (conf.contains(k) || ofSecond.contains(k)) a += A, r.confirmed << k;
            else if (tent.contains(k)) t += A;
            else if (tube.contains(k)) u += A;
        }
        r.peakClass.fill(Result::Unexplained, pt.peaks.size());   // one classification for the Summary, plot, Peaks and Compare
        for (int k = 0; k < pt.peaks.size(); ++k)
            r.peakClass[k] = conf.contains(k) || ofSecond.contains(k) ? Result::ByPhase : tent.contains(k) ? Result::ByPossible : tube.contains(k) ? Result::TubeLine
                           : left.contains(k) ? Result::Unexplained
                           : !hit.contains(k) && pt.peaks[k].snr < 10 ? (present ? Result::ByPhase : Result::ByPossible)   // a weak peak on a weak line
                           : Result::TooStrong;   // on a line, but not carried by it
        if (all > 0) r.assigned = a / all;
        // the smallest isolated peak the search would find: minSnr × the counting noise of the background
        QVector<double> b = pt.bg;
        std::sort(b.begin(), b.end());
        const double bgMed = b.isEmpty() ? NAN : b[b.size() / 2];
        // as the peak search tests it: height ≥ k f √(background + height), i.e. h = (k² + √(k⁴ + 4k²B)) / 2 in counts, value / f²
        const double k = o.minSnr, f2 = pt.noise2(40);
        const double hMin = bgMed >= 0 ? f2 * (k * k + std::sqrt(k * k * k * k + 4 * k * k * bgMed / f2)) / 2 : NAN;
        double top = 0;
        for (const Peak &q : pt.peaks) top = std::max(top, q.height);
        if (hMin > 0 && top > 0) r.detect = hMin / top;
        if (std::isfinite(r.assigned)) {
            QString extra;
            auto pc = [](double x) { return x < 0.01 ? QStringLiteral("under 1") : QString::number(100 * x, 'f', 0); };
            if (t > 0) extra += QStringLiteral(" Possible phases could account for %1 %.").arg(pc(t / all));
            if (u > 0) extra += QStringLiteral(" %1 % tube lines.").arg(pc(u / all));
            const double rest = 1 - r.assigned - (t + u) / all;
            if (rest > 0.005) extra += (r.peakClass.contains(Result::TooStrong) ? QStringLiteral(" %1 % not explained, or stronger than the phases predict.") : QStringLiteral(" %1 % not explained.")).arg(100 * rest, 0, 'f', 0);
            add(F, Finding::Note, QStringLiteral("assigned"),
                QStringLiteral("%1 % of the peak intensity is explained by the phases found.%2%3 Weaker phases, and lines under other "
                               "phases' peaks, may be missed.")
                    .arg(100 * r.assigned, 0, 'f', 0).arg(extra)
                    .arg(std::isfinite(r.detect) ? QStringLiteral(" An isolated peak under about %1 % of the strongest peak's height would not be found.")
                                                       .arg(r.detect < 0.001 ? QStringLiteral("0.1") : f(100 * r.detect, r.detect < 0.01 ? 1 : 0))
                                                 : QString()),
                QStringLiteral("To see minor phases: count longer (the limit falls with the square root of the counting time)."));
        }
    }
    if (!offsets.isEmpty())
        add(F, Finding::Warning, QStringLiteral("positions"), QStringLiteral("Lines offset from the reference: %1 (sample height or zero error; a foil sits at its own height).").arg(offsets.join(QStringLiteral(", "))),
            QStringLiteral("Check the sample height; for accurate cells add an internal standard (Si, LaB₆)."));
    if (!present) {
        const bool maybe = std::any_of(r.matches.cbegin(), r.matches.cend(), [](const Match &m) { return m.verdict == Match::Possible && m.twinOf.isEmpty(); });
        add(F, Finding::Warning, QStringLiteral("phases"),
            QStringLiteral("None of the %1 reference(s) is clearly present.").arg(refs.size())
                + (pt.peaks.isEmpty() ? QString()
                   : maybe ? QStringLiteral(" Unless a possible one is confirmed, the peaks belong to a phase not in the library.")
                           : QStringLiteral(" The peaks belong to a phase not in the library.")),
            QStringLiteral("Add references for the phases you expect (CIF or card); check the wavelength."));
    }
    if (!left.isEmpty()) {
        QStringList t;
        for (int k : left) t << f(pt.peaks[k].tth, 2);
        add(F, present ? Finding::Warning : Finding::Note, QStringLiteral("phases"), QStringLiteral("%1 peak(s) not explained by the phases found: %2°.").arg(left.size()).arg(t.join(QStringLiteral(", "))),
            QStringLiteral("Probably another phase: add its CIF or card."));
    }
    if (r.peakClass.contains(Result::TooStrong)) {
        QSet<int> texturedPeaks;   // already named in a phase's texture note
        for (const Match &m : r.matches)
            if (m.verdict == Match::Present && !m.textured.isEmpty() && m.texScale > 1) texturedPeaks.unite(m.texPeaks);   // only the family it names
        QStringList t;
        for (int k = 0; k < r.peakClass.size(); ++k) if (r.peakClass[k] == Result::TooStrong && !texturedPeaks.contains(k)) t << f(pt.peaks[k].tth, 2);
        if (!t.isEmpty())
            add(F, Finding::Note, QStringLiteral("intensities"), QStringLiteral("Peak(s) stronger than the phases predict: %1°.").arg(t.join(QStringLiteral(", "))),
                QStringLiteral("Look for another phase with a line there; if there is none, preferred orientation is likely: do not quantify from intensities."));
    }
    bool anySize = false;
    for (int i = 0; i < r.sizes.size(); ++i) anySize |= r.matches[i].verdict == Match::Present && std::isfinite(r.sizes[i].scherrerNm);
    if (anySize && !(o.instFwhm > 0))
        add(F, Finding::Note, QStringLiteral("sizes"), QStringLiteral("Sizes are lower limits: the instrument's own width is not removed."),
            QStringLiteral("Measure a standard (LaB₆ or Si) with the same optics and enter its peak width."));
    for (Finding &x : F)   // of the notes only those about what the phase is are shown at once
        x.detail = x.level == Finding::Note && !x.answer;
    std::stable_sort(F.begin(), F.end(), [](const Finding &a, const Finding &b) { return a.level < b.level; });   // stops, then warnings, then notes
    if (r.named) {
        QString why;
        const double mono = monochromatorUsed(o, pt.scan, pt.l1, &why);
        r.amounts = quantify(pt, r.matches, o.minSnr, r.seconds, mono, why);
    }
    if (std::any_of(F.cbegin(), F.cend(), [](const Finding &x) { return x.level == Finding::Stop; })) r.amounts = Amounts();   // the finding says why
    const auto plain = [](QString s) {   // "al2o3" finds "α-Al₂O₃ (corundum)"
        for (QChar &c : s) if (c.unicode() >= 0x2080 && c.unicode() <= 0x2089) c = QChar('0' + c.unicode() - 0x2080);
        return s.toLower().remove(QLatin1Char(' ')).remove(QLatin1Char('\''));
    };
    for (const QString &want : o.ask) {
        const QString w = plain(want);
        bool any = false;
        if (w.isEmpty()) continue;
        for (const bool exact : {true, false}) {
            if (any) break;
            for (int i = 0; i < r.matches.size(); ++i) {
                const Match &m = r.matches[i];
                const QString n = plain(m.cell.name);
                if (exact ? n != w && plain(m.cell.formula) != w : !n.contains(w)) continue;
                any = true;
                Result::Asked q{m.cell.name, {}, m.verdict, NAN, NAN, NAN, NAN, true};
                for (const PhaseAmount &a : r.amounts.phases)   // with a second cell of it: both
                    if (a.match == i || a.secondOf == i) q.wt = std::isfinite(q.wt) ? q.wt + a.wt : a.wt, q.sWt = std::isfinite(q.sWt) ? std::hypot(q.sWt, a.sWt) : a.sWt;
                for (const PhaseLimit &a : r.amounts.limits) if (a.match == i) q.below = a.wt, q.absentAt = a.absentAt, q.ifPresent = a.ifPresent, q.clash = a.clash;
                const bool hid = !m.twinOf.isEmpty();
                q.text = m.verdict == Match::Present && !hid ? QStringLiteral("present, %1").arg(std::isfinite(q.wt) ? Amounts::number(q.wt, q.sWt) + QStringLiteral(" wt%") : QStringLiteral("no amount"))
                       : (m.verdict == Match::Possible ? QStringLiteral("not decided") : QStringLiteral("not found"))
                             + (std::isfinite(q.below) ? QStringLiteral(", < %1 wt% (for lines at most twice as wide as those found, moderate texture)").arg(f(q.below, 1)) : !r.amounts.shown() ? QStringLiteral(", no limit because no amounts can be given") : QStringLiteral(", no limit: its lines lie under those of others"))
                             + (std::isfinite(q.absentAt) ? QStringLiteral("; strongest line absent at %1°").arg(f(q.absentAt, 2)) : QString())
                             + (m.verdict == Match::Possible && std::isfinite(q.ifPresent) ? QStringLiteral("; if present, about %1 wt% (from its lines found; not confirmed)").arg(f(q.ifPresent, 1))
                                : m.verdict == Match::Possible && q.clash ? QStringLiteral("; its lines found would give more than its missing lines allow: they do not fit together") : QString());
                if (!r.amounts.shown() && !r.amounts.limitsBasis.isEmpty() && (std::isfinite(q.below) || std::isfinite(q.ifPresent) || q.clash))
                    q.text += QStringLiteral(" (%1)").arg(r.amounts.limitsBasis);   // the assumption these numbers rest on
                r.asked << q;
            }
        }
        if (!any) r.asked << Result::Asked{want, QStringLiteral("no reference of this name"), Match::Absent, NAN, NAN, NAN, NAN, false};
    }
    return r;
}

QJsonObject amountsObject(const Result &r) {
    const Amounts &q = r.amounts;
    const auto num = [](double v) { return std::isfinite(v) ? QJsonValue(std::round(v * 100) / 100) : QJsonValue(QJsonValue::Null); };
    QJsonArray ph, el, lim, why, asked, second;
    const auto cellOf = [&](const PhaseAmount &a) {
        const auto len = [](double v) { return std::isfinite(v) ? QJsonValue(std::round(v * 1e5) / 1e5) : QJsonValue(); };
        const auto make = [&](double x, double y, double z, double sx, double sy, double sz) {
            return QJsonObject{{"a", len(x)}, {"b", len(y)}, {"c", len(z)}, {"a_sigma", len(sx)}, {"b_sigma", len(sy)}, {"c_sigma", len(sz)}};
        };
        if (std::isfinite(a.cell[0])) return make(a.cell[0], a.cell[1], a.cell[2], a.sCell[0], a.sCell[1], a.sCell[2]);
        const CellFit c = r.cells.value(a.match);
        return c.ok ? make(c.a, c.b, c.c, c.sa, c.sb, c.sc) : QJsonObject();
    };
    for (const Result::Asked &a : r.asked)
        asked << QJsonObject{{"name", a.name}, {"known", a.known}, {"verdict", a.verdict == Match::Present ? "present" : a.verdict == Match::Possible ? "not decided" : "not found"}, {"text", a.text}, {"wt_percent", num(a.wt)}, {"if_present_wt_percent", num(a.ifPresent)}, {"wt_percent_sigma", num(a.sWt)},
                             {"below_wt_percent", num(a.below)}, {"strongest_line_absent_at_deg", num(a.absentAt)},
                             {"unexplained_can_hide_it", a.verdict != Match::Present && !(100 * q.unexplained < 0.5 * a.below)}};
    for (const SecondCell &c : r.seconds)
        second << QJsonObject{{"phase", r.matches[c.match].cell.name}, {"state", c.state == SecondCell::Found ? "found" : "suspected"}, {"share_percent", num(100 * c.share)}, {"share_percent_sigma", num(100 * c.sShare)},
                              {"cell", QJsonObject{{"a", num(c.cell[0])}, {"b", num(c.cell[1])}, {"c", num(c.cell[2])}}}};
    for (const PhaseAmount &a : q.phases)
        ph << QJsonObject{{"name", a.name}, {"formula", a.formula}, {"cod_id", a.cod}, {"wt_percent", num(a.wt)}, {"wt_percent_sigma", num(a.sWt)}, {"mol_percent", num(a.mol)}, {"mol_percent_sigma", num(a.sMol)}, {"formula_unit_g_per_mol", num(a.unitMass)}, {"lines_used", a.lines}, {"cell_angstrom", cellOf(a)}, {"second_cell_of", a.secondOf >= 0 ? QJsonValue(r.matches[a.secondOf].cell.name) : QJsonValue()},
                          {"line_scatter_percent", num(100 * a.scatter)}, {"absorption_per_cm", num(a.absorption)}, {"or_phase", QJsonArray::fromStringList(a.orElse)}};
    for (const ElementAmount &a : q.elements) el << QJsonObject{{"element", a.element}, {"at_percent", num(a.at)}, {"at_percent_sigma", num(a.sAt)}};
    for (const PhaseLimit &a : q.limits) lim << QJsonObject{{"name", a.name}, {"formula", a.formula}, {"below_wt_percent", num(a.wt)}, {"strongest_line_absent_at_deg", num(a.absentAt)}, {"possible", a.possible}, {"if_present_wt_percent", num(a.ifPresent)}, {"found_and_missing_lines_disagree", a.clash}};
    for (const Amounts::Reason &x : q.reasons) why << QJsonObject{{"text", x.what}, {"what_to_do", x.todo}, {"no_numbers", x.stops}};
    return {{"scan", r.pt.scan.name}, {"divergence_slit", QJsonObject{{"mode", r.pt.scan.slit == Scan::SlitVariable ? "variable" : r.pt.scan.slit == Scan::SlitFixed ? "fixed" : "not stated"},
                {"illuminated_mm", r.pt.scan.illuminated > 0 ? QJsonValue(r.pt.scan.illuminated) : QJsonValue()}, {"divided_by_sin_theta", r.pt.scan.converted()}}}, {"basis", Amounts::basis()}, {"limits_basis", q.limitsBasis.isEmpty() ? QJsonValue() : QJsonValue(q.limitsBasis)}, {"statement", q.statement()}, {"monochromator_two_theta_deg", num(q.monoTwoTheta)}, {"uncertainty_holds_for_grains_up_to_um", num(q.grain)}, {"verdict", q.verdictText()}, {"reasons", why}, {"asked", asked}, {"second_cells", second}, {"phases", ph}, {"elements", el},
            {"not_seen", QJsonObject{{"amorphous_wt_percent", QJsonValue::Null}, {"amorphous_note", QStringLiteral("unknown: not measured; not included in the percentages")},
                                     {"unexplained_peak_intensity_percent", num(100 * q.unexplained)}, {"unexplained_away_from_all_lines_percent", num(100 * q.elsewhere())}, {"phases_below_limit", lim},
                                     {"weak_scatterers", QJsonArray::fromStringList(q.weak)}}},
            {"assumptions", QJsonArray::fromStringList(q.notes)}};
}

QString seriesTable(const QVector<Result> &rs, bool csv) {
    QStringList names;   // every phase found in one of the scans
    const auto base = [](const Result &r, const PhaseAmount &a) { return a.secondOf >= 0 ? r.matches[a.secondOf].cell.name + QStringLiteral(", second cell") : a.name; };
    for (const Result &r : rs) for (const PhaseAmount &a : r.amounts.phases) if (!names.contains(base(r, a))) names << base(r, a);
    QVector<QStringList> rows;
    QStringList head{QStringLiteral("scan")};
    for (const QString &n : names)
        if (csv) head << n + QStringLiteral(" wt%") << n + QStringLiteral(" 1 sigma") << n + QStringLiteral(" below wt%") << n + QStringLiteral(" a") << n + QStringLiteral(" a 1 sigma") << n + QStringLiteral(" b") << n + QStringLiteral(" b 1 sigma") << n + QStringLiteral(" c") << n + QStringLiteral(" c 1 sigma");
        else head << n + QStringLiteral(" wt%") << QStringLiteral("a, b, c (Å)");
    head << QStringLiteral("unexplained %") << QStringLiteral("new against the first scan") << QStringLiteral("verdict");
    rows << head;
    QStringList first;
    for (const Result &r : rs) {
        QStringList row{r.pt.scan.name.isEmpty() ? r.pt.scan.path : r.pt.scan.name}, here, fresh;
        for (const QString &n : names) {
            const PhaseAmount *a = nullptr;
            for (const PhaseAmount &x : r.amounts.phases) if (base(r, x) == n) a = &x;
            double below = NAN;
            for (const PhaseLimit &x : r.amounts.limits) if (x.name == n) below = x.wt;
            if (a) here << n;
            if (a && &r != &rs.first() && !first.contains(n)) fresh << n;
            std::array<double, 6> c{NAN, NAN, NAN, NAN, NAN, NAN};
            if (a && std::isfinite(a->cell[0])) c = {a->cell[0], a->sCell[0], a->cell[1], a->sCell[1], a->cell[2], a->sCell[2]};
            else if (a && r.cells.value(a->match).ok) { const CellFit &q = r.cells[a->match]; c = {q.a, q.sa, q.b, q.sb, q.c, q.sc}; }
            const auto num = [](double v, int d) { return std::isfinite(v) ? f(v, d) : QString(); };
            if (csv) {
                row << num(a ? a->wt : NAN, 2) << num(a ? a->sWt : NAN, 2) << num(below, 2);
                for (double v : c) row << num(v, 5);
            } else {
                row << (a ? std::isfinite(a->wt) ? Amounts::number(a->wt, a->sWt) : QStringLiteral("found, no amount") : std::isfinite(below) ? QStringLiteral("< ") + f(below, 1) : QStringLiteral("–"));
                row << (std::isfinite(c[0]) ? QStringLiteral("%1 ± %2, %3 ± %4, %5 ± %6").arg(f(c[0], 4), f(c[1], 4), f(c[2], 4), f(c[3], 4), f(c[4], 4), f(c[5], 4)) : QString());
            }
        }
        if (&r == &rs.first()) first = here;
        row << (std::isfinite(r.amounts.unexplained) ? f(100 * r.amounts.unexplained, 1) : QString()) << fresh.join(QStringLiteral("; ")) << r.amounts.verdictText();
        rows << row;
    }
    QString t;
    for (QStringList row : rows) {
        if (csv) for (QString &c : row) if (c.contains(QLatin1Char(',')) || c.contains(QLatin1Char('"')) || c.contains(QLatin1Char(';'))) c = QLatin1Char('"') + c.replace(QLatin1Char('"'), QStringLiteral("\"\"")) + QLatin1Char('"');
        t += row.join(csv ? QLatin1Char(',') : QLatin1Char('\t')) + QLatin1Char('\n');
    }
    return t;
}

QByteArray amountsJson(const QVector<Result> &results) {
    QJsonArray a;
    for (const Result &r : results) a << amountsObject(r);
    return QJsonDocument(QJsonObject{{"program", "LibreXRD " LIBREXRD_VERSION}, {"content", "crystalline phase amounts"}, {"format", 1}, {"sigma", "1 standard deviation; null: not determined"}, {"scans", a}}).toJson();
}

QString reportHead(const Options &o) {
    const bool known = o.instFwhm > 0;
    return QStringLiteral("LibreXRD %1 · instrument peak width (FWHM) %2\n"
                          "Numbers in brackets: standard error (1 σ) of the last digits, from the fit. Sizes: Scherrer, %3. "
                          "Peak intensity: areas of the Kα1 peaks, background left out. It is not an amount; amounts are given apart, in wt%.\n")
        .arg(QStringLiteral(LIBREXRD_VERSION), known ? f(o.instFwhm, 3) + QStringLiteral("° 2θ, taken off for the sizes") : QStringLiteral("not entered: sizes are lower limits"), scherrerBasis(o.K));
}

QString reportText(const QVector<Result> &results, const Options &o) {
    QString t;
    for (const Result &r : results) {
        const Scan &s = r.pt.scan;
        t += QStringLiteral("\n%1\n%2\n").arg(s.name.isEmpty() ? s.path : s.name, r.answer());
        t += QStringLiteral("  %1, 2θ %2-%3°, step %4°, wavelength Kα1 %5 Å\n").arg(s.format, f(std::min(s.tth.first(), s.tth.last()), 2), f(std::max(s.tth.first(), s.tth.last()), 2), f(std::abs(s.step()), 4), f(r.pt.l1, 5));
        for (int i = 0; i < r.matches.size(); ++i) {
            const Match &m = r.matches[i];
            if (m.verdict == Match::Absent || !m.twinOf.isEmpty()) continue;
            const CellFit &c = r.cells[i];
            const PhaseSize &z = r.sizes[i];
            t += QStringLiteral("  %1 %2: %3").arg(m.verdict == Match::Present ? QStringLiteral("Present") : QStringLiteral("Possible"), m.cell.name, m.why);
            if (c.ok) {
                auto e4 = [](double v, double s) {   // at least 1 in the last digit; no error shown when it is not a number
                    if (!(s > 0) || !std::isfinite(s) || s > 1e6) return f(v, 4);
                    return QStringLiteral("%1(%2)").arg(f(v, 4)).arg(std::max(1LL, std::llround(s * 1e4)));
                };
                t += QStringLiteral("; cell refined from %4 lines: a %1 b %2 c %3 Å").arg(e4(c.a, c.sa), e4(c.b, c.sb), e4(c.c, c.sc)).arg(c.used);
                const QString &sys = m.cell.system;   // angles the crystal system leaves free
                if (sys == QLatin1String("rhombohedral") || sys == QLatin1String("monoclinic") || sys == QLatin1String("triclinic"))
                    for (const auto &[name, v] : {std::pair{"α", c.alpha}, std::pair{"β", c.beta}, std::pair{"γ", c.gamma}})
                        if (std::abs(v - 90) > 1e-3) t += QStringLiteral(" %1 %2°").arg(QString::fromUtf8(name), f(v, 2));
                t += QStringLiteral(", cell volume %1 Å³").arg(f(c.volume, 2));
            }
            if (std::isfinite(z.scherrerNm)) t += QStringLiteral("; crystallite size (Scherrer, %5, mean of %3 unshared lines, instrument width %4) %1%2 nm").arg(z.lowerLimit ? QStringLiteral("≥ ") : QString(), f(z.scherrerNm, 0)).arg(z.lines).arg(z.lowerLimit ? QStringLiteral("not taken off") : QStringLiteral("taken off"), scherrerBasis(o.K));
            if (std::isfinite(z.whNm) && z.whR2 > 0.8) t += QStringLiteral("; Williamson–Hall (%3): crystallite size %1 nm, microstrain %2 %").arg(f(z.whNm, 0), f(100 * z.whStrain, 2), scherrerBasis(o.K));
            t += QLatin1Char('\n');
        }
        for (const Basal &b : r.basal)
            t += QStringLiteral("  Layer spacing: d001 %1 ± %2 Å (standard error) from %3 orders 00l, %4\n").arg(f(b.d001, 3), f(b.sigma, 3)).arg(b.orders.size()).arg(b.rational ? QStringLiteral("one repeat distance (rational)") : QStringLiteral("no single repeat distance (not rational)"));
        if (r.named) {
            const Amounts &q = r.amounts;
            const auto pm = Amounts::number;
            const auto ifPresent = [](const PhaseLimit &a) {   // a possible phase: conditional, never an amount
                return std::isfinite(a.ifPresent) ? QStringLiteral(" (if present, about %1 wt% from its lines found; not confirmed)").arg(f(a.ifPresent, 1))
                       : a.clash ? QStringLiteral(" (its lines found would give more than its missing lines allow: they do not fit together)") : QString();
            };
            t += QStringLiteral("  Amounts: %1\n").arg(q.verdictText());
            for (const Amounts::Reason &x : q.reasons) t += QStringLiteral("    %1 %2\n").arg(x.what, x.todo);
            if (!q.shown() && !q.limitsBasis.isEmpty()) {   // nothing found: the limits all the same
                QStringList l;
                for (const PhaseLimit &a : q.limits) if (std::isfinite(a.wt) && !a.possible) l << QStringLiteral("%1 < %2").arg(a.name, f(a.wt, 1));
                if (!l.isEmpty()) t += QStringLiteral("    Not found, upper limits in wt%, %1: %2\n").arg(q.limitsBasis, l.join(QStringLiteral(", ")));
                l.clear();
                for (const PhaseLimit &a : q.limits) if (a.possible) l << (std::isfinite(a.wt) ? QStringLiteral("%1 below %2 wt%").arg(a.name, f(a.wt, 1)) : QStringLiteral("%1, amount unknown").arg(a.name)) + ifPresent(a);
                if (!l.isEmpty()) t += QStringLiteral("    Not decided, %1: %2\n").arg(q.limitsBasis, l.join(QStringLiteral(", ")));
            }
            if (q.shown()) {
                t += QStringLiteral("    %1\n").arg(q.statement());
                for (const PhaseAmount &a : q.phases) t += QStringLiteral("    %1%2: %3 wt%%5, %4 mol%\n").arg(a.name, a.orElse.isEmpty() ? QString() : QStringLiteral(" or ") + a.orElse.join(QStringLiteral(" or ")), pm(a.wt, a.sWt), pm(a.mol, a.sMol), a.mark());
                QStringList e, l;
                for (const ElementAmount &a : q.elements) e << QStringLiteral("%1 %2").arg(a.element, pm(a.at, a.sAt));
                if (!e.isEmpty()) t += QStringLiteral("    Elements in these phases, at.%: %1\n").arg(e.join(QStringLiteral(", ")));
                for (const PhaseLimit &a : q.limits) if (a.possible) l << (std::isfinite(a.wt) ? QStringLiteral("%1 below %2 wt%").arg(a.name, f(a.wt, 1)) : QStringLiteral("%1, amount unknown").arg(a.name)) + ifPresent(a);
                if (!l.isEmpty()) t += QStringLiteral("    Not decided: %1\n").arg(l.join(QStringLiteral(", ")));
                l.clear();
                for (const PhaseLimit &a : q.limits) if (!a.possible && std::isfinite(a.wt)) l << QStringLiteral("%1 < %2").arg(a.name, f(a.wt, 1));
                if (!l.isEmpty()) t += QStringLiteral("    Not found, upper limits in wt%: %1\n").arg(l.join(QStringLiteral(", ")));
                l.clear();
                for (const PhaseLimit &a : q.limits) if (!a.possible && !std::isfinite(a.wt)) l << a.name;
                if (!l.isEmpty()) t += QStringLiteral("    No upper limit (lines under those of a phase found, or too few in range): %1\n").arg(l.join(QStringLiteral(", ")));
            }
        }
        for (const Result::Asked &a : r.asked) t += QStringLiteral("  Asked for: %1: %2\n").arg(a.name, a.text);
        for (const Finding &x : r.findings)
            t += QStringLiteral("  %1 %2: %3 What to do: %4\n").arg(x.level == Finding::Stop ? "Stop" : x.level == Finding::Warning ? "Warning" : "Note", x.place(), x.what, x.todo);
    }
    (void)o;
    return t;
}

}  // namespace xrd
