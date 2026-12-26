#include "core/amount.h"
#include "core/scattering.h"

#include <QRegularExpression>
#include <algorithm>
#include <functional>

// W_i ∝ S_i (Z M V)_i with S_i on the scale I = S |F|² m LP: R. J. Hill & C. J. Howard, J. Appl. Cryst. 20 (1987) 467.
// The reference intensity ratio of a card is the same thing measured: F. H. Chung, J. Appl. Cryst. 7 (1974) 519.
// Microabsorption: G. W. Brindley, Philos. Mag. 36 (1945) 347 (contrast (µ_i - µ_mean) × grain size).
namespace xrd {
namespace {
constexpr double kStructure = 0.12;   // relative error of one line: structure model, texture, particle statistics
constexpr double kPhase = 0.08;       // relative error of a phase's scale that no scan can show (calculated I/Ic of standards against published ones)
constexpr double kUnexplained = 0.10; // above this the numbers of the phases found are not covered by the study: below it the stated uncertainty holds (500 synthetic mixtures)
constexpr double kPoor = 0.4;         // least relative error of a phase with poor lines: fewer than two usable ones, or intensities far from a powder's
constexpr double kPoorCheck = 10, kPoorStop = 20;   // wt%: such a phase may reach (+ 2 σ) the first without a remark, the second without stopping all amounts
constexpr double kGrain = 2e-4;       // cm: the uncertainty covers microabsorption for grains up to 2 µm

double density(const Phase &p) { return cellContent(p).mass / p.volume() * 1.66053907; }   // g/cm³

double unitMass(const Phase &p) {   // g/mol of the formula unit; 0: no readable formula
    double m = 0;
    const auto f = formulaAtoms(p.formula);
    for (auto k = f.cbegin(); k != f.cend(); ++k) m += k.value() * dispersion(k.key(), 1.540598).mass;
    return m;
}

// strongest line; lines closer than 0.02° count as one
double strongest(const QVector<Reflection> &v) {
    double top = 0;
    for (const Reflection &a : v) {
        double s = 0;
        for (const Reflection &b : v) if (std::abs(a.tth - b.tth) < 0.02) s += b.intensity;
        top = std::max(top, s);
    }
    return top;
}

double corundumPerGram(double lambda) {   // R-3c, a 4.759, c 12.991 Å (the built-in structure)
    static const Phase al2o3 = [] {
        for (const Phase &p : builtInPhases()) if (p.source.contains(QLatin1String("9008081"))) return p;
        return Phase();
    }();
    return strongest(absolutePattern(al2o3, lambda, 120)) / density(al2o3);
}

using Vec = QVector<double>;
using Mat = QVector<Vec>;

bool solve(Mat a, Vec b, Vec *x) {
    const int n = int(b.size());
    for (int i = 0; i < n; ++i) {
        int p = i;
        for (int r = i + 1; r < n; ++r) if (std::abs(a[r][i]) > std::abs(a[p][i])) p = r;
        if (!(std::abs(a[p][i]) > 1e-12)) return false;
        std::swap(a[p], a[i]), std::swap(b[p], b[i]);
        for (int r = 0; r < n; ++r) {
            if (r == i) continue;
            const double q = a[r][i] / a[i][i];
            for (int c = i; c < n; ++c) a[r][c] -= q * a[i][c];
            b[r] -= q * b[i];
        }
    }
    x->resize(n);
    for (int i = 0; i < n; ++i) (*x)[i] = b[i] / a[i][i];
    return true;
}

struct Row { Vec c; double obs = 0, count = 0; bool limit = false; };   // limit: no peak seen, area below obs

// non-negative robust least squares; errors relative to the model, so that weak outliers do not pull it down
Vec fit(const QVector<Row> &rows, Vec s, int skip, Mat *normal, double *chi2) {
    const int n = int(s.size());
    for (int it = 0; it < 25; ++it) {
        Mat A(n, Vec(n, 0));
        Vec b(n, 0);
        double q = 0;
        int used = 0;
        for (int k = 0; k < rows.size(); ++k) {
            if (k == skip) continue;
            const Row &r = rows[k];
            double m = 0;
            for (int i = 0; i < n; ++i) m += r.c[i] * s[i];
            if (m <= 0 || (r.limit && m <= r.obs)) continue;   // a peak of none of the phases says nothing about their fit
            const double sd = std::sqrt(r.count * r.count + std::pow(kStructure * m, 2)), z = std::abs(r.obs - m) / sd;
            const double w = (z > 1.5 ? 1.5 / z : 1) / (sd * sd);
            q += std::min(z * z, 1.5 * z), ++used;
            for (int i = 0; i < n; ++i) {
                b[i] += w * r.c[i] * r.obs * s[i];
                for (int j = 0; j < n; ++j) A[i][j] += w * r.c[i] * r.c[j] * s[i] * s[j];   // in units of s: well scaled
            }
        }
        Mat reg = A;
        for (int i = 0; i < n; ++i) reg[i][i] += 1e-6 * A[i][i] + 1e-9;
        for (int i = 0; i < n; ++i) b[i] += 1e-6 * A[i][i] + 1e-9;
        Vec x;
        if (!solve(reg, b, &x)) break;
        double change = 0;
        for (int i = 0; i < n; ++i) {
            const double g = std::clamp(x[i], 0.3, 3.0);   // stays positive; a phase that is not needed shrinks away
            change = std::max(change, std::abs(g - 1)), s[i] *= g;
        }
        if (normal) *normal = A;
        if (chi2) *chi2 = q / std::max(1, used - n);
        if (change < 1e-5) break;
    }
    return s;
}

QString num1(double v) { return v < 9.95 ? QString::number(v, 'f', 1) : QString::number(v, 'f', 0); }
}  // namespace

double corundumRatio(const Phase &p, double lambda) { return strongest(absolutePattern(p, lambda, 120)) / density(p) / corundumPerGram(lambda); }

QString Amounts::verdictText() const {
    if (verdict == None) return QStringLiteral("No amounts");
    if (phases.size() == 1 && verdict == Report) return QStringLiteral("100 %, because only one phase was found");
    return verdict == Report ? QStringLiteral("Can be reported, as semi-quantitative") : QStringLiteral("Check first");
}
QString Amounts::statement() const {
    if (!shown()) return {};
    if (phases.size() == 1) {
        const PhaseAmount &a = phases[0];
        return QStringLiteral("100 % of the crystalline phases, because only one was found%1; amorphous material is not included.").arg(a.orDiffers ? QStringLiteral(": %1 or %2").arg(a.name, a.orElse.join(QStringLiteral(" or "))) : QString());
    }
    QString t = QStringLiteral("Of the crystalline phases found; amorphous material is not included. ± (1 σ)%1.").arg(std::isfinite(grain) ? QStringLiteral(" for grains up to %1 µm").arg(grain, 0, 'f', 0) : QString());
    QStringList few;
    for (const PhaseAmount &a : phases) if (a.poor()) few << a.name;
    if (!few.isEmpty()) t += QStringLiteral(" %1: too few or uneven lines, so ± is at least 40 % of the amount; the ± of the others allows for it.").arg(few.join(QStringLiteral(", ")));
    return t;
}
QString Amounts::number(double v, double s) {
    if (!std::isfinite(v)) return QStringLiteral("–");
    return QString::number(v, 'f', 1) + (std::isfinite(s) ? QStringLiteral(" ± ") + QString::number(std::max(0.1, s), 'f', 1) : QString());
}
QString Amounts::cell(int match, QString *why) const {
    for (const PhaseAmount &a : phases) {
        if (a.match != match) continue;
        if (shown() && std::isfinite(a.wt)) {
            *why = QStringLiteral("% by weight. ") + statement();
            if (!a.orElse.isEmpty()) *why += QStringLiteral(" The amount is that of %1 or %2.").arg(a.name, a.orElse.join(QStringLiteral(" or ")));
            return number(a.wt, a.sWt) + a.mark();
        }
        for (const Reason &x : reasons)
            if (x.stops && (x.phase.isEmpty() || x.phase == a.name)) {
                *why = x.what + QLatin1Char(' ') + x.todo;
                return QStringLiteral("no amount: ") + x.brief;
            }
        *why = reasons.isEmpty() ? QString() : reasons.first().what + QLatin1Char(' ') + reasons.first().todo;
        return QStringLiteral("no amount");
    }
    if (shown())
        for (const PhaseLimit &a : limits) {
            if (a.match != match) continue;
            *why = std::isfinite(a.wt) ? QStringLiteral("Upper limit: more than this would have been seen, in % by weight") : QStringLiteral("Its lines lie under those of a phase found, or out of range: no upper limit");
            return std::isfinite(a.wt) ? QStringLiteral("< ") + QString::number(a.wt, 'f', 1) : QStringLiteral("not decidable");
        }
    return {};
}
QString Amounts::molCell(int match, QString *why) const {
    for (const PhaseAmount &a : phases) {
        if (a.match != match || !shown()) continue;
        if (!std::isfinite(a.mol)) { *why = QStringLiteral("Needs the formula of every phase found"); return QStringLiteral("–"); }
        *why = QStringLiteral("% of the formula units; one unit is %1, %2 g/mol. ").arg(a.formula).arg(a.unitMass, 0, 'f', 2) + statement();
        return number(a.mol, a.sMol);
    }
    return {};
}
QString PhaseAmount::mark() const { return !std::isfinite(sWt) || !poor() ? QString() : lines > 1 ? QStringLiteral(" (uneven lines)") : lines ? QStringLiteral(" (1 line)") : QStringLiteral(" (no own line)"); }
QString Amounts::basis() { return QStringLiteral("% of the crystalline phases found, by weight; semi-quantitative, from peak areas and calculated intensities"); }
QString Amounts::notSeen() { return QStringLiteral("Amorphous material and phases not identified are not included."); }

Amounts quantify(const Pattern &pt, const QVector<Match> &ms, double minSnr) {
    Amounts out;
    const auto stop = [&](const QString &w, const QString &t, const QString &brief, const QString &phase = QString()) { out.reasons.push_back({true, w, t, brief, phase}); };
    const auto check = [&](const QString &w, const QString &t) { out.reasons.push_back({false, w, t, {}, {}}); };
    if (pt.scan.tth.size() < 20 || pt.bg.size() != pt.scan.tth.size()) return out;
    const double lo = std::min(pt.scan.tth.first(), pt.scan.tth.last()), hi = std::max(pt.scan.tth.first(), pt.scan.tth.last());

    // the lines of a phase, scaled so that area = S × intensity and weight = S (the density is divided out)
    const auto linesOf = [&](const Match &m) {
        QVector<Reflection> v = absolutePattern(m.cell, pt.l1, hi - m.shift, std::max(1.0, lo - m.shift));
        double per = density(m.cell);
        if (v.isEmpty() && m.cell.atoms.isEmpty() && m.cell.iic > 0 && std::abs(pt.l1 / 1.540598 - 1) < 0.005) {   // a card: I/Ic, stated for Cu Kα
            const double whole = strongest(powderPattern(m.cell, pt.l1, 179)), here = strongest(powderPattern(m.cell, pt.l1, hi - m.shift, std::max(1.0, lo - m.shift)));
            v = powderPattern(m.cell, pt.l1, hi - m.shift, std::max(1.0, lo - m.shift));   // relative to the strongest in range
            double card = 0, inRange = 0;
            for (const Reflection &r : m.cell.sticks) {
                card = std::max(card, r.intensity);
                const double t = twoTheta(r.d, pt.l1);
                if (t >= lo - m.shift && t <= hi - m.shift) inRange = std::max(inRange, r.intensity);
            }
            if (!(whole > 0 && here > 0 && card > 0)) return QVector<Reflection>();
            for (Reflection &r : v) r.intensity *= inRange / card / 100 * m.cell.iic * corundumPerGram(pt.l1);
            per = 1;
        }
        if (!(per > 0)) return QVector<Reflection>();
        for (Reflection &r : v) r.intensity /= per, r.tth += m.shift;
        return v;
    };
    const auto at = [&](double t) { return std::clamp(int((t - pt.scan.tth.first()) / pt.scan.step() + 0.5), 0, int(pt.scan.tth.size()) - 1); };

    // peaks closer than their width are one group
    struct Group { double from, to, area = 0, var = 0; };
    QVector<Group> groups;
    Vec widths;
    double total = 0;
    for (const Peak &p : pt.peaks) {
        if (!(p.area > 0 && p.fwhm > 0)) continue;
        const double var = std::pow(p.area / std::max(1.0, p.snr), 2) + (p.fitted ? 0 : std::pow(0.3 * p.area, 2));
        if (!groups.isEmpty() && p.tth - groups.last().to < 1.2 * p.fwhm) groups.last().to = p.tth, groups.last().area += p.area, groups.last().var += var;
        else groups.push_back({p.tth, p.tth, p.area, var});
        widths << p.fwhm, total += p.area;
    }
    if (groups.isEmpty()) return out;
    std::sort(widths.begin(), widths.end());
    const double width = widths[widths.size() / 2], reach = 0.08 + 0.6 * width;
    const auto groupAt = [&](double t) {
        int best = -1;
        double away = reach;
        for (int g = 0; g < groups.size(); ++g) {
            const double d = t < groups[g].from ? groups[g].from - t : t > groups[g].to ? t - groups[g].to : 0;
            if (d < away) away = d, best = g;
        }
        return best;
    };
    const auto limitAt = [&](double t) {   // area of the weakest peak the search finds there
        const double k2 = minSnr * minSnr, f2 = pt.noise * pt.noise, B = std::max(1.0, pt.bg[at(t)]) / f2;
        return (k2 + std::sqrt(k2 * k2 + 4 * k2 * B)) / 2 * f2 * width * 1.3;
    };

    QVector<int> found;
    for (int i = 0; i < ms.size(); ++i) if (ms[i].verdict == Match::Present && ms[i].twinOf.isEmpty()) found << i;
    const int n = int(found.size());
    if (!n) {
        stop(QStringLiteral("No phase identified."), QStringLiteral("Add references for the phases you expect."), QStringLiteral("no phase"));
        return out;
    }
    QVector<QVector<Reflection>> lines;
    QStringList noScale;
    static const QRegularExpression cod(QStringLiteral("COD (\\d{7})"));
    for (int i : found) {
        const Phase &c = ms[i].cell;
        PhaseAmount a;
        a.match = i, a.name = c.name, a.formula = QString(c.formula).remove(QLatin1Char(' ')).remove(QLatin1Char('\'')), a.cod = cod.match(c.source).captured(1);
        lines << linesOf(ms[i]);
        if (lines.last().isEmpty()) noScale << c.name;
        const CellContent cc = cellContent(c);
        if (cc.known) {
            double mu = 0;
            for (auto e = cc.atoms.cbegin(); e != cc.atoms.cend(); ++e) { const Dispersion d = dispersion(e.key(), pt.l1); mu += e.value() * d.mass * d.mu; }
            if (!c.atoms.isEmpty()) a.absorption = mu / cc.mass * density(c);   // a card: the number of formula units in the cell is not known
            if (!cc.added.isEmpty()) out.notes << QStringLiteral("%1: %2 has no place in the structure file; taken from the formula").arg(a.name, cc.added.join(QStringLiteral(", ")));
        }
        for (int j = 0; j < ms.size(); ++j) {   // another reference whose lines lie on these, and these on its
            if (j == i || (ms[j].verdict == Match::Present && ms[j].twinOf.isEmpty())) continue;
            const bool open = ms[i].orElse.contains(ms[j].cell.name);
            if (ms[i].settled.contains(ms[j].cell.name)) continue;   // told apart by the cell or the intensities
            // a scan has one offset: a clear other phase shows it, and a phase that needs another one by 0.1° or more is out
            const auto clear = std::find_if(ms.cbegin(), ms.cend(), [&](const Match &o) { return &o != &ms[i] && &o != &ms[j] && o.verdict == Match::Present && o.twinOf.isEmpty() && o.found >= 6 && o.chance < 1e-5; });
            if (!open && clear != ms.cend() && std::abs(ms[j].shift - clear->shift) > std::abs(ms[i].shift - clear->shift) + 0.1) continue;
            if (!open && ms[i].cellOff < 0.001 && ms[j].cellOff > 0.003 && ms[i].found >= 6) continue;   // this one fits with its own cell, the other only with a changed one
            const auto misfit = [&](const Match &m) {   // how far the peak areas are from the calculated intensities (ln, weighted)
                QMap<int, double> calc;
                for (int k = 0; k < m.refl.size() && k < m.peakOf.size(); ++k) if (m.peakOf[k] >= 0) calc[m.peakOf[k]] += m.refl[k].intensity;
                double w = 0, wx = 0, wxx = 0;
                for (auto k = calc.cbegin(); k != calc.cend(); ++k) {
                    const double x = std::log(std::max(1e-9, pt.peaks[k.key()].area / std::max(1e-9, k.value())));
                    w += k.value(), wx += k.value() * x, wxx += k.value() * x * x;
                }
                return calc.size() < 3 ? NAN : std::sqrt(std::max(0.0, wxx / w - wx * wx / w / w));
            };
            if (const double mine = misfit(ms[i]), other = misfit(ms[j]); mine < 0.2 && other > 0.25 && other > 2 * mine && !open) continue;   // the intensities decide
            const auto share = [&](const Match &x, const Match &y) {
                double all = 0, in = 0;
                for (const Reflection &r : x.refl) {
                    if (r.intensity < 5) continue;
                    all += r.intensity;
                    if (std::any_of(y.refl.cbegin(), y.refl.cend(), [&](const Reflection &q) { return q.intensity >= 2 && std::abs(q.tth + y.shift - r.tth - x.shift) < 0.12; })) in += r.intensity;
                }
                return all > 0 ? in / all : 0;
            };
            if (open || ((ms[j].verdict != Match::Absent || !ms[j].twinOf.isEmpty()) && share(ms[i], ms[j]) > 0.9 && share(ms[j], ms[i]) > 0.9)) {
                a.orElse << ms[j].cell.name;
                const CellContent o = cellContent(ms[j].cell);   // the same composition and the same strength: the same answer either way
                const auto fraction = [](const CellContent &x, const QString &e) { double z = 0; for (double v : x.atoms) z += v; return x.atoms.value(e) / z; };
                bool same = o.known && cc.known && o.atoms.keys() == cc.atoms.keys();
                if (same) for (const QString &e : cc.atoms.keys()) same &= std::abs(fraction(o, e) - fraction(cc, e)) <= 0.01;
                const double mi = unitMass(c), mj = unitMass(ms[j].cell);
                if (n > 1 && mi > 0 && mj > 0 && std::abs(std::log(mj / mi)) > 2 * kPhase) same = false;   // mol%
                const double q = std::abs(std::log(strongest(linesOf(ms[j])) / strongest(linesOf(ms[i]))));
                if (!same || (n > 1 && !(q < 2 * kPhase))) a.orDiffers = true;
            }
        }
        out.phases << a;
    }
    if (!noScale.isEmpty()) {
        const bool tube = std::isfinite(dispersion(QStringLiteral("O"), pt.l1).f1);
        if (tube) stop(QStringLiteral("No calculated intensities for %1.").arg(noScale.join(QStringLiteral(", "))), QStringLiteral("Use a CIF, or a card with I/Ic (Cu Kα)."), QStringLiteral("no calculated intensities"));
        else stop(QStringLiteral("Wavelength %1 Å: no absorption data.").arg(pt.l1, 0, 'f', 4), QStringLiteral("Use a scan with a Cr, Fe, Co, Cu, Mo or Ag tube."), QStringLiteral("wavelength"));
        return out;
    }

    // the calculated lines without a peak; those closer than a peak width would be seen as one
    const auto unseen = [&](const QVector<Reflection> &v) {
        QVector<Reflection> in, u;
        for (const Reflection &r : v) if (r.tth >= lo + width && r.tth <= hi - width && groupAt(r.tth) < 0) in << r;
        std::sort(in.begin(), in.end(), [](const Reflection &a, const Reflection &b) { return a.tth < b.tth; });
        double from = -1e9;
        for (const Reflection &r : in) {
            if (r.tth - from < width) u.last().intensity += r.intensity;
            else u << r, from = r.tth;
        }
        const double least = 0.05 * strongest(v);
        u.erase(std::remove_if(u.begin(), u.end(), [&](const Reflection &r) { return r.intensity <= least; }), u.end());
        return u;
    };
    // one row per group of peaks, and one per calculated line without a peak
    QVector<Row> rows(groups.size());
    for (int g = 0; g < groups.size(); ++g) rows[g] = {Vec(n, 0), groups[g].area, std::sqrt(groups[g].var), false};
    for (int i = 0; i < n; ++i)
        for (const Reflection &r : lines[i]) {
            if (r.tth < lo + width || r.tth > hi - width) continue;   // cut off by the end of the scan
            if (const int g = groupAt(r.tth); g >= 0) rows[g].c[i] += r.intensity;
        }
    const int seen = int(rows.size());
    for (int i = 0; i < n; ++i)
        for (const Reflection &r : unseen(lines[i])) {
            Row w{Vec(n, 0), limitAt(r.tth), 0, true};
            w.count = 0.5 * w.obs, w.c[i] = r.intensity;
            rows << w;
        }
    Vec s(n, 0);
    for (int i = 0; i < n; ++i) {   // start: the median over the peaks it takes part in
        Vec v;
        double top = 0;
        for (int g = 0; g < seen; ++g) top = std::max(top, rows[g].c[i]);
        for (int g = 0; g < seen; ++g) if (rows[g].c[i] > 0.05 * top) v << rows[g].obs / rows[g].c[i];
        std::sort(v.begin(), v.end());
        s[i] = v.isEmpty() ? 1e-30 : v[v.size() / 2];
    }
    Mat normal(n, Vec(n, 0));
    double chi2 = 1;
    s = fit(rows, s, -1, &normal, &chi2);

    // per phase: the lines that judge it, and their scatter
    double extra = 0;
    Vec judged(n, 0), alone(n, 0);   // alone: the scale its own line gives
    for (int g = 0; g < seen; ++g) {
        double m = 0;
        for (int i = 0; i < n; ++i) m += rows[g].c[i] * s[i];
        if (rows[g].obs > 2 * m) extra += rows[g].obs - m;   // no line of the phases there, or far more than they give
        for (int i = 0; i < n; ++i) {
            const double mine = rows[g].c[i] * s[i];
            if (mine < 0.7 * m || mine < limitAt((groups[g].from + groups[g].to) / 2)) continue;
            const double ratio = std::clamp((rows[g].obs - (m - mine)) / mine, 0.1, 10.0);
            PhaseAmount &a = out.phases[i];
            a.scatter = (std::isfinite(a.scatter) ? a.scatter : 0) + mine * std::pow(std::log(ratio), 2), ++a.lines;   // the strong lines, which set the amount, count most
            judged[i] += mine, alone[i] = s[i] * (rows[g].obs - (m - mine)) / mine;
        }
    }
    out.unexplained = extra / total;
    for (int i = 0; i < n; ++i) {
        PhaseAmount &a = out.phases[i];
        a.scatter = a.lines > 1 ? std::sqrt(a.scatter / judged[i] * a.lines / (a.lines - 1)) : NAN;
    }

    const auto beside = [&](int i, double scale) {   // the fit of the others when phase i has this scale
        QVector<Row> rest = rows;
        for (Row &r : rest) { if (!r.limit) r.obs = std::max(0.0, r.obs - scale * r.c[i]); r.c[i] = 0; }
        Vec q = fit(rest, s, -1, nullptr, nullptr);
        q[i] = scale;
        return q;
    };
    for (int i = 0; i < n; ++i)   // one line: its amount is what that line says, not what the lines under others' leave
        if (n > 1 && out.phases[i].lines == 1 && alone[i] > 0) s = beside(i, alone[i]);
    Vec w(n);
    double sum = 0;
    for (double v : s) sum += v;
    for (int i = 0; i < n; ++i) w[i] = s[i] / sum;
    // covariance of ln S: from the fit, or from leaving out one line after the other, whichever is larger
    Mat cov(n, Vec(n, 0)), jack(n, Vec(n, 0));
    Mat reg = normal;
    for (int i = 0; i < n; ++i) reg[i][i] = reg[i][i] * (1 + 1e-6) + 1e-9;
    for (int j = 0; j < n; ++j) {
        Vec e(n, 0), x;
        e[j] = 1;
        if (solve(reg, e, &x)) for (int i = 0; i < n; ++i) cov[i][j] = x[i] * std::max(1.0, chi2);
        else cov[j][j] = 1;
    }
    if (n > 1)
        for (int k = 0; k < seen; ++k) {
            if (std::all_of(rows[k].c.cbegin(), rows[k].c.cend(), [](double v) { return v <= 0; })) continue;
            const Vec q = fit(rows, s, k, nullptr, nullptr);
            Vec d(n, 0);   // without its only line a phase vanishes, which says nothing about its error
            for (int i = 0; i < n; ++i) if (out.phases[i].lines > 1) d[i] = std::log(q[i] / s[i]);
            for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) jack[i][j] += d[i] * d[j];
        }
    const auto poor = [&](int i) {   // error of ln S that a phase with poor lines has at least
        if (!out.phases[i].poor()) return 0.0;
        double e = kPoor * w[i];
        if (!out.phases[i].lines) {   // all its lines lie under others': the fit may give their intensity to either phase, so up to what its lines leave room for
            double top = 0;
            Vec v;
            for (int g = 0; g < seen; ++g) top = std::max(top, rows[g].c[i]);
            for (int g = 0; g < seen; ++g) if (rows[g].c[i] > 0.2 * top) v << rows[g].obs / rows[g].c[i];
            std::sort(v.begin(), v.end());
            if (!v.isEmpty()) {
                const double room = v[v.size() / 2];   // the median: a weak peak beside its place would make it too small
                double others = 0;   // and the others get what is left
                const Vec q = beside(i, room);
                for (int j = 0; j < n; ++j) others += j == i ? 0 : q[j];
                e = std::max(e, (room / (others + room) - w[i]) / 2);
            }
        }
        return e / std::max(1e-6, w[i] * std::max(0.2, 1 - w[i]));
    };
    double tc = 0, tj = 0;
    for (int i = 0; i < n; ++i) tc += cov[i][i], tj += jack[i][i];
    if (tj > tc) std::swap(cov, jack);
    for (int i = 0; i < n; ++i) cov[i][i] += std::max(0.0, jack[i][i] - cov[i][i]);   // for each phase the larger one
    for (int i = 0; i < n; ++i) cov[i][i] += kPhase * kPhase + std::pow(std::min(0.2, 0.01 / std::max(1e-6, w[i] * (1 - w[i]))), 2)   // about 1 wt% at least; 20 % of a small amount
                   + std::pow(0.7 * std::max(0.0, std::isfinite(out.phases[i].scatter) ? out.phases[i].scatter - 0.15 : 0.0), 2)   // texture moves all lines in range together
                   + std::pow(poor(i), 2)
                   + out.unexplained * out.unexplained;   // a line of another phase under this one's

    double mean = 0, rho = 0, worst = 0;   // absorption of the solid mixture
    for (int i = 0; i < n; ++i) mean += w[i] * out.phases[i].absorption / density(ms[found[i]].cell), rho += w[i] / density(ms[found[i]].cell);
    mean /= rho;
    if (n > 1 && std::isfinite(mean)) {
        Vec off(n);
        for (int i = 0; i < n; ++i) off[i] = (out.phases[i].absorption - mean) * kGrain, worst = std::max(worst, std::abs(off[i]) / kGrain);
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) cov[i][j] += off[i] * off[j];   // all in one direction: strong absorbers low
        if (worst * kGrain > 0.05) out.grain = 2;
    }

    // wt% and at.% as functions of ln S; errors by the derivatives, so the sums of 100 % are kept
    QVector<CellContent> cc;
    bool everyElement = true;
    for (int i : found) cc << cellContent(ms[i].cell), everyElement &= cc.last().known;
    const auto weights = [&](const Vec &t) { double z = 0; Vec v = t; for (double q : t) z += q; for (double &q : v) q *= 100 / z; return v; };
    const auto atoms = [&](const Vec &t) {
        QMap<QString, double> e;
        double z = 0;
        for (int i = 0; i < n; ++i) for (auto k = cc[i].atoms.cbegin(); k != cc[i].atoms.cend(); ++k) e[k.key()] += t[i] * k.value() / cc[i].mass, z += t[i] * k.value() / cc[i].mass;
        for (double &v : e) v *= 100 / z;
        return e;
    };
    Vec unit(n, 0);   // g/mol of a formula unit
    bool everyFormula = true;
    for (int i = 0; i < n; ++i) {
        unit[i] = unitMass(ms[found[i]].cell);
        everyFormula &= unit[i] > 0;
    }
    const auto moles = [&](const Vec &t) { double z = 0; Vec v = t; for (int i = 0; i < n; ++i) z += v[i] /= unit[i]; for (double &q : v) q *= 100 / z; return v; };
    const auto w0 = weights(s);
    const auto m0 = everyFormula ? moles(s) : Vec(n, NAN);
    QVector<Vec> dm;
    const auto e0 = everyElement ? atoms(s) : QMap<QString, double>();
    QVector<Vec> dw;
    QVector<QMap<QString, double>> de;
    for (int j = 0; j < n; ++j) {
        Vec up = s, down = s;
        up[j] *= 1.01, down[j] /= 1.01;
        const Vec a = weights(up), b = weights(down);
        Vec d(n);
        for (int i = 0; i < n; ++i) d[i] = (a[i] - b[i]) / (2 * std::log(1.01));
        dw << d;
        if (everyFormula) {
            const Vec p = moles(up), q = moles(down);
            Vec g(n);
            for (int i = 0; i < n; ++i) g[i] = (p[i] - q[i]) / (2 * std::log(1.01));
            dm << g;
        }
        if (!everyElement) continue;
        auto x = atoms(up);
        const auto y = atoms(down);
        for (auto k = x.begin(); k != x.end(); ++k) *k = (*k - y[k.key()]) / (2 * std::log(1.01));
        de << x;
    }
    const auto error = [&](const std::function<double(int)> &g) {
        double v = 0;
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) v += g(i) * g(j) * cov[i][j];
        return std::sqrt(std::max(0.0, v));
    };

    // what speaks against a number
    if (out.unexplained > 0.2) stop(QStringLiteral("%1 % of the peak intensity is not explained.").arg(100 * out.unexplained, 0, 'f', 0), QStringLiteral("Identify the other phases first."), QStringLiteral("%1 % unexplained").arg(100 * out.unexplained, 0, 'f', 0));
    else if (out.unexplained > kUnexplained) check(QStringLiteral("%1 % of the peak intensity is not explained.").arg(100 * out.unexplained, 0, 'f', 0), QStringLiteral("Look for another phase."));
    for (const PhaseAmount &a : out.phases) {
        if (a.orDiffers) check(QStringLiteral("%1 or %2: nearly the same lines.").arg(a.name, a.orElse.join(QStringLiteral(" or "))), QStringLiteral("Tell them apart by another method; the amounts are calculated for %1.").arg(a.name));
        if (n < 2) break;
        const int i = int(&a - out.phases.constData());
        const double most = std::min(100.0, w0[i] + 2 * error([&](int j) { return dw[j][i]; }));
        const QString unlike = QStringLiteral("line intensities differ from a powder's by %1 %").arg(100 * a.scatter, 0, 'f', 0), grind = QStringLiteral("Grind finer, load without pressing, measure again.");
        if (a.poor()) {   // a small phase must not cost the amounts of the others
            const QString what = QStringLiteral("%1: %2; it could be up to %3 wt%.").arg(a.name, a.lines > 1 ? unlike : a.lines ? QStringLiteral("only one usable line") : QStringLiteral("no line of its own")).arg(most, 0, 'f', 0);
            const QString todo = a.lines > 1 ? grind : QStringLiteral("Measure a wider range, or count longer.");
            if (most > kPoorStop) stop(what, todo, a.lines > 1 ? QStringLiteral("line intensities") : a.lines ? QStringLiteral("1 line only") : QStringLiteral("no line of its own"), a.name);
            else if (most > kPoorCheck) check(what, todo);
        }
        else if (a.scatter > 0.4 && w[i] > 0.1) check(QStringLiteral("%1: %2.").arg(a.name, unlike), grind);
        else if (a.lines == 2 && a.scatter > 0.2 && most > kPoorCheck) check(QStringLiteral("%1: only two usable lines.").arg(a.name), QStringLiteral("Measure a wider range."));
    }
    if (n > 1 && !std::isfinite(mean)) {
        QStringList who;
        for (const PhaseAmount &a : out.phases) if (!std::isfinite(a.absorption)) who << a.name;
        check(QStringLiteral("%1: absorption unknown, because the reference has no atoms. The ± leaves out the effect of the grain size.").arg(who.join(QStringLiteral(", "))), QStringLiteral("Use a CIF for it."));
    }
    if (n > 1 && worst * kGrain > 0.3)   // even fine powder is off by more than 30 % of the amount
        check(QStringLiteral("The phases absorb X-rays very differently: grains above 2 µm make the strong absorber come out too low."), QStringLiteral("Grind below 2 µm, or add a known amount and compare."));
    std::stable_sort(out.reasons.begin(), out.reasons.end(), [](const Amounts::Reason &a, const Amounts::Reason &b) { return a.stops > b.stops; });
    out.verdict = out.reasons.isEmpty() ? Amounts::Report : out.reasons.first().stops ? Amounts::None : Amounts::Check;

    if (out.shown()) {
        for (int i = 0; i < n; ++i) {
            out.phases[i].wt = w0[i], out.phases[i].mol = m0[i];
            if (everyFormula) out.phases[i].unitMass = unit[i];
            if (n > 1 && everyFormula) out.phases[i].sMol = error([&](int j) { return dm[j][i]; });
            if (n > 1) out.phases[i].sWt = error([&](int j) { return dw[j][i]; });
        }
        for (auto k = e0.cbegin(); k != e0.cend(); ++k) out.elements.push_back({k.key(), k.value(), n > 1 ? error([&](int j) { return de[j].value(k.key()); }) : NAN});
        // the most of each reference not found: what its lines leave room for beside the phases found. The third smallest
        // over its lines, because a phase is recognised by several
        Vec spare(seen, 0);
        QVector<bool> under(seen, false);
        for (int g = 0; g < seen; ++g) {
            double m = 0;
            for (int i = 0; i < n; ++i) m += rows[g].c[i] * s[i];
            spare[g] = std::max(0.0, rows[g].obs - m) + 2 * kStructure * m, under[g] = m > 0.5 * rows[g].obs;
        }
        for (int pass = 0; pass < 2; ++pass)
            for (const Match &m : ms) {
                if ((m.verdict == Match::Present && m.twinOf.isEmpty()) || (m.verdict == Match::Possible) != (pass == 0)) continue;
                const auto v = linesOf(m);
                const double top = strongest(v);
                QMap<int, double> onPeak;
                Vec most;
                double hidden = 0, whole = 0;
                for (const Reflection &r : v) {
                    if (r.intensity < 0.05 * top || r.tth < lo + width || r.tth > hi - width) continue;
                    whole += r.intensity;
                    if (const int g = groupAt(r.tth); g >= 0) onPeak[g] += r.intensity, hidden += under[g] ? r.intensity : 0;
                }
                const auto clear = unseen(v);
                for (const Reflection &r : clear) most << limitAt(r.tth) / r.intensity;
                for (auto g = onPeak.cbegin(); g != onPeak.cend(); ++g) most << (spare[g.key()] + limitAt(groups[g.key()].from)) / g.value();
                std::sort(most.begin(), most.end());
                double least = most.isEmpty() || hidden > 0.6 * whole ? INFINITY : 2.1 * most[std::min(2, int(most.size()) - 1)];
                double others = sum;
                bool shares = false;   // a peak with a phase found: only then can it take a part of it
                for (auto g = onPeak.cbegin(); g != onPeak.cend(); ++g) shares |= std::any_of(rows[g.key()].c.cbegin(), rows[g.key()].c.cend(), [](double x) { return x > 0; });
                if (shares && std::isfinite(least)) {   // what a fit gives the phase when it may take its share from the others, plus 2 σ
                    QVector<Row> with = rows;
                    for (int k = 0; k < with.size(); ++k) with[k].c << (k < seen ? onPeak.value(k) : 0);
                    for (const Reflection &r : clear) {
                        Row q{Vec(n + 1, 0), limitAt(r.tth), 0, true};
                        q.count = 0.5 * q.obs, q.c[n] = r.intensity;
                        with << q;
                    }
                    Vec t = s, x, e(n + 1, 0);
                    t << least, e[n] = 1;
                    Mat N(n + 1, Vec(n + 1, 0));
                    double chi = 1;
                    t = fit(with, t, -1, &N, &chi);
                    for (int i = 0; i <= n; ++i) N[i][i] = N[i][i] * (1 + 1e-6) + 1e-9;
                    if (t[n] > 0.05 * least) {
                        const double sd = solve(N, e, &x) ? std::sqrt(std::max(0.0, x[n]) * std::max(1.0, chi) + kPhase * kPhase) : INFINITY;
                        if (!(sd < 0.7)) { if (clear.size() < 3) least = INFINITY; }   // the fit cannot tell; three places without a line can
                        else if (1.4 * t[n] * (1 + 2 * sd) > least) {
                            least = 1.4 * t[n] * (1 + 2 * sd), others = 0;
                            for (int i = 0; i < n; ++i) others += t[i];
                        }
                    }
                }
                const double x = std::isfinite(least) ? 100 * least / (others + least) : INFINITY;
                out.limits.push_back({m.cell.name, QString(m.cell.formula).remove(QLatin1Char(' ')).remove(QLatin1Char('\'')), std::isfinite(least) && x < 50 ? x : NAN, m.verdict == Match::Possible, int(&m - ms.constData())});
                if (pass == 0 && m.twinOf.isEmpty() && !(x < 5)) {
                    check(QStringLiteral("%1 is possible: %2.").arg(m.cell.name, x < 50 ? QStringLiteral("up to %1 wt%").arg(num1(x)) : QStringLiteral("amount unknown")), QStringLiteral("Count longer to decide."));
                    out.verdict = Amounts::Check;
                }
            }
    }
    // light atoms scatter as the square of their electrons: badly placed and badly counted beside heavy ones
    static const QStringList light{QStringLiteral("H"), QStringLiteral("He"), QStringLiteral("Li"), QStringLiteral("Be"), QStringLiteral("B")};
    for (const CellContent &c : cc)
        for (const QString &e : light) if (c.atoms.contains(e) && !out.weak.contains(e)) out.weak << e;
    out.notes << QStringLiteral("Fixed divergence slit assumed; intensities of a scan with an automatic slit must be converted first");
    out.notes << QStringLiteral("Occupancies and displacement factors as in the structure files, not refined");
    return out;
}

}  // namespace xrd
