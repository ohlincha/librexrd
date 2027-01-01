#include "core/amount.h"
#include "core/scattering.h"

#include <QRegularExpression>
#include <algorithm>
#include <numeric>
#include <functional>

// W_i ∝ S_i (Z M V)_i with S_i on the scale I = S |F|² m LP: R. J. Hill & C. J. Howard, J. Appl. Cryst. 20 (1987) 467.
// The reference intensity ratio of a card is the same thing measured: F. H. Chung, J. Appl. Cryst. 7 (1974) 519.
// Microabsorption: G. W. Brindley, Philos. Mag. 36 (1945) 347 (contrast (µ_i - µ_mean) × grain size).
namespace xrd {
namespace {
constexpr double kStructure = 0.12;   // relative error of one line: structure model, texture, particle statistics
constexpr double kPhase = 0.08;       // relative error of a phase's scale that no scan can show (calculated I/Ic of standards against published ones)
constexpr double kUnexplained = 0.10; // above this the numbers of the phases found are not covered by the study: below it the stated uncertainty holds (500 synthetic mixtures)
constexpr double kAlone = 0.05;       // "100 %" is not said when more of the peak intensity than this lies where the only phase has no line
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
        for (const Phase &p : builtInPhases()) if (p.source.contains(QLatin1String("1000032"))) return p;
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
static double gGrain = 5;   // µm diameter: well-ground powder (micronised or careful hand grinding)
void setGrainSize(double um) { gGrain = std::isfinite(um) && um > 0 ? um : 0; }
double grainSize() { return gGrain; }
double brindleyTau(double a) {   // volume mean of exp(−a·2t) over a sphere of radius 1 (t: depth along the beam): chords of length L
    if (std::abs(a) < 1e-9) return 1;
    constexpr int n = 400;
    double s = 0, v = 0;   // v: the volume by the same sum, so that tau(0) is 1 exactly
    for (int i = 0; i < n; ++i) {
        const double u = (i + 0.5) / n, L = 2 * u;   // u = half the chord: r dr = −u du, smooth to the rim
        s += u * (-std::expm1(-2 * a * L)) / (2 * a), v += u * L;
    }
    return s / v;
}
QVector<double> brindleyFactors(const QVector<double> &mu, const QVector<double> &rho, const QVector<double> &amount) {
    const int n = int(mu.size());
    QVector<double> t(n, 1);
    if (gGrain <= 0 || n < 2) return t;
    for (int i = 0; i < n; ++i) if (!std::isfinite(mu[i]) || !(rho.value(i) > 0) || !(amount.value(i) >= 0)) return t;
    const double R = gGrain / 2 * 1e-4;   // cm
    for (int it = 0; it < 20; ++it) {
        double num = 0, den = 0;
        for (int i = 0; i < n; ++i) { const double v = amount[i] / t[i] / rho[i]; num += v * mu[i], den += v; }
        if (!(den > 0)) return QVector<double>(n, 1);
        const double mean = num / den;
        QVector<double> nt(n);
        double change = 0;
        for (int i = 0; i < n; ++i) nt[i] = brindleyTau((mu[i] - mean) * R), change = std::max(change, std::abs(nt[i] - t[i]));
        t = nt;
        if (change < 1e-7) break;
    }
    return t;
}
double linearAbsorption(const Phase &c, double wavelength) {
    const CellContent cc = cellContent(c);
    if (!cc.known || c.atoms.isEmpty() || !(cc.mass > 0)) return NAN;
    double mu = 0;
    for (auto e = cc.atoms.cbegin(); e != cc.atoms.cend(); ++e) { const Dispersion d = dispersion(e.key(), wavelength); mu += e.value() * d.mass * d.mu; }
    return mu / cc.mass * density(c);
}

// How much stronger a line is when the crystals lie with `axis` (hkl of a plane) along the normal of the sample: March (1932)
// and Dollase, J. Appl. Cryst. 19 (1986) 267; r < 1 plates, r > 1 needles, mean over the equivalent planes.
double marchDollase(const Phase &p, const Reflection &l, const std::array<double, 3> &axis, double r) {
    const double ca = std::cos(p.alpha * M_PI / 180), cb = std::cos(p.beta * M_PI / 180), cg = std::cos(p.gamma * M_PI / 180), sa = std::sin(p.alpha * M_PI / 180),
                 sb = std::sin(p.beta * M_PI / 180), sg = std::sin(p.gamma * M_PI / 180), A = sa / p.a, B = sb / p.b, C = sg / p.c;   // reciprocal axes times V, over abc
    const double g01 = A * B * (ca * cb - cg) / (sa * sb), g02 = A * C * (ca * cg - cb) / (sa * sg), g12 = B * C * (cb * cg - ca) / (sb * sg);
    const auto dot = [&](const std::array<double, 3> &x, const std::array<double, 3> &y) {
        return x[0] * y[0] * A * A + x[1] * y[1] * B * B + x[2] * y[2] * C * C + (x[0] * y[1] + x[1] * y[0]) * g01 + (x[0] * y[2] + x[2] * y[0]) * g02 + (x[1] * y[2] + x[2] * y[1]) * g12;
    };
    const std::array<double, 3> h{double(l.h), double(l.k), double(l.l)};
    const double hh = dot(h, h), aa = dot(axis, axis);
    if (!(hh > 0 && aa > 0) || p.ops.isEmpty()) return 1;
    double sum = 0;
    for (const SymOp &o : p.ops) {
        std::array<double, 3> q{};
        for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i) q[j] += h[i] * o.r[i][j];
        const double c2 = std::min(1.0, std::pow(dot(q, axis), 2) / hh / aa);
        sum += std::pow(r * r * c2 + (1 - c2) / r, -1.5);
    }
    return sum / double(p.ops.size());
}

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
        return QStringLiteral("100 % of the crystalline phases, because only one was found%1; amorphous material is not included.%2").arg(a.orDiffers ? QStringLiteral(": %1 or %2").arg(a.name, a.orElse.join(QStringLiteral(" or "))) : QString(),
            unexplained > 0.01 ? QStringLiteral(" %1 % of the peak intensity is not explained by it.").arg(100 * unexplained, 0, 'f', 0) : QString())
            + (monochromator.isEmpty() ? QString() : QLatin1Char(' ') + monochromator);
    }
    QString t = QStringLiteral("Of the crystalline phases found; amorphous material is not included. ± (1 σ)%1.").arg(std::isfinite(grain) ? QStringLiteral(" for grains up to %1 µm").arg(grain, 0, 'f', 0) : QString());
    if (!monochromator.isEmpty()) t += QLatin1Char(' ') + monochromator;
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
            QString t = number(a.wt, a.sWt) + a.mark();
            for (const PhaseAmount &b : phases) if (b.secondOf == match) {
                t += QStringLiteral(" + %1").arg(number(b.wt, b.sWt));
                *why += QStringLiteral(" The second number is that of %1 (a second cell of the same structure).").arg(b.name);
            }
            return t;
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
            *why = std::isfinite(a.wt) ? QStringLiteral("Upper limit: more than this would have been seen, in % by weight, if its lines are at most twice as wide as those found and its texture moderate") : QStringLiteral("Its lines lie under those of a phase found, or out of range: no upper limit");
            if (std::isfinite(a.absentAt)) *why += QStringLiteral(". Its strongest line is absent at %1°").arg(a.absentAt, 0, 'f', 2);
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

double monochromatorFactor(double tth, double m) {
    if (!(std::isfinite(m) && m > 0)) return 1;
    const double c2 = std::pow(std::cos(tth * M_PI / 180), 2), c2m = std::pow(std::cos(m * M_PI / 180), 2);
    return (1 + c2 * c2m) / (1 + c2m) / ((1 + c2) / 2);
}
double graphiteMonochromator(double lambda) { return lambda > 0 && lambda < 2 * 3.354 ? 2 * std::asin(lambda / (2 * 3.354)) * 180 / M_PI : NAN; }

Amounts quantify(const Pattern &pt, const QVector<Match> &ms, double minSnr, const QVector<SecondCell> &seconds, double monoTT, const QString &monoWhy) {
    Amounts out;
    const bool mono = std::isfinite(monoTT) && monoTT > 0;
    out.monoTwoTheta = mono ? monoTT : NAN, out.monochromator = monoWhy;
    const auto stop = [&](const QString &w, const QString &t, const QString &brief, const QString &phase = QString()) { out.reasons.push_back({true, w, t, brief, phase}); };
    const auto check = [&](const QString &w, const QString &t) { out.reasons.push_back({false, w, t, {}, {}}); };
    if (pt.scan.tth.size() < 20 || pt.bg.size() != pt.scan.tth.size()) return out;
    const double lo = std::min(pt.scan.tth.first(), pt.scan.tth.last()), hi = std::max(pt.scan.tth.first(), pt.scan.tth.last());

    // the lines of a phase, scaled so that area = S × intensity and weight = S (the density is divided out)
    const auto linesOf = [&](const Match &m) {
        QVector<Reflection> v = absolutePattern(m.cell, pt.l1, hi - m.shift, std::max(1.0, lo - m.shift));
        double per = density(m.cell);
        bool isCard = false;   // a card's I/Ic was measured: it stays as it was measured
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
            per = 1, isCard = true;
        }
        if (!(per > 0)) return QVector<Reflection>();
        for (Reflection &r : v) r.intensity *= (mono && !isCard ? monochromatorFactor(r.tth, monoTT) : 1) / per, r.tth += m.shift;
        return v;
    };
    const auto at = [&](double t) { return std::clamp(int((t - pt.scan.tth.first()) / pt.scan.step() + 0.5), 0, int(pt.scan.tth.size()) - 1); };
    // a match's relative line (as matched) with the monochromator's polarisation when it is calculated (a card's is measured)
    const auto relative = [&](const Match &m, const Reflection &r) { return r.intensity * (mono && !m.cell.atoms.isEmpty() ? monochromatorFactor(r.tth, monoTT) : 1); };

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
    const auto groupAt = [&](double t, double within = NAN) {   // within: how far from a group a line still counts as near it
        int best = -1;
        double away = std::isfinite(within) ? within : reach;
        for (int g = 0; g < groups.size(); ++g) {
            const double d = t < groups[g].from ? groups[g].from - t : t > groups[g].to ? t - groups[g].to : 0;
            if (d < away) away = d, best = g;
        }
        return best;
    };
    // the peak width there: the median of the five peaks nearest in 2θ (lines broaden with angle, the Kα doublet splits; the
    // median width of the whole scan made the limit at high angles too low, and a phase with many weak lines there too small)
    QVector<std::pair<double, double>> fitted;
    for (const Peak &p : pt.peaks) if (p.fitted && p.area > 0 && p.fwhm > 0) fitted.push_back({p.tth, p.fwhm});
    const auto widthAt = [&](double t) {
        if (fitted.size() < 5) return width;
        QVector<std::pair<double, double>> near = fitted;
        std::partial_sort(near.begin(), near.begin() + 5, near.end(), [&](const auto &a, const auto &b) { return std::abs(a.first - t) < std::abs(b.first - t); });
        double w5[5];
        for (int j = 0; j < 5; ++j) w5[j] = near[j].second;
        std::sort(w5, w5 + 5);
        return std::max(width, w5[2]);
    };
    const auto limitAt = [&](double t) {   // area of the weakest peak the search finds there
        const double k2 = minSnr * minSnr, f2 = pt.noise2(t), B = std::max(1.0, pt.bg[at(t)] / f2);
        return (k2 + std::sqrt(k2 * k2 + 4 * k2 * B)) / 2 * f2 * widthAt(t) * 1.3;
    };

    QVector<int> found;
    for (int i = 0; i < ms.size(); ++i) if (ms[i].verdict == Match::Present && ms[i].twinOf.isEmpty()) found << i;
    const int n = int(found.size());
    if (!n) stop(QStringLiteral("No phase identified."), QStringLiteral("Add references for the phases you expect."), QStringLiteral("no phase"));
    QVector<QVector<Reflection>> lines;
    QStringList noScale;
    static const QRegularExpression cod(QStringLiteral("COD (\\d{7})"));
    for (int i : found) {
        const Phase &c = ms[i].cell;
        PhaseAmount a;
        a.match = i, a.name = c.name, a.formula = QString(c.formula).remove(QLatin1Char(' ')).remove(QLatin1Char('\'')), a.cod = cod.match(c.source).captured(1);
        lines << linesOf(ms[i]);
        for (const SecondCell &c2 : seconds)   // its lines and those of the second cell together are what the peaks hold
            if (c2.match == i && c2.state == SecondCell::Found) {
                QVector<Reflection> both;
                for (const bool other : {false, true}) {
                    Match m = ms[i];
                    const auto &q = other ? c2.cell : c2.main;
                    m.cell.a = q[0], m.cell.b = q[1], m.cell.c = q[2], m.shift = std::isfinite(c2.offset) ? c2.offset : m.shift;
                    for (Reflection r : linesOf(m)) r.intensity *= other ? c2.share : 1 - c2.share, both << r;
                }
                std::sort(both.begin(), both.end(), [](const Reflection &x, const Reflection &y) { return x.tth < y.tth; });
                lines.last() = both;
            }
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
                for (int k = 0; k < m.refl.size() && k < m.peakOf.size(); ++k) if (m.peakOf[k] >= 0) calc[m.peakOf[k]] += relative(m, m.refl[k]);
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
                    const double I = relative(x, r);
                    if (I < 5) continue;
                    all += I;
                    if (std::any_of(y.refl.cbegin(), y.refl.cend(), [&](const Reflection &q) { return relative(y, q) >= 2 && std::abs(q.tth + y.shift - r.tth - x.shift) < 0.12; })) in += I;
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
    // the same where the scan rises above the background without a peak of its own in the list (a shoulder on the flank of a
    // strong line is not found as a peak): the intensity there could all be the phase's. Only within three widths of a peak, where
    // the search cannot separate a shoulder; the phases found could take over the rest (scale, width, texture)
    const auto limitNear = [&](double t) {
        double y = 0, bg = 0;
        int k = 0;
        for (int i = at(t - 0.5 * width); i <= at(t + 0.5 * width); ++i) y += pt.scan.counts[i], bg += pt.bg[i], ++k;
        y /= k, bg /= k;
        const double rise = y - bg - 2 * std::sqrt(pt.noise2(t) * std::max(1.0, y) / k);
        return limitAt(t) + (groupAt(t, 3 * width) >= 0 ? std::max(0.0, rise) * width * 1.3 : 0.0);
    };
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
    // a possible phase: the amount its lines found give, if it is there. Its scale (area / calculated intensity) on the groups
    // of peaks where it has lines and the others leave most of the area (the median over them); left[g]: the area left there
    const auto ifThere = [&](const QMap<int, double> &on, const std::function<double(int)> &left, const std::function<bool(int)> &own) {
        Vec v;
        for (auto g = on.cbegin(); g != on.cend(); ++g) if (g.value() > 0 && own(g.key())) v << left(g.key()) / g.value();
        if (v.isEmpty()) return double(NAN);
        std::sort(v.begin(), v.end());
        return v.size() % 2 ? v[v.size() / 2] : (v[v.size() / 2 - 1] + v[v.size() / 2]) / 2;
    };
    // texture the limits allow for: plates and needles along the usual directions, moderate March–Dollase numbers
    static const std::array<double, 3> kTexAxes[] = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}, {1, 0, 1}, {1, 1, 1}};
    static const double kTexRs[] = {0.5, 2.0};
    if (!n) {
        // nothing found: the peaks belong to a phase not in the library, of unknown weight. The most of each reference its clear
        // lines leave room for (the third smallest over them, as beside phases found), against the peaks taken as a phase
        // that scatters as strongly per gram as that reference
        for (int pass = 0; pass < 2; ++pass)
            for (const Match &m : ms) {
                if (!m.twinOf.isEmpty() || (m.verdict == Match::Possible) != (pass == 0)) continue;
                const auto v = linesOf(m);
                const double top = strongest(v);
                double hidden = 0, whole = 0;
                for (const Reflection &r : v) {
                    if (r.intensity < 0.05 * top || r.tth < lo + width || r.tth > hi - width) continue;
                    whole += r.intensity, hidden += groupAt(r.tth) >= 0 ? r.intensity : 0;
                }
                const auto clear = unseen(v);
                double gone = NAN, high = 0;
                for (const Reflection &r : clear) if (r.intensity > high && r.intensity > 0.3 * top) high = r.intensity, gone = r.tth;
                QMap<int, double> on;   // its calculated intensity on each group of peaks (as it is, without texture)
                for (const Reflection &r : v)
                    if (r.intensity >= 0.05 * top && r.tth >= lo + width && r.tth <= hi - width) if (const int g = groupAt(r.tth); g >= 0) on[g] += r.intensity;
                double x = hidden > 0.6 * whole || !(whole > 0) ? INFINITY : 0;
                // as it is, and with a moderate plate or needle along each direction (as beside phases found): the highest
                for (int k = 0; k <= 2 * 6 && std::isfinite(x); ++k) {
                    const auto md = [&](const Reflection &r) { return k ? marchDollase(m.cell, r, kTexAxes[(k - 1) / 2], kTexRs[(k - 1) % 2]) : 1.0; };
                    Vec most;
                    for (const Reflection &r : clear) most << limitNear(r.tth) / (r.intensity * md(r));
                    std::sort(most.begin(), most.end());
                    const double least = most.isEmpty() ? INFINITY : 2.1 * most[std::min(2, int(most.size()) - 1)];
                    QMap<int, double> onK;
                    for (const Reflection &r : v)
                        if (r.intensity >= 0.05 * top && r.tth >= lo + width && r.tth <= hi - width) if (const int g = groupAt(r.tth); g >= 0) onK[g] += r.intensity * md(r);
                    // at the most it may have, it takes its share of the peaks where it has lines: the rest is the other phase's
                    double taken = 0;
                    if (std::isfinite(least)) for (auto g = onK.cbegin(); g != onK.cend(); ++g) taken += std::min(groups[g.key()].area, least * g.value());
                    const double rest = (total - taken) / whole;
                    x = std::max(x, std::isfinite(least) ? 100 * least / (std::max(rest, 0.0) + least) : INFINITY);
                }
                PhaseLimit lim{m.cell.name, QString(m.cell.formula).remove(QLatin1Char(' ')).remove(QLatin1Char('\'')), x < 50 ? x : NAN, m.verdict == Match::Possible, int(&m - ms.constData()), gone};
                if (pass == 0) {   // if it is there: its scale from its peaks, the other peaks a phase that scatters as strongly per gram
                    const double S = ifThere(on, [&](int g) { return groups[g].area; }, [](int) { return true; });
                    double mine = 0;
                    for (auto g = on.cbegin(); g != on.cend(); ++g) mine += std::min(groups[g.key()].area, S * g.value());
                    const double others = (total - mine) / whole;
                    if (S > 0 && others > 0) {   // more than the limit: the lines found and those missing contradict each other
                        const double y = 100 * S / (S + others);
                        if (y > x) lim.clash = true;   // x is infinite when no missing line limits it
                        else lim.ifPresent = y;
                    }
                }
                out.limits.push_back(lim);
            }
        if (std::any_of(out.limits.cbegin(), out.limits.cend(), [](const PhaseLimit &l) { return std::isfinite(l.wt) || std::isfinite(l.ifPresent) || l.clash; }))
            out.limitsBasis = QStringLiteral("beside the phase not in the library that gives the peaks, taken to scatter X-rays as strongly per gram as each reference "
                                             "(it may differ a few times)");
        return out;
    }
    // one row per group of peaks, and one per calculated line without a peak
    const int seen = int(groups.size());
    const auto rowsOf = [&](const QVector<QVector<Reflection>> &all) {
        QVector<Row> v(seen);
        for (int g = 0; g < seen; ++g) v[g] = {Vec(n, 0), groups[g].area, std::sqrt(groups[g].var), false};
        for (int i = 0; i < n; ++i)
            for (const Reflection &r : all[i]) {
                if (r.tth < lo + width || r.tth > hi - width) continue;   // cut off by the end of the scan
                if (const int g = groupAt(r.tth); g >= 0) v[g].c[i] += r.intensity;
            }
        // a line without a peak may sit on the flank of another or under its Kα2 (corundum 300 under zincite 112's Kα2): the
        // rise of the scan there counts in its limit, else such a line pulls its phase down
        for (int i = 0; i < n; ++i)
            for (const Reflection &r : unseen(all[i])) {
                Row w{Vec(n, 0), limitNear(r.tth), 0, true};
                w.count = 0.5 * w.obs, w.c[i] = r.intensity;
                v << w;
            }
        return v;
    };
    const auto start = [&](const QVector<Row> &rows) {   // the median over the peaks a phase takes part in
        Vec s(n, 0);
        for (int i = 0; i < n; ++i) {
            Vec v;
            double top = 0;
            for (int g = 0; g < seen; ++g) top = std::max(top, rows[g].c[i]);
            for (int g = 0; g < seen; ++g) if (rows[g].c[i] > 0.05 * top) v << rows[g].obs / rows[g].c[i];
            std::sort(v.begin(), v.end());
            s[i] = v.isEmpty() ? 1e-30 : v[v.size() / 2];
        }
        return s;
    };
    const auto misfit = [&](const QVector<Row> &rows, const Vec &s, int only) {   // mean square of ln(observed / calculated), by strength, over the peaks that are mostly phase `only`'s
        double q = 0, z = 0;
        for (int g = 0; g < seen; ++g) {
            double m = 0;
            for (int i = 0; i < n; ++i) m += rows[g].c[i] * s[i];
            const double mine = rows[g].c[only] * s[only];
            if (mine < 0.7 * m || mine < limitAt((groups[g].from + groups[g].to) / 2)) continue;
            q += mine * std::pow(std::log(std::clamp((rows[g].obs - (m - mine)) / mine, 0.1, 10.0)), 2), z += mine;
        }
        return z > 0 ? std::sqrt(q / z) : INFINITY;
    };
    QVector<Row> rows = rowsOf(lines);
    Mat normal(n, Vec(n, 0));
    double chi2 = 1;
    Vec s = fit(rows, start(rows), -1, &normal, &chi2);
    // preferred orientation: one direction and one number for a phase whose lines do not have a powder's intensities
    for (int round = 0; round < n && n > 1; ++round) {
        int worst = -1;
        double most = 0.35;
        for (int i = 0; i < n; ++i) {
            if (!out.phases[i].texture.isEmpty() || ms[found[i]].cell.ops.isEmpty() || ms[found[i]].cell.atoms.isEmpty()) continue;
            const double q = misfit(rows, s, i);
            if (std::isfinite(q) && q > most) most = q, worst = i;
        }
        if (worst < 0) break;
        PhaseAmount &a = out.phases[worst];
        a.texture = QStringLiteral("-");   // tried
        const Phase &cell = ms[found[worst]].cell;
        const QVector<Reflection> plain = lines[worst];
        struct Tried { std::array<double, 3> axis{}; double r = 1, chi = INFINITY, share = 0; int rank = 2; };
        const auto attempt = [&](const std::array<double, 3> &axis, double r, Tried *t) {
            QVector<QVector<Reflection>> all = lines;
            for (Reflection &l : all[worst]) l.intensity *= marchDollase(cell, l, axis, r);
            const QVector<Row> v = rowsOf(all);
            double c = 0;
            const Vec q = fit(v, start(v), -1, nullptr, &c);
            if (c < t->chi) t->chi = c, t->r = r, t->axis = axis, t->share = q[worst] / std::accumulate(q.cbegin(), q.cend(), 0.0);
        };
        static const std::array<double, 3> axes[] = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}, {1, 0, 1}, {1, 1, 1}, {1, 0, 4}};
        const double shortest = std::min({cell.a, cell.b, cell.c});
        double widest = 0;   // the planes farthest apart: the face of a plate
        for (const auto &x : axes) widest = std::max(widest, cell.d(int(x[0]), int(x[1]), int(x[2])));
        // for each direction the best plate (r < 1) and the best needle (r > 1)
        QVector<Tried> tried;
        for (const auto &x : axes)
            for (const bool plate : {true, false}) {
                Tried t;
                // (two arrays, not a choice between two initializer lists: their elements end with the full expression)
                static const QVector<double> plates{0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9}, needles{1.15, 1.35, 1.6, 2.0, 2.5, 3.2};
                for (double r : plate ? plates : needles) attempt(x, r, &t);
                const double r0 = t.r;
                for (double f : {0.92, 0.95, 0.98, 1.02, 1.05, 1.08}) attempt(x, r0 * f, &t);
                if (plate && cell.d(int(x[0]), int(x[1]), int(x[2])) > 0.999 * widest && cell.system != QLatin1String("cubic")) t.rank = 0;
                const QString name = QStringLiteral("%1%2%3").arg(x[0]).arg(x[1]).arg(x[2]);   // the plane across the shortest axis
                const QString across = cell.c <= 1.001 * shortest ? QStringLiteral("001") : cell.system == QLatin1String("hexagonal") ? QStringLiteral("110") : cell.a <= 1.001 * shortest ? QStringLiteral("100") : QStringLiteral("010");
                if (!plate && name == across && cell.system != QLatin1String("cubic")) t.rank = 1;
                tried << t;
            }
        double least = INFINITY;
        for (const Tried &t : tried) least = std::min(least, t.chi);
        if (!(least < 0.6 * chi2)) continue;
        // directions that describe the lines as well: the face of a plate or the axis of a needle is taken before the others, and the ± covers them all
        const double enough = std::min(0.6 * chi2, std::max(1.25 * least, least + 0.3));
        const Tried *best = nullptr;
        double low = INFINITY, high = 0;
        for (const Tried &t : tried) {
            if (t.chi > enough) continue;
            low = std::min(low, t.share), high = std::max(high, t.share);
            if (!best || t.rank < best->rank || (t.rank == best->rank && t.chi < best->chi)) best = &t;
        }
        const double before = s[worst] / std::accumulate(s.cbegin(), s.cend(), 0.0);
        for (Reflection &l : lines[worst]) l.intensity *= marchDollase(cell, l, best->axis, best->r);
        rows = rowsOf(lines), s = fit(rows, start(rows), -1, &normal, &chi2);
        a.texture = QStringLiteral("%1%2%3").arg(best->axis[0]).arg(best->axis[1]).arg(best->axis[2]), a.march = best->r;
        a.moved = std::max({0.5 * std::abs(std::log(best->share / before)), std::log(high / best->share), std::log(best->share / low)});
        a.textureFactor = best->share / before, a.marchEdge = best->r < 0.21 || best->r > 3.1;
    }
    for (PhaseAmount &a : out.phases) if (a.texture == QLatin1String("-")) a.texture.clear();

    // per phase: the lines that judge it, and their scatter
    double extra = 0, nowhere = 0;
    Vec beyond(n, 0);   // peak area on lines of its own that its amount does not give
    Vec judged(n, 0), alone(n, 0);   // alone: the scale its own line gives
    for (int g = 0; g < seen; ++g) {
        double m = 0;
        for (int i = 0; i < n; ++i) m += rows[g].c[i] * s[i];
        if (m < 0.1 * rows[g].obs) nowhere += rows[g].obs - m;   // no line of the phases there
        else if (rows[g].obs > 2 * m) extra += rows[g].obs - m;   // far more than they give
        for (int i = 0; i < n; ++i) {
            const double mine = rows[g].c[i] * s[i];
            if (mine < 0.7 * m || mine < limitAt((groups[g].from + groups[g].to) / 2)) continue;
            const double ratio = std::clamp((rows[g].obs - (m - mine)) / mine, 0.1, 10.0);
            PhaseAmount &a = out.phases[i];
            a.scatter = (std::isfinite(a.scatter) ? a.scatter : 0) + mine * std::pow(std::log(ratio), 2), ++a.lines;   // the strong lines, which set the amount, count most
            if (rows[g].obs > 2 * m) beyond[i] += rows[g].obs - m;
            judged[i] += mine, alone[i] = s[i] * (rows[g].obs - (m - mine)) / mine;
        }
    }
    out.unexplained = (extra + nowhere) / total, out.tooStrong = extra / total;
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
    // microabsorption (Brindley) is not applied here: on the weighed round robin it makes this method worse (see docs/rietveld.md)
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
                   + std::pow(poor(i), 2) + std::pow(out.phases[i].moved, 2)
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
    for (int i : found)   // a foil or sheet, recognised by its line positions only: its line intensities give no amount
        if (ms[i].texFamily == 4)
            stop(QStringLiteral("%1: its line intensities are far from a powder's (a rolled foil or sheet); recognised by the positions of its lines. "
                                "No amount can be had from them, nor for the other phases beside it.").arg(ms[i].cell.name),
                 QStringLiteral("Measure the material without its foil, or as a powder."), QStringLiteral("foil or sheet"), ms[i].cell.name);
    const double elsewhere = out.unexplained - out.tooStrong;
    const auto pc = [](double v) { return QString::number(100 * v, 'f', 0); };
    const QString there = QStringLiteral("%1 % of the peak intensity lies where the phases found have no line.").arg(pc(elsewhere));
    const QString more = QStringLiteral("%1 % of the peak intensity is on lines of the phases found, but beyond what their amounts give there: preferred orientation, coarse grains, or a phase under these lines.").arg(pc(out.tooStrong));
    if (out.unexplained > kUnexplained) {
        const bool off = elsewhere >= out.tooStrong;   // the larger of the two is the one to say
        const QString w = off ? there : more, t = off ? QStringLiteral("Look for another phase.") : QStringLiteral("Grind finer, load without pressing, measure again.");
        if (out.unexplained > 0.2) stop(w, t, off ? QStringLiteral("%1 % not at their lines").arg(pc(elsewhere)) : QStringLiteral("line intensities"));
        else check(w, t);
    }
    if (n == 1 && elsewhere > kAlone && out.unexplained <= 0.2)
        stop(there, QStringLiteral("Look for another phase: one phase alone does not make 100 % here."), QStringLiteral("%1 % not at its lines").arg(pc(elsewhere)));
    for (const SecondCell &c2 : seconds) {
        const int i = int(found.indexOf(c2.match));
        if (i < 0) continue;
        const QString name = out.phases[i].name;
        if (c2.state == SecondCell::Suspected)
            stop(QStringLiteral("%1: its lines are asymmetric or doubled, as from a second %1 with another cell (about %2); the share of it is not fixed.").arg(name, c2.cellText()),
                 QStringLiteral("Measure with narrower lines (finer slit, smaller step), up to a higher angle."), QStringLiteral("a second cell"), name);
        else check(QStringLiteral("A second %1 with another cell (%2): the same structure, but another composition. The element percentages take it as %1.").arg(name, c2.cellText()),
                   QStringLiteral("Determine its composition from the cell or by another method."));
    }
    for (const PhaseAmount &a : out.phases) {
        if (a.orDiffers) check(QStringLiteral("%1 or %2: nearly the same lines.").arg(a.name, a.orElse.join(QStringLiteral(" or "))), QStringLiteral("Tell them apart by another method; the amounts are calculated for %1.").arg(a.name));
        if (n < 2) break;
        const int i = int(&a - out.phases.constData());
        const double most = std::min(100.0, w0[i] + 2 * error([&](int j) { return dw[j][i]; }));
        const QString unlike = QStringLiteral("line intensities differ from a powder's by %1 %").arg(100 * a.scatter, 0, 'f', 0), grind = QStringLiteral("Grind finer, load without pressing, measure again.");
        if (beyond[i] > 1.5 * judged[i] && a.lines > 1)   // the fit has given it up: a textured phase nearly without the lines it should have
            stop(QStringLiteral("%1: its own lines are far stronger than an amount that fits them all gives.").arg(a.name), grind, QStringLiteral("line intensities"), a.name);
        // before the poor-line policy: a minor phase with few lines must not escape it
        else if (!a.texture.isEmpty() && (a.marchEdge || a.textureFactor > 3 || a.textureFactor < 1.0 / 3))   // the amount is the texture model's, not the scan's
            stop(QStringLiteral("%1: so strongly textured (March–Dollase, direction %2, r = %3%4) that its share changes by a factor of %5 with the correction. "
                                "Its amount is not reliable, from peak areas or from a Rietveld refinement: a foil or plates lying flat are no powder.")
                     .arg(a.name, a.texture).arg(a.march, 0, 'f', 2).arg(a.marchEdge ? QStringLiteral(", at the end of the range tried") : QString())
                     .arg(std::max(a.textureFactor, 1 / a.textureFactor), 0, 'f', 1),
                 QStringLiteral("Grind (or scrape a coating off its foil), load as a loose powder, measure again."), QStringLiteral("texture"), a.name);
        else if (a.poor()) {   // a small phase must not cost the amounts of the others
            const QString what = QStringLiteral("%1: %2; it could be up to %3 wt%.").arg(a.name, a.lines > 1 ? unlike : a.lines ? QStringLiteral("only one usable line") : QStringLiteral("no line of its own")).arg(most, 0, 'f', 0);
            // a Rietveld refinement fits the whole profile, the overlapped lines too: there its amount is determined
            const QString todo = a.lines > 1 ? grind : QStringLiteral("Refine by Rietveld with its structure (it uses the overlapped lines too), or measure a wider range and count longer.");
            if (most > kPoorStop) stop(what, todo, a.lines > 1 ? QStringLiteral("line intensities") : a.lines ? QStringLiteral("1 line only") : QStringLiteral("no line of its own"), a.name);
            else if (most > kPoorCheck) check(what, todo);
        }
        else if (!a.texture.isEmpty()) check(QStringLiteral("%1: corrected for preferred orientation (March–Dollase, direction %2, r = %3); the ± includes half of the change, and other directions that fit as well.").arg(a.name, a.texture).arg(a.march, 0, 'f', 2), grind);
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
        Vec spare(seen, 0), left(seen, 0);
        QVector<bool> under(seen, false);
        for (int g = 0; g < seen; ++g) {
            double m = 0;
            for (int i = 0; i < n; ++i) m += rows[g].c[i] * s[i];
            spare[g] = std::max(0.0, rows[g].obs - m) + 2 * kStructure * m, under[g] = m > 0.5 * rows[g].obs, left[g] = std::max(0.0, rows[g].obs - m);
        }
        // the same from the counts at the places of its lines where nothing else is: what is there, plus 2 σ of the counts, of the
        // background, and of the intensity of a single line; the more such lines, the lower
        const double step = std::abs(pt.scan.step());
        // Taken as the most over the ways the phase may differ from its reference: texture (plates or needles along the
        // usual directions) moves intensity between lines, and a cell up to 0.5 % apart moves each line within its window.
        // texture the limits allow for: plates and needles along the usual directions, March–Dollase numbers moderate and as
        // strong as the texture correction goes
        static const std::array<double, 3> kAxes[] = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}, {1, 0, 1}, {1, 1, 1}};
        static const double kRs[] = {0.5, 2.0, 0.2, 3.2};
        const auto room = [&](const QVector<Reflection> &clear, double top, const Phase &cell) {
            double most = 0;
            for (const Reflection &r : clear) top = std::max(top, r.intensity);   // split lines, taken together
            for (const double half : {1.0, 2.0}) {   // lines as wide as those found, and twice as wide
                struct Seen { double area, sd; const Reflection *r; };
                QVector<Seen> seen;
                for (const Reflection &r : clear) {
                    if (r.intensity < 0.1 * top) continue;
                    const double in0 = half * width, out0 = 1.8 * in0, out1 = 3.2 * in0;
                    const double reach = 0.01 * std::tan(r.tth * M_PI / 360) * 180 / M_PI;   // 0.5 % in d
                    double area = -INFINITY, sd = 0;
                    for (double c = r.tth - reach; c <= r.tth + reach + 1e-9; c += std::max(0.5 * in0, reach > 0 ? reach / 8 : 1.0)) {
                        double net = 0, var = 0, left = 0, right = 0;
                        int in = 0, nl = 0, nr = 0;
                        if (std::any_of(groups.cbegin(), groups.cend(), [&](const Group &g) { return c > g.from - in0 - 1.5 * width && c < g.to + in0 + 1.5 * width; })) { area = INFINITY; break; }
                        for (int k = at(c - out1); k <= at(c + out1); ++k) {
                            const double t = pt.scan.tth[k] - c, y = pt.scan.counts[k];
                            if (std::abs(t) <= in0) net += y, var += pt.noise2(pt.scan.tth[k]) * std::max(1.0, y), ++in;
                            else if (std::abs(t) >= out0 && std::none_of(groups.cbegin(), groups.cend(), [&](const Group &g) { return pt.scan.tth[k] > g.from - width && pt.scan.tth[k] < g.to + width; }))
                                (t < 0 ? left : right) += y, ++(t < 0 ? nl : nr);   // the background beside it, not on a line of another
                        }
                        if (in < 4 || nl < 3 || nr < 3) { area = INFINITY; break; }
                        // a flank of another line on one side lifts the mean there: the lower side is the background
                        const double base = std::min({left / nl, right / nr, (left / nl + right / nr) / 2}), part = 0.6;
                        const double here = (net - in * base) * step / part;
                        if (here > area) area = here, sd = std::sqrt(var * (1 + double(in) / std::min(nl, nr)) + std::pow(0.01 * in * base, 2)) * step / part;
                    }
                    if (std::isfinite(area)) seen.push_back({area, sd, &r});
                }
                for (int k = 0; k <= 4 * 6; ++k) {   // none, then each plate and needle along each direction
                    const auto md = [&](const Reflection &r) { return k ? marchDollase(cell, r, kAxes[(k - 1) / 4], kRs[(k - 1) % 4]) : 1.0; };
                    double a = 0, b = 0, used = 0, high = 0;
                    for (const Reflection &r : clear) high = std::max(high, r.intensity * md(r));
                    for (const Seen &x : seen) {
                        const double i = x.r->intensity * md(*x.r);
                        const double w = i * i / (x.sd * x.sd);   // a line that is there must not count less than one that is not
                        a += std::max(0.0, x.area) / i * w, b += w, used += i;   // a background lifted at one line must not take from another
                    }
                    // three lines at least; each width and each texture must have its say
                    if (!(b > 0) || used < 0.4 * high || seen.size() < 3) return double(INFINITY);
                    most = std::max(most, (std::max(0.0, a / b) + 2.5 / std::sqrt(b)) * (1.5 + 0.5 * std::clamp(2 - used / high, 0.0, 1.0)));
                }
            }
            return most;
        };
        // a phase of the same structure type as one found, with a cell a few per cent apart: its fit may have moved its lines onto
        // those of the phase found. Its lines are also taken where the displacement of that phase puts them
        const auto kin = [&](const Match &m) {
            for (int i : found) {
                const Phase &p = ms[i].cell, &q = m.cell;
                if (p.system == q.system && p.ops.size() == q.ops.size() && p.atoms.size() == q.atoms.size() && std::abs(p.a / q.a - 1) < 0.06 &&
                    std::abs(p.b / q.b - 1) < 0.06 && std::abs(p.c / q.c - 1) < 0.06) return ms[i].shift;
            }
            return m.shift;
        };
        for (int pass = 0; pass < 2; ++pass)
            for (const Match &m : ms) {
                if ((m.verdict == Match::Present && m.twinOf.isEmpty()) || (m.verdict == Match::Possible) != (pass == 0)) continue;
                // its lines where the phases found put them (one displacement for the whole sample), and where its own fit put them:
                // the higher limit of the two
                double x = -1, absent = NAN, maybe = NAN;
                for (const double shift : {m.shift, kin(m)}) {
                    if (shift != m.shift && !(std::abs(shift - m.shift) > 0.02)) continue;
                    Match mm = m;
                    mm.shift = shift;
                    const auto v = linesOf(mm);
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
                    double least = 0;
                    for (int k = 0; k <= 2 * 6; ++k) {   // as it is, and with a moderate plate or needle along each direction: the highest
                        const auto md = [&](const Reflection &r) { return k ? marchDollase(mm.cell, r, kAxes[(k - 1) / 2], kRs[(k - 1) % 2]) : 1.0; };
                        QMap<int, double> on;
                        for (const Reflection &r : v)
                            if (r.intensity >= 0.05 * top && r.tth >= lo + width && r.tth <= hi - width) if (const int g = groupAt(r.tth); g >= 0) on[g] += r.intensity * md(r);
                        most.clear();
                        for (const Reflection &r : clear) most << limitNear(r.tth) / (r.intensity * md(r));
                        for (auto g = on.cbegin(); g != on.cend(); ++g) most << (spare[g.key()] + limitAt(groups[g.key()].from)) / g.value();
                        std::sort(most.begin(), most.end());
                        least = std::max(least, most.isEmpty() || hidden > 0.6 * whole ? INFINITY : 2.1 * most[std::min(2, int(most.size()) - 1)]);
                    }
                    if (pass == 0 && shift == m.shift)   // if it is there: from its peaks the phases found leave most of
                        if (const double S = ifThere(onPeak, [&](int g) { return left[g]; }, [&](int g) { return !under[g]; }); S > 0) maybe = 100 * S / (sum + S);
                    double others = sum;
                    bool shares = false;   // a peak with a phase found: only then can it take a part of it
                    for (auto g = onPeak.cbegin(); g != onPeak.cend(); ++g) shares |= std::any_of(rows[g.key()].c.cbegin(), rows[g.key()].c.cend(), [](double x) { return x > 0; });
                    if (shares && std::isfinite(least)) {   // what a fit gives the phase when it may take its share from the others, plus 2 σ
                        QVector<Row> with = rows;
                        for (int k = 0; k < with.size(); ++k) with[k].c << (k < seen ? onPeak.value(k) : 0);
                        for (const Reflection &r : clear) {
                            Row q{Vec(n + 1, 0), limitNear(r.tth), 0, true};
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
                    double gone = NAN, high = 0;   // its strongest line that is not there
                    for (const Reflection &r : clear) if (r.intensity > high && r.intensity > 0.3 * top) high = r.intensity, gone = r.tth;
                    if (const double q = !std::isfinite(least) ? INFINITY : room(clear, top, mm.cell); q < least) least = q, others = sum;   // not where the lines lie under others
                    const double y = std::isfinite(least) ? 100 * least / (others + least) : INFINITY;
                    if (!(y <= x)) x = y, absent = gone;
                }
                out.limits.push_back({m.cell.name, QString(m.cell.formula).remove(QLatin1Char(' ')).remove(QLatin1Char('\'')), x < 50 ? x : NAN, m.verdict == Match::Possible, int(&m - ms.constData()), absent,
                                      std::isfinite(maybe) && !(maybe > x) ? maybe : NAN, std::isfinite(maybe) && maybe > x});
                if (pass == 0 && m.twinOf.isEmpty() && !(x < 5)) {
                    const double y = out.limits.last().ifPresent;
                    check(QStringLiteral("%1 is possible: %2%3.").arg(m.cell.name, x < 50 ? QStringLiteral("up to %1 wt%").arg(num1(x)) : QStringLiteral("amount unknown"),
                                                                    std::isfinite(y) ? QStringLiteral("; if present, about %1 wt% from its lines found").arg(num1(y))
                                                                    : out.limits.last().clash ? QStringLiteral("; its lines found would give more than its missing lines allow: they do not fit together") : QString()),
                          QStringLiteral("Count longer to decide."));
                    out.verdict = Amounts::Check;
                }
            }
    }
    if (out.shown())
        for (const SecondCell &c2 : seconds) {
            const int i = int(found.indexOf(c2.match));
            if (i < 0 || c2.state != SecondCell::Found) continue;
            PhaseAmount &a = out.phases[i], b = a;
            b.match = -1, b.secondOf = c2.match, b.cell = c2.cell, b.sCell = c2.sCell, b.cod.clear(), b.orElse.clear(), b.texture.clear(), b.lines = c2.lines;
            b.name = QStringLiteral("%1, second cell (%2)").arg(a.name, c2.cellText());
            const auto part = [&](double v, double s, double q) { return std::hypot(std::isfinite(s) ? s * q : 0, v * c2.sShare); };
            b.sWt = part(a.wt, a.sWt, c2.share), b.wt = a.wt * c2.share, b.sMol = part(a.mol, a.sMol, c2.share), b.mol = a.mol * c2.share;
            a.sWt = part(a.wt, a.sWt, 1 - c2.share), a.wt *= 1 - c2.share, a.sMol = part(a.mol, a.sMol, 1 - c2.share), a.mol *= 1 - c2.share;
            a.cell = c2.main, a.sCell = c2.sMain;   // the cell of the first set beside the second: the refined one leans towards both
            out.phases << b;
        }
    // light atoms scatter as the square of their electrons: badly placed and badly counted beside heavy ones
    static const QStringList light{QStringLiteral("H"), QStringLiteral("He"), QStringLiteral("Li"), QStringLiteral("Be"), QStringLiteral("B")};
    for (const CellContent &c : cc)
        for (const QString &e : light) if (c.atoms.contains(e) && !out.weak.contains(e)) out.weak << e;
    out.notes << (pt.scan.converted() ? QStringLiteral("Variable divergence slit: intensities divided by sin θ, as with a fixed slit")
                  : pt.scan.slit == Scan::SlitFixed ? QStringLiteral("Fixed divergence slit, as the file says")
                  : QStringLiteral("Fixed divergence slit assumed; intensities of a scan with an automatic slit must be converted first"));
    out.notes << QStringLiteral("Occupancies and displacement factors as in the structure files, not refined");
    if (std::any_of(out.limits.cbegin(), out.limits.cend(), [](const PhaseLimit &l) { return std::isfinite(l.wt) || std::isfinite(l.ifPresent) || l.clash; }))
        out.notes << QStringLiteral("Upper limits of phases not found: for lines at most twice as wide as those of the phases found and moderate texture (March–Dollase r 0.5 to 2); a phase of very small crystallites or strong texture may be more");
    return out;
}

}  // namespace xrd
