#include "core/phase.h"
#include "core/scattering.h"

#include <QFile>
#include <QFileInfo>
#include <QHash>
#include <QRegularExpression>
#include <algorithm>
#include <complex>

namespace xrd {
namespace {
constexpr double kPi = 3.14159265358979323846, kDeg = kPi / 180;

// ---------- CIF tokens: quoted strings, ;text fields;, loops; comments dropped
QStringList tokens(const QString &text) {
    QStringList out;
    const QStringList lines = text.split(QLatin1Char('\n'));
    for (int i = 0; i < lines.size(); ++i) {
        QString l = lines[i];
        if (l.endsWith(QLatin1Char('\r'))) l.chop(1);
        if (l.startsWith(QLatin1Char(';'))) {   // text field up to a line starting with ';'
            QString f = l.mid(1);
            while (++i < lines.size() && !lines[i].startsWith(QLatin1Char(';'))) f += QLatin1Char('\n') + lines[i];
            out << QStringLiteral("\x01") + f;    // marked as a value, never a tag
            continue;
        }
        int k = 0;
        const int n = l.size();
        while (k < n) {
            while (k < n && l[k].isSpace()) ++k;
            if (k >= n || l[k] == QLatin1Char('#')) break;
            if (l[k] == QLatin1Char('\'') || l[k] == QLatin1Char('"')) {   // ends at the quote followed by a space
                const QChar q = l[k];
                int e = k + 1;
                while (e < n && !(l[e] == q && (e + 1 == n || l[e + 1].isSpace()))) ++e;
                out << QStringLiteral("\x01") + l.mid(k + 1, e - k - 1);
                k = e + 1;
            } else {
                int e = k;
                while (e < n && !l[e].isSpace()) ++e;
                out << l.mid(k, e - k);
                k = e;
            }
        }
    }
    return out;
}

double num(const QString &v, bool *ok = nullptr) {   // 5.431(2) → 5.431; '?' and '.' → NaN
    QString s = v;
    if (s.startsWith(QLatin1Char('\x01'))) s.remove(0, 1);
    const int p = s.indexOf(QLatin1Char('('));
    if (p >= 0) s.truncate(p);
    bool k = false;
    const double d = s.toDouble(&k);
    if (ok) *ok = k;
    return k ? d : NAN;
}
QString str(const QString &v) { return v.startsWith(QLatin1Char('\x01')) ? v.mid(1) : v; }

bool parseOp(const QString &txt, SymOp *op) {
    QString t = str(txt).toLower().remove(QLatin1Char(' ')).remove(QLatin1Char('\''));
    const QStringList c = t.split(QLatin1Char(','));
    if (c.size() != 3) return false;
    for (int r = 0; r < 3; ++r) {
        const QString &e = c[r];
        int k = 0;
        while (k < e.size()) {
            double sign = 1;
            if (e[k] == QLatin1Char('+')) ++k;
            else if (e[k] == QLatin1Char('-')) sign = -1, ++k;
            int s = k;
            while (k < e.size() && e[k] != QLatin1Char('+') && e[k] != QLatin1Char('-')) ++k;
            QString term = e.mid(s, k - s);
            if (term.isEmpty()) return false;
            const QChar last = term.back();
            if (last == QLatin1Char('x') || last == QLatin1Char('y') || last == QLatin1Char('z')) {
                term.chop(1);
                term.remove(QLatin1Char('*'));
                double f = 1;
                if (!term.isEmpty()) {
                    bool ok = false;
                    f = term.toDouble(&ok);
                    if (!ok) return false;
                }
                op->r[r][last.unicode() - 'x'] += sign * f;
            } else {
                double f;
                bool ok = true, ok2 = true;
                if (term.contains(QLatin1Char('/'))) f = term.section(QLatin1Char('/'), 0, 0).toDouble(&ok) / term.section(QLatin1Char('/'), 1).toDouble(&ok2);
                else f = term.toDouble(&ok);
                if (!ok || !ok2 || !std::isfinite(f)) return false;
                op->t[r] += sign * f;
            }
        }
    }
    return true;
}

QString elementOf(const QString &symbol) {   // "O2-", "Fe3+", "OW1" → O, Fe, O
    static const QRegularExpression re(QStringLiteral("^([A-Z][a-z]?)"));
    QString s = str(symbol);
    if (!s.isEmpty()) s[0] = s[0].toUpper();
    const auto m = re.match(s);
    if (!m.hasMatch()) return {};
    if (knownElement(m.captured(1))) return m.captured(1);
    return knownElement(m.captured(1).left(1)) ? m.captured(1).left(1) : QString();
}

QString crystalSystem(int sg, const Phase &p) {
    auto eq = [](double a, double b) { return std::abs(a - b) < 1e-3 * std::max(1.0, std::abs(a)); };
    if (sg >= 195) return QStringLiteral("cubic");
    if (sg >= 168) return QStringLiteral("hexagonal");
    if (sg >= 143) return eq(p.gamma, 120) ? QStringLiteral("hexagonal") : QStringLiteral("rhombohedral");
    if (sg >= 75) return QStringLiteral("tetragonal");
    if (sg >= 16) return QStringLiteral("orthorhombic");
    if (sg >= 3) return QStringLiteral("monoclinic");
    if (sg >= 1) return QStringLiteral("triclinic");
    // no space-group number: from the cell
    const bool right = eq(p.alpha, 90) && eq(p.beta, 90) && eq(p.gamma, 90);
    if (right && eq(p.a, p.b) && eq(p.b, p.c)) return QStringLiteral("cubic");
    if (eq(p.alpha, 90) && eq(p.beta, 90) && eq(p.gamma, 120) && eq(p.a, p.b)) return QStringLiteral("hexagonal");
    if (right && eq(p.a, p.b)) return QStringLiteral("tetragonal");
    if (right) return QStringLiteral("orthorhombic");
    if (eq(p.a, p.b) && eq(p.b, p.c) && eq(p.alpha, p.beta) && eq(p.beta, p.gamma)) return QStringLiteral("rhombohedral");
    const int odd = !eq(p.alpha, 90) + !eq(p.beta, 90) + !eq(p.gamma, 90);
    return odd == 1 ? QStringLiteral("monoclinic") : QStringLiteral("triclinic");
}

// reciprocal metric G* = inverse of the direct metric
using M3 = std::array<std::array<double, 3>, 3>;
M3 inv(const M3 &m) {
    M3 r{};
    const double det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                     + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const int a = (j + 1) % 3, b = (j + 2) % 3, c = (i + 1) % 3, d = (i + 2) % 3;
            r[i][j] = (m[a][c] * m[b][d] - m[a][d] * m[b][c]) / det;
        }
    return r;
}
M3 metric(double a, double b, double c, double al, double be, double ga) {
    const double ca = std::cos(al * kDeg), cb = std::cos(be * kDeg), cg = std::cos(ga * kDeg);
    return M3{{{a * a, a * b * cg, a * c * cb}, {a * b * cg, b * b, b * c * ca}, {a * c * cb, b * c * ca, c * c}}};
}
double q(const M3 &g, int h, int k, int l) {   // 1/d²
    return g[0][0] * h * h + g[1][1] * k * k + g[2][2] * l * l + 2 * (g[0][1] * h * k + g[0][2] * h * l + g[1][2] * k * l);
}
}  // namespace

double Phase::volume() const {
    const M3 g = metric(a, b, c, alpha, beta, gamma);
    const double det = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1]) - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0])
                     + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]);
    return std::sqrt(det);
}
double Phase::d(int h, int k, int l) const { return 1 / std::sqrt(q(inv(metric(a, b, c, alpha, beta, gamma)), h, k, l)); }

bool parseCif(const QString &text, QVector<Phase> *phases, QString *error) {
    const QStringList t = tokens(text);
    struct Block { QString name; QHash<QString, QString> items; QVector<QPair<QStringList, QVector<QStringList>>> loops; };
    QVector<Block> blocks;
    for (int i = 0; i < t.size();) {
        const QString &w = t[i];
        if (w.startsWith(QLatin1String("data_"), Qt::CaseInsensitive)) {
            blocks.push_back({w.mid(5), {}, {}});
            ++i;
        } else if (blocks.isEmpty()) ++i;
        else if (w.compare(QLatin1String("loop_"), Qt::CaseInsensitive) == 0) {
            QStringList head;
            ++i;
            while (i < t.size() && t[i].startsWith(QLatin1Char('_'))) head << t[i++].toLower();
            QVector<QStringList> rows;
            QStringList row;
            while (i < t.size() && !t[i].startsWith(QLatin1Char('_')) && t[i].compare(QLatin1String("loop_"), Qt::CaseInsensitive)
                   && !t[i].startsWith(QLatin1String("data_"), Qt::CaseInsensitive)) {
                row << t[i++];
                if (row.size() == head.size()) rows << row, row.clear();
            }
            if (!head.isEmpty()) blocks.back().loops.push_back({head, rows});
        } else if (w.startsWith(QLatin1Char('_'))) {
            if (i + 1 < t.size()) blocks.back().items.insert(w.toLower(), t[i + 1]);
            i += 2;
        } else ++i;
    }
    int added = 0;
    for (const Block &b : blocks) {
        auto item = [&](std::initializer_list<const char *> names) {
            for (const char *n : names) if (b.items.contains(QLatin1String(n))) return b.items.value(QLatin1String(n));
            return QString();
        };
        Phase p;
        p.a = num(item({"_cell_length_a"})), p.b = num(item({"_cell_length_b"})), p.c = num(item({"_cell_length_c"}));
        const double al = num(item({"_cell_angle_alpha"})), be = num(item({"_cell_angle_beta"})), ga = num(item({"_cell_angle_gamma"}));
        if (!(p.a > 0 && p.b > 0 && p.c > 0)) continue;
        p.alpha = std::isfinite(al) ? al : 90, p.beta = std::isfinite(be) ? be : 90, p.gamma = std::isfinite(ga) ? ga : 90;
        p.formula = str(item({"_chemical_formula_sum", "_chemical_formula_structural"})).simplified();
        QString nm = str(item({"_chemical_name_mineral", "_chemical_name_common", "_chemical_name_systematic"})).simplified();
        if (nm.isEmpty() || nm == QLatin1String("?")) nm = p.formula;
        if (nm.isEmpty()) nm = b.name;
        p.name = nm;
        const QString cod = item({"_cod_database_code"}), icsd = item({"_database_code_icsd"});
        if (!cod.isEmpty()) p.source = QStringLiteral("COD ") + str(cod);
        else if (!icsd.isEmpty()) p.source = QStringLiteral("ICSD ") + str(icsd);
        const int sg = int(num(item({"_space_group_it_number", "_symmetry_int_tables_number"})));
        p.system = crystalSystem(sg > 0 ? sg : 0, p);
        for (const auto &L : b.loops) {
            const QStringList &h = L.first;
            int ix = -1;
            for (const char *n : {"_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz", "_space_group_symop.operation_xyz"})
                if (ix < 0) ix = h.indexOf(QLatin1String(n));
            if (ix >= 0) {
                for (const auto &r : L.second) {
                    SymOp op;
                    if (parseOp(r[ix], &op)) p.ops << op;
                    else p.notes << QStringLiteral("symmetry operator not read: ") + str(r[ix]);
                }
                continue;
            }
            const int fx = h.indexOf(QLatin1String("_atom_site_fract_x"));
            if (fx < 0) continue;
            const int fy = h.indexOf(QLatin1String("_atom_site_fract_y")), fz = h.indexOf(QLatin1String("_atom_site_fract_z"));
            const int lab = h.indexOf(QLatin1String("_atom_site_label")), ty = h.indexOf(QLatin1String("_atom_site_type_symbol"));
            const int oc = h.indexOf(QLatin1String("_atom_site_occupancy")), ui = h.indexOf(QLatin1String("_atom_site_u_iso_or_equiv")),
                      bi = h.indexOf(QLatin1String("_atom_site_b_iso_or_equiv"));
            if (fy < 0 || fz < 0) continue;
            for (const auto &r : L.second) {
                Atom a;
                a.label = lab >= 0 ? str(r[lab]) : QString();
                a.element = elementOf(ty >= 0 ? r[ty] : a.label);
                a.x = num(r[fx]), a.y = num(r[fy]), a.z = num(r[fz]);
                if (a.element.isEmpty() || !std::isfinite(a.x + a.y + a.z)) {
                    p.notes << QStringLiteral("atom not read: ") + a.label;
                    continue;
                }
                if (oc >= 0 && std::isfinite(num(r[oc]))) a.occ = num(r[oc]);
                if (ui >= 0 && num(r[ui]) > 0) a.B = 8 * kPi * kPi * num(r[ui]);
                else if (bi >= 0 && num(r[bi]) > 0) a.B = num(r[bi]);
                p.atoms << a;
            }
        }
        if (p.ops.isEmpty()) {
            SymOp e;
            for (int k = 0; k < 3; ++k) e.r[k][k] = 1;
            p.ops << e;
            if (!p.atoms.isEmpty()) p.notes << QStringLiteral("no symmetry operators: intensities from the listed atoms only");
        }
        if (p.atoms.isEmpty()) p.notes << QStringLiteral("no atoms: positions only, no intensities");
        phases->push_back(p);
        ++added;
    }
    if (!added && error) *error = QStringLiteral("no crystal structure with a cell");
    return added > 0;
}

bool readCif(const QString &path, QVector<Phase> *phases, QString *error) {
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) {
        if (error) *error = f.errorString();
        return false;
    }
    if (f.size() > 64 << 20) {
        if (error) *error = QStringLiteral("larger than 64 MB");
        return false;
    }
    const int before = phases->size();
    if (!parseCif(QString::fromUtf8(f.readAll()), phases, error)) return false;
    for (int i = before; i < phases->size(); ++i) {
        Phase &p = (*phases)[i];
        p.source = p.source.isEmpty() ? QFileInfo(path).fileName() : QFileInfo(path).fileName() + QStringLiteral(" (") + p.source + QStringLiteral(")");
    }
    return true;
}

QVector<Reflection> powderPattern(const Phase &p, double lambda, double tthMax, double tthMin) {
    QVector<Reflection> out;
    if (!(p.a > 0) || !(lambda > 0)) return out;
    const M3 gs = inv(metric(p.a, p.b, p.c, p.alpha, p.beta, p.gamma));
    const double smax = std::sin(std::min(tthMax, 179.0) / 2 * kDeg) / lambda * 2;   // 1/d max
    const double smin = std::sin(std::max(tthMin, 0.0) / 2 * kDeg) / lambda * 2;
    // index limits: |h| ≤ a × (1/d)max is enough for any cell (|h| = |r·a*| ≤ |r||a|)
    const int hm = int(p.a * smax) + 1, km = int(p.b * smax) + 1, lm = int(p.c * smax) + 1;
    // the whole cell from the operators, duplicates (special positions) dropped
    struct Site { QString el; double x, y, z, occ, B; };
    QVector<Site> cell;
    for (const Atom &a : p.atoms)
        for (const SymOp &o : p.ops) {
            double r[3];
            for (int k = 0; k < 3; ++k) {
                r[k] = o.r[k][0] * a.x + o.r[k][1] * a.y + o.r[k][2] * a.z + o.t[k];
                r[k] -= std::floor(r[k]);
            }
            bool dup = false;
            for (const Site &s : cell) {
                if (s.el != a.element || s.occ != a.occ) continue;
                double dd = 0;
                for (const auto &[u, v] : {std::pair{s.x, r[0]}, std::pair{s.y, r[1]}, std::pair{s.z, r[2]}}) {
                    double e = std::abs(u - v);
                    e = std::min(e, 1 - e);
                    dd = std::max(dd, e);
                }
                if (dd < 1e-3) { dup = true; break; }
            }
            if (!dup) cell.push_back({a.element, r[0], r[1], r[2], a.occ, a.B});
        }
    struct Raw { int h, k, l; double qq, f2; };
    QVector<Raw> raw;
    QHash<QString, double> fcache;
    for (int h = -hm; h <= hm; ++h)
        for (int k = -km; k <= km; ++k)
            for (int l = -lm; l <= lm; ++l) {
                if (!h && !k && !l) continue;
                const double qq = q(gs, h, k, l);
                if (qq > smax * smax || qq < smin * smin) continue;
                const double s = std::sqrt(qq) / 2;   // sin θ / λ
                std::complex<double> F = 0;
                fcache.clear();
                for (const Site &st : cell) {
                    auto it = fcache.find(st.el);
                    if (it == fcache.end()) it = fcache.insert(st.el, f0(st.el, s));
                    const double ph = 2 * kPi * (h * st.x + k * st.y + l * st.z);
                    F += st.occ * it.value() * std::exp(-st.B * s * s) * std::complex<double>(std::cos(ph), std::sin(ph));
                }
                raw.push_back({h, k, l, qq, cell.isEmpty() ? 1.0 : std::norm(F)});
            }
    // equivalent reflections: the same d and |F|²; one entry with the multiplicity
    std::sort(raw.begin(), raw.end(), [](const Raw &a, const Raw &b) { return a.qq < b.qq; });
    QVector<bool> used(raw.size(), false);
    double top = 0;
    for (int i = 0; i < raw.size(); ++i) {
        if (used[i]) continue;
        int mult = 0, best = i;
        for (int j = i; j < raw.size() && raw[j].qq - raw[i].qq < 1e-7 * raw[i].qq; ++j) {
            if (used[j] || std::abs(raw[j].f2 - raw[i].f2) > 1e-4 * std::max(1.0, raw[i].f2)) continue;
            used[j] = true, ++mult;
            auto key = [](const Raw &r) { return (r.h >= 0) * 4 + (r.k >= 0) * 2 + (r.l >= 0) * 1; };
            if (key(raw[j]) > key(raw[best]) || (key(raw[j]) == key(raw[best]) && raw[j].h + raw[j].k + raw[j].l > raw[best].h + raw[best].k + raw[best].l)) best = j;
        }
        const double d = 1 / std::sqrt(raw[i].qq), th = std::asin(lambda / (2 * d));
        const double lp = (1 + std::pow(std::cos(2 * th), 2)) / (std::pow(std::sin(th), 2) * std::cos(th));
        const double I = cell.isEmpty() ? 0 : raw[i].f2 * mult * lp;
        if (!cell.isEmpty() && raw[i].f2 < 1e-6) continue;   // systematic absence
        out.push_back({raw[best].h, raw[best].k, raw[best].l, mult, d, 2 * th / kDeg, I});
        top = std::max(top, I);
    }
    // reflections overlapping at the same d but with different |F|² (merohedral cases) stay separate entries
    for (auto &r : out) r.intensity = top > 0 ? 100 * r.intensity / top : 100;
    std::sort(out.begin(), out.end(), [](const Reflection &a, const Reflection &b) { return a.tth < b.tth; });
    return out;
}

QVector<Match> matchPhases(const Pattern &pt, const QVector<Phase> &phases, double tol) {
    QVector<Match> out;
    if (pt.scan.tth.isEmpty()) return out;
    const double lo = std::min(pt.scan.tth.first(), pt.scan.tth.last()), hi = std::max(pt.scan.tth.first(), pt.scan.tth.last());
    for (int ip = 0; ip < phases.size(); ++ip) {
        Match best;
        best.phase = ip;
        const QVector<Reflection> refl = powderPattern(phases[ip], pt.l1, hi + 0.5, std::max(0.0, lo - 0.5));
        for (double shift = -0.30; shift <= 0.30001; shift += 0.01) {
            Match m;
            m.phase = ip, m.shift = shift;
            double total = 0, found = 0;
            QVector<bool> hit(pt.peaks.size(), false);
            for (const Reflection &r : refl) {
                const double t = r.tth + shift;
                if (t < lo || t > hi) continue;
                int bi = -1;
                for (int k = 0; k < pt.peaks.size(); ++k)
                    if (std::abs(pt.peaks[k].tth - t) <= tol && (bi < 0 || std::abs(pt.peaks[k].tth - t) < std::abs(pt.peaks[bi].tth - t))) bi = k;
                m.refl << r;
                m.peakOf << bi;
                if (r.intensity < 1) continue;   // too weak to be expected
                total += r.intensity;
                if (bi >= 0) found += r.intensity, hit[bi] = true;
            }
            m.score = total > 0 ? found / total : 0;
            m.explained = pt.peaks.isEmpty() ? 0 : double(std::count(hit.begin(), hit.end(), true)) / pt.peaks.size();
            // prefer the smaller shift on a tie
            if (m.score > best.score + 1e-9 || (std::abs(m.score - best.score) <= 1e-9 && std::abs(m.shift) < std::abs(best.shift))) best = m;
        }
        out << best;
    }
    std::sort(out.begin(), out.end(), [](const Match &a, const Match &b) { return a.score > b.score; });
    return out;
}

CellFit refineCell(const Pattern &pt, const Phase &p, const Match &m) {
    CellFit f;
    // parameters: the reciprocal metric terms the crystal system leaves free, plus a zero shift
    // Q = A h² + B k² + C l² + D kl + E hl + F hk
    QVector<std::array<double, 6>> basis;   // dQ/dparam per term
    const QString &s = p.system;
    if (s == QLatin1String("cubic")) basis = {{1, 1, 1, 0, 0, 0}};
    else if (s == QLatin1String("tetragonal")) basis = {{1, 1, 0, 0, 0, 0}, {0, 0, 1, 0, 0, 0}};
    else if (s == QLatin1String("hexagonal")) basis = {{1, 1, 0, 0, 0, 1}, {0, 0, 1, 0, 0, 0}};
    else if (s == QLatin1String("rhombohedral")) basis = {{1, 1, 1, 0, 0, 0}, {0, 0, 0, 1, 1, 1}};
    else if (s == QLatin1String("orthorhombic")) basis = {{1, 0, 0, 0, 0, 0}, {0, 1, 0, 0, 0, 0}, {0, 0, 1, 0, 0, 0}};
    else if (s == QLatin1String("monoclinic")) {
        basis = {{1, 0, 0, 0, 0, 0}, {0, 1, 0, 0, 0, 0}, {0, 0, 1, 0, 0, 0}};
        const int free = std::abs(p.alpha - 90) > 1e-3 ? 3 : std::abs(p.gamma - 90) > 1e-3 ? 5 : 4;
        std::array<double, 6> e{};
        e[free] = 1;
        basis << e;
    } else for (int k = 0; k < 6; ++k) { std::array<double, 6> e{}; e[k] = 1; basis << e; }
    const int np = basis.size() + 1;
    // observations: each calculated reflection matched to a peak that no other, distinguishable reflection claims
    struct Obs { int h, k, l; double tth; };
    QVector<Obs> obs;
    for (int i = 0; i < m.refl.size(); ++i) {
        const int pk = m.peakOf.value(i, -1);
        if (pk < 0 || !pt.peaks[pk].fitted) continue;
        bool shared = false;
        for (int j = 0; j < m.refl.size(); ++j)
            if (j != i && m.peakOf.value(j) == pk && std::abs(m.refl[j].d - m.refl[i].d) > 1e-4 * m.refl[i].d && m.refl[j].intensity > 0.2 * m.refl[i].intensity)
                shared = true;
        bool again = false;
        for (const Obs &o : obs) again |= o.tth == pt.peaks[pk].tth;
        if (!shared && !again) obs.push_back({m.refl[i].h, m.refl[i].k, m.refl[i].l, pt.peaks[pk].tth});
    }
    f.used = obs.size();
    if (obs.size() < np + 2) {
        f.why = QStringLiteral("%1 resolved reflections for %2 parameters: too few to refine").arg(obs.size()).arg(np);
        return f;
    }
    // start from the reference cell
    const M3 g0 = inv(metric(p.a, p.b, p.c, p.alpha, p.beta, p.gamma));
    const std::array<double, 6> T0{g0[0][0], g0[1][1], g0[2][2], 2 * g0[1][2], 2 * g0[0][2], 2 * g0[0][1]};
    QVector<double> par(np, 0);
    for (int j = 0; j < basis.size(); ++j) {   // least-squares projection of T0 on the basis (exact when the cell obeys the system)
        double num = 0, den = 0;
        for (int k = 0; k < 6; ++k) num += basis[j][k] * T0[k], den += basis[j][k] * basis[j][k];
        par[j] = num / den;
    }
    par[np - 1] = m.shift;
    const double lam = pt.l1;
    auto terms = [&](const QVector<double> &pp) {
        std::array<double, 6> T{};
        for (int j = 0; j < basis.size(); ++j) for (int k = 0; k < 6; ++k) T[k] += pp[j] * basis[j][k];
        return T;
    };
    auto calc = [&](const std::array<double, 6> &T, const Obs &o, double *dtdq) {
        const double Q = T[0] * o.h * o.h + T[1] * o.k * o.k + T[2] * o.l * o.l + T[3] * o.k * o.l + T[4] * o.h * o.l + T[5] * o.h * o.k;
        const double sn = lam * std::sqrt(std::max(Q, 1e-12)) / 2;
        if (sn >= 1) return double(NAN);
        if (dtdq) *dtdq = lam / (2 * std::sqrt(Q) * std::sqrt(1 - sn * sn)) / kDeg;
        return 2 * std::asin(sn) / kDeg;
    };
    QVector<double> N(np * np), cov(np * np);
    double rss = 0;
    for (int it = 0; it < 30; ++it) {
        const auto T = terms(par);
        std::fill(N.begin(), N.end(), 0);
        QVector<double> g(np, 0);
        rss = 0;
        bool bad = false;
        for (const Obs &o : obs) {
            double dt = 0;
            const double c = calc(T, o, &dt);
            if (!std::isfinite(c)) { bad = true; break; }
            const double r = o.tth - (c + par[np - 1]);
            rss += r * r;
            QVector<double> J(np);
            const std::array<double, 6> hk{double(o.h * o.h), double(o.k * o.k), double(o.l * o.l), double(o.k * o.l), double(o.h * o.l), double(o.h * o.k)};
            for (int j = 0; j < basis.size(); ++j) {
                double dq = 0;
                for (int k = 0; k < 6; ++k) dq += basis[j][k] * hk[k];
                J[j] = dt * dq;
            }
            J[np - 1] = 1;
            for (int a = 0; a < np; ++a) {
                g[a] += J[a] * r;
                for (int b = 0; b < np; ++b) N[a * np + b] += J[a] * J[b];
            }
        }
        if (bad) { f.why = QStringLiteral("the refinement left the reachable range"); return f; }
        // invert N (Gauss–Jordan) for the step and the covariance
        QVector<double> M(np * 2 * np, 0);
        for (int a = 0; a < np; ++a) { for (int b = 0; b < np; ++b) M[a * 2 * np + b] = N[a * np + b]; M[a * 2 * np + np + a] = 1; }
        for (int c = 0; c < np; ++c) {
            int pv = c;
            for (int r = c + 1; r < np; ++r) if (std::abs(M[r * 2 * np + c]) > std::abs(M[pv * 2 * np + c])) pv = r;
            if (std::abs(M[pv * 2 * np + c]) < 1e-300) { f.why = QStringLiteral("the reflections do not fix every cell parameter"); return f; }
            for (int k = 0; k < 2 * np; ++k) std::swap(M[c * 2 * np + k], M[pv * 2 * np + k]);
            const double d = M[c * 2 * np + c];
            for (int k = 0; k < 2 * np; ++k) M[c * 2 * np + k] /= d;
            for (int r = 0; r < np; ++r) {
                if (r == c) continue;
                const double fct = M[r * 2 * np + c];
                for (int k = 0; k < 2 * np; ++k) M[r * 2 * np + k] -= fct * M[c * 2 * np + k];
            }
        }
        double step = 0;
        for (int a = 0; a < np; ++a) {
            double da = 0;
            for (int b = 0; b < np; ++b) da += M[a * 2 * np + np + b] * g[b], cov[a * np + b] = M[a * 2 * np + np + b];
            par[a] += da;
            step = std::max(step, std::abs(da) / std::max(std::abs(par[a]), 1e-6));
        }
        if (step < 1e-10) break;
    }
    const double s2 = rss / std::max(1, int(obs.size()) - np);
    f.rms = std::sqrt(rss / obs.size());
    // the direct cell from the reciprocal terms; its errors by propagating the covariance numerically
    auto cellOf = [&](const QVector<double> &pp, double out[7]) {
        const auto T = terms(pp);
        const M3 gsr{{{T[0], T[5] / 2, T[4] / 2}, {T[5] / 2, T[1], T[3] / 2}, {T[4] / 2, T[3] / 2, T[2]}}};
        const M3 g = inv(gsr);
        out[0] = std::sqrt(g[0][0]), out[1] = std::sqrt(g[1][1]), out[2] = std::sqrt(g[2][2]);
        out[3] = std::acos(g[1][2] / (out[1] * out[2])) / kDeg, out[4] = std::acos(g[0][2] / (out[0] * out[2])) / kDeg, out[5] = std::acos(g[0][1] / (out[0] * out[1])) / kDeg;
        const double det = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1]) - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0]) + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]);
        out[6] = std::sqrt(det);
    };
    double c0[7];
    cellOf(par, c0);
    double var[7] = {0, 0, 0, 0, 0, 0, 0};
    QVector<std::array<double, 7>> J(np);
    for (int a = 0; a < np; ++a) {
        auto pp = par;
        const double h = std::max(1e-9, std::abs(par[a]) * 1e-6);
        pp[a] += h;
        double c1[7];
        cellOf(pp, c1);
        for (int k = 0; k < 7; ++k) J[a][k] = (c1[k] - c0[k]) / h;
    }
    for (int k = 0; k < 7; ++k)
        for (int a = 0; a < np; ++a) for (int b = 0; b < np; ++b) var[k] += J[a][k] * J[b][k] * cov[a * np + b] * s2;
    f.a = c0[0], f.b = c0[1], f.c = c0[2], f.alpha = c0[3], f.beta = c0[4], f.gamma = c0[5], f.volume = c0[6], f.zero = par[np - 1];
    f.sa = std::sqrt(var[0]), f.sb = std::sqrt(var[1]), f.sc = std::sqrt(var[2]), f.salpha = std::sqrt(var[3]), f.sbeta = std::sqrt(var[4]), f.sgamma = std::sqrt(var[5]);
    f.svolume = std::sqrt(var[6]), f.szero = std::sqrt(cov[(np - 1) * np + np - 1] * s2);
    f.ok = std::isfinite(f.a + f.b + f.c + f.volume);
    if (!f.ok) f.why = QStringLiteral("no valid cell");
    return f;
}

}  // namespace xrd
