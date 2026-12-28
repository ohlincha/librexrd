#include <array>
#include "core/phase.h"

#include "core/hall.h"
#include "core/scattering.h"

#include <QFile>
#include <QFileInfo>
#include <QHash>
#include <QSet>
#include <QRegularExpression>
#include <QStandardPaths>
#include <algorithm>
#include <complex>
#include <tuple>

static void initPhaseResources() { Q_INIT_RESOURCE(phases); }   // the library is static: register its resources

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

QString elementOf(const QString &symbol, bool typeSymbol = false) {   // "O2-", "Fe3+", "OW1" → O, Fe, O
    static const QRegularExpression re(QStringLiteral("^([A-Z][a-z]?)"));
    QString s = str(symbol);
    if (!s.isEmpty()) s[0] = s[0].toUpper();
    // type symbols written in capitals (FE3+, SI4+, CL-): the second letter is part of the symbol
    if (typeSymbol && s.size() >= 2 && s[1].isUpper()) s[1] = s[1].toLower();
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

bool validCell(const Phase &p) {   // lengths positive, angles in (0, 180) and a positive-definite metric
    if (!(p.a > 0 && p.b > 0 && p.c > 0 && p.a < 1000 && p.b < 1000 && p.c < 1000)) return false;
    for (double x : {p.alpha, p.beta, p.gamma}) if (!(x > 0 && x < 180)) return false;
    const double ca = std::cos(p.alpha * kDeg), cb = std::cos(p.beta * kDeg), cg = std::cos(p.gamma * kDeg);
    return 1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg > 1e-6;
}

double Phase::volume() const {
    const M3 g = metric(a, b, c, alpha, beta, gamma);
    const double det = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1]) - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0])
                     + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]);
    return std::sqrt(det);
}
double Phase::d(int h, int k, int l) const { return 1 / std::sqrt(q(inv(metric(a, b, c, alpha, beta, gamma)), h, k, l)); }

// The operators for a space group given by name only (cards exported by other programs). Rhombohedral cells: hexagonal or
// primitive axes by the angles. Two possible origins: the one that gives the multiplicities stated for the atoms, else none.
static QVector<SymOp> operatorsByName(const QString &hm, Phase &p, const QVector<int> &mult) {
    QFile f(QStringLiteral(":/phases/spacegroups.csv"));
    if (!f.open(QIODevice::ReadOnly | QIODevice::Text)) return {};
    QVector<QVector<SymOp>> found;
    for (const QString &line : QString::fromUtf8(f.readAll()).split(QLatin1Char('\n'), Qt::SkipEmptyParts)) {
        const QStringList c = line.split(QLatin1Char(';'));
        if (c.size() < 5 || (c[1] != hm && c[4] != hm)) continue;
        if (c[2] == QLatin1String("H") && std::abs(p.gamma - 120) > 0.5) continue;
        if (c[2] == QLatin1String("R") && std::abs(p.gamma - 120) <= 0.5) continue;
        const QVector<SymOp> ops = hallOperators(c[3]);
        if (!ops.isEmpty()) found << ops;
    }
    if (found.size() > 1) {
        QVector<QVector<SymOp>> fit;
        for (const auto &ops : found) {
            bool ok = false;
            for (int i = 0; i < p.atoms.size() && i < mult.size(); ++i) {
                if (mult[i] <= 0) continue;
                const Atom &a = p.atoms[i];
                QVector<std::array<double, 3>> at;
                for (const SymOp &o : ops) {
                    std::array<double, 3> q;
                    for (int k = 0; k < 3; ++k) q[k] = o.r[k][0] * a.x + o.r[k][1] * a.y + o.r[k][2] * a.z + o.t[k];
                    bool seen = false;
                    for (const auto &w : at) {
                        double far = 0;
                        for (int k = 0; k < 3; ++k) far = std::max(far, std::abs(q[k] - w[k] - std::round(q[k] - w[k])));
                        seen |= far < 0.003;
                    }
                    if (!seen) at << q;
                }
                ok = at.size() == mult[i];
                if (!ok) break;
            }
            if (ok) fit << ops;
        }
        found = fit;
    }
    if (found.size() != 1) return {};
    p.notes << QStringLiteral("symmetry operators from the space group's name");
    return found[0];
}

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
        if (!validCell(p)) {
            if (error) *error = QStringLiteral("%1: impossible cell (angles or lengths)").arg(b.name);
            continue;
        }
        p.formula = str(item({"_chemical_formula_sum", "_chemical_formula_structural"})).simplified();
        QString nm = str(item({"_chemical_name_mineral", "_chemical_name_common"})).simplified();
        if (nm.isEmpty() || nm == QLatin1String("?")) nm = p.formula;
        if (nm.isEmpty()) nm = b.name;
        p.name = nm;
        const QString cod = item({"_cod_database_code"}), icsd = item({"_database_code_icsd"});
        if (!cod.isEmpty()) p.source = QStringLiteral("COD ") + str(cod);
        else if (!icsd.isEmpty()) p.source = QStringLiteral("ICSD ") + str(icsd);
        else if (const QString doi = str(item({"_journal_paper_doi"})); !doi.isEmpty() && doi != QLatin1String("?")) p.source = QStringLiteral("doi:") + doi;
        const double sgv = num(item({"_space_group_it_number", "_symmetry_int_tables_number"}));
        const int sg = std::isfinite(sgv) && sgv >= 1 && sgv <= 230 ? int(sgv) : 0;
        const QString hm = str(item({"_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m", "_space_group_name_H-M_alt",
                                     "_symmetry_space_group_name_H-M"})).remove(QLatin1Char(' '));
        p.system = crystalSystem(sg > 0 ? sg : 0, p);
        QVector<int> mult;   // per atom: its multiplicity as the file states it (0: not stated)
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
            const int mu = h.indexOf(QLatin1String("_atom_site_symmetry_multiplicity"));
            for (const auto &r : L.second) {
                Atom a;
                a.label = lab >= 0 ? str(r[lab]) : QString();
                const QString type = ty >= 0 ? str(r[ty]).trimmed() : QString();
                const bool noType = type.isEmpty() || type == QLatin1String("?") || type == QLatin1String(".");
                a.element = noType ? elementOf(a.label) : elementOf(type, true);
                a.x = num(r[fx]), a.y = num(r[fy]), a.z = num(r[fz]);
                if (a.element.isEmpty() || !std::isfinite(a.x + a.y + a.z)) {
                    p.notes << QStringLiteral("atom not read: ") + a.label;
                    continue;
                }
                if (oc >= 0 && std::isfinite(num(r[oc]))) a.occ = num(r[oc]);
                if (ui >= 0 && num(r[ui]) > 0) a.B = 8 * kPi * kPi * num(r[ui]), a.adp = true;
                else if (bi >= 0 && num(r[bi]) > 20) p.notes << QStringLiteral("atom %1: B = %2 Å² is not possible, the usual value used").arg(a.label).arg(num(r[bi]));
                else if (bi >= 0 && num(r[bi]) > 0) a.B = num(r[bi]), a.adp = true;
                p.atoms << a;
                const double times = mu >= 0 ? num(r[mu]) : 0;   // "?" and "." are NaN: not stated
                mult << (times >= 1 && times <= 192 ? int(times) : 0);
            }
        }
        // atoms without an isotropic value: U_eq (or B_eq) from the anisotropic loop, U_eq = 1/3 sum_ij U_ij a*_i a*_j a_i.a_j
        // (Fischer & Tillmanns, Acta Cryst. C44 (1988) 775-776); many entries give only the anisotropic values
        for (const auto &L : b.loops) {
            const QStringList &h = L.first;
            const int al = h.indexOf(QLatin1String("_atom_site_aniso_label"));
            if (al < 0) continue;
            bool isB = false;
            int u[3][3];
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) {
                    const int lo = std::min(i, j) + 1, hi = std::max(i, j) + 1;
                    u[i][j] = h.indexOf(QStringLiteral("_atom_site_aniso_u_%1%2").arg(lo).arg(hi));
                    if (u[i][j] < 0) {
                        u[i][j] = h.indexOf(QStringLiteral("_atom_site_aniso_b_%1%2").arg(lo).arg(hi));
                        if (u[i][j] >= 0) isB = true;
                    }
                }
            if (u[0][0] < 0 || u[1][1] < 0 || u[2][2] < 0) continue;
            const double d2r = kPi / 180, ca = std::cos(p.alpha * d2r), cb = std::cos(p.beta * d2r), cg = std::cos(p.gamma * d2r);
            const double G[3][3] = {{p.a * p.a, p.a * p.b * cg, p.a * p.c * cb}, {p.a * p.b * cg, p.b * p.b, p.b * p.c * ca},
                                    {p.a * p.c * cb, p.b * p.c * ca, p.c * p.c}};
            const double det = G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1]) - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0]) +
                               G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0]);
            if (!(det > 0)) continue;
            double rs[3];   // reciprocal lengths a*, b*, c*: sqrt of the diagonal of G^-1
            rs[0] = std::sqrt((G[1][1] * G[2][2] - G[1][2] * G[2][1]) / det), rs[1] = std::sqrt((G[0][0] * G[2][2] - G[0][2] * G[2][0]) / det),
            rs[2] = std::sqrt((G[0][0] * G[1][1] - G[0][1] * G[1][0]) / det);
            for (const auto &r : L.second) {
                const QString label = str(r[al]);
                double ueq = 0;
                bool ok = true;
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j) {
                        const double v = u[i][j] >= 0 ? num(r[u[i][j]]) : 0;   // a missing off-diagonal term counts as 0
                        if (!std::isfinite(v)) { ok = false; continue; }
                        ueq += v * rs[i] * rs[j] * G[i][j] / 3;
                    }
                if (!ok || !(ueq > 0)) continue;
                const double B = isB ? ueq : 8 * kPi * kPi * ueq;
                if (B > 20) continue;
                for (auto &a : p.atoms)
                    if (!a.adp && a.label == label) a.B = B, a.adp = true;
            }
        }
        // without atoms there are no intensities and no absences; without operators only P1 is complete
        if (p.atoms.isEmpty()) {
            if (error) *error = QStringLiteral("%1: no atom sites (for a list of lines use a reference card)").arg(b.name);
            continue;
        }
        if (p.ops.isEmpty()) {   // older entries give only the space group's symbol
            p.ops = hallOperators(str(item({"_space_group_name_hall", "_symmetry_space_group_name_hall"})));
            if (!p.ops.isEmpty()) p.notes << QStringLiteral("symmetry operators from the Hall symbol");
        }
        if (p.ops.isEmpty() && !hm.isEmpty()) p.ops = operatorsByName(hm, p, mult);
        if (p.ops.isEmpty()) {
            if (sg > 1 || (!hm.isEmpty() && hm != QLatin1String("P1"))) {
                if (error) *error = QStringLiteral("%1: no symmetry operators for space group %2").arg(b.name, sg > 1 ? QString::number(sg) : hm);
                continue;
            }
            SymOp e;
            for (int k = 0; k < 3; ++k) e.r[k][k] = 1;
            p.ops << e;
            p.notes << QStringLiteral("no symmetry operators: taken as P1");
        }
        phases->push_back(p);
        ++added;
    }
    if (!added && error && error->isEmpty()) *error = QStringLiteral("no crystal structure with a cell");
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

// the whole cell from the operators, duplicates (special positions) dropped
namespace {
struct Site { QString el; double x, y, z, occ, B; };
QVector<Site> sitesOf(const Phase &p) {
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
    return cell;
}

// mode 0: relative (strongest 100), 1: absolute m|F|²·LP/V² with dispersion (empty without it), 2: m|F|² alone, with the
// dispersion where tabulated (*disp says whether it was)
QVector<Reflection> pattern(const Phase &p, double lambda, double tthMax, double tthMin, int mode, bool *disp = nullptr) {
    const bool absolute = mode == 1;
    QVector<Reflection> out;
    if (p.atoms.isEmpty() && !p.sticks.isEmpty()) {   // a card: its lines at this wavelength (the cell, when refined, moves them)
        // listed d-spacings stand; only a cell refined on this scan moves them
        const bool cell = p.cellRefined && validCell(p) && std::all_of(p.sticks.cbegin(), p.sticks.cend(), [](const Reflection &r) { return r.h || r.k || r.l; });
        double top = 0;
        for (const Reflection &r : p.sticks) {
            Reflection q = r;
            if (cell) q.d = p.d(r.h, r.k, r.l);
            q.tth = twoTheta(q.d, lambda);
            if (std::isfinite(q.tth) && q.tth >= tthMin && q.tth <= tthMax) out << q, top = std::max(top, q.intensity);
        }
        for (auto &r : out) r.intensity = top > 0 ? 100 * r.intensity / top : 100;
        std::sort(out.begin(), out.end(), [](const Reflection &a, const Reflection &b) { return a.tth < b.tth; });
        return out;
    }
    if (!validCell(p) || !(lambda > 0.1)) return out;
    const M3 gs = inv(metric(p.a, p.b, p.c, p.alpha, p.beta, p.gamma));
    const double smax = std::sin(std::min(tthMax, 179.0) / 2 * kDeg) / lambda * 2;   // 1/d max
    const double smin = std::sin(std::max(tthMin, 0.0) / 2 * kDeg) / lambda * 2;
    // index limits: |h| ≤ a × (1/d)max is enough for any cell (|h| = |r·a*| ≤ |r||a|)
    const int hm = int(p.a * smax) + 1, km = int(p.b * smax) + 1, lm = int(p.c * smax) + 1;
    if (double(2 * hm + 1) * (2 * km + 1) * (2 * lm + 1) > 4e6) return out;   // a cell too large for a powder pattern here
    const QVector<Site> cell = sitesOf(p);
    struct Raw { int h, k, l; double qq, f2; };
    QVector<Raw> raw;
    QHash<QString, std::complex<double>> fcache, extra;
    if (mode >= 1) {
        bool all = true;
        for (const Site &st : cell) {
            const Dispersion d = dispersion(st.el, lambda);
            if (!std::isfinite(d.f1)) { all = false; break; }
            extra.insert(st.el, {d.f1, d.f2});
        }
        if (!all && absolute) return out;
        if (!all) extra.clear();
        if (disp) *disp = all;
    }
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
                    if (it == fcache.end()) it = fcache.insert(st.el, f0(st.el, s) + extra.value(st.el));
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
            // ties broken by (h, k, l), so a cubic {h00} is named h00, never 00l (00l lines are judged apart as basal)
            auto sum = [](const Raw &r) { return r.h + r.k + r.l; };
            if (key(raw[j]) > key(raw[best]) || (key(raw[j]) == key(raw[best]) && (sum(raw[j]) > sum(raw[best])
                || (sum(raw[j]) == sum(raw[best]) && std::tie(raw[j].h, raw[j].k, raw[j].l) > std::tie(raw[best].h, raw[best].k, raw[best].l))))) best = j;
        }
        const double d = 1 / std::sqrt(raw[i].qq), th = std::asin(lambda / (2 * d));
        const double lp = (1 + std::pow(std::cos(2 * th), 2)) / (std::pow(std::sin(th), 2) * std::cos(th));
        const double I = cell.isEmpty() ? 0 : raw[i].f2 * mult * (mode == 2 ? 1 : lp);
        if (!cell.isEmpty() && raw[i].f2 < 1e-6) continue;   // systematic absence
        out.push_back({raw[best].h, raw[best].k, raw[best].l, mult, d, 2 * th / kDeg, I});
    }
    // reflections overlapping at the same d but with different |F|² (merohedral cases) stay separate entries;
    // 100 is the strongest d, summed over such entries (out is in ascending 1/d)
    for (int i = 0; i < out.size();) {
        int j = i;
        double sumI = 0;
        while (j < out.size() && std::abs(out[j].d - out[i].d) < 1e-5 * out[i].d) sumI += out[j++].intensity;
        top = std::max(top, sumI);
        i = j;
    }
    if (mode == 2) {
        std::sort(out.begin(), out.end(), [](const Reflection &a, const Reflection &b) { return a.tth < b.tth; });
        return out;
    }
    const double v2 = p.volume() * p.volume();
    for (auto &r : out) r.intensity = absolute ? r.intensity / v2 : top > 0 ? 100 * r.intensity / top : 100;
    std::sort(out.begin(), out.end(), [](const Reflection &a, const Reflection &b) { return a.tth < b.tth; });
    return out;
}
}  // namespace

QVector<Reflection> powderPattern(const Phase &p, double lambda, double tthMax, double tthMin) { return pattern(p, lambda, tthMax, tthMin, 0); }

QVector<Reflection> structureLines(const Phase &p, double lambda, double tthMax, double tthMin, bool *disp) {
    return p.atoms.isEmpty() ? QVector<Reflection>() : pattern(p, lambda, tthMax, tthMin, 2, disp);
}

double StructureTerms::f2(int g, double s) const {
    const Group &G = groups[g];
    std::complex<double> fa = 0, fb = 0;
    for (int j = 0; j < el.size(); ++j) {
        const std::complex<double> f = (f0(el[j], s) + fp[j]) * std::exp(-B[j] * s * s);
        fa += f * G.A[j], fb += f * std::conj(G.A[j]);
    }
    return G.mult * (std::norm(fa) + std::norm(fb)) / 2;
}

StructureTerms structureTerms(const Phase &p, double lambda, double qMin, double qMax) {
    StructureTerms t;
    t.qMin = qMin, t.qMax = qMax;
    if (p.atoms.isEmpty() || !validCell(p) || !(lambda > 0.1) || !(qMax > qMin)) return t;
    const M3 gs = inv(metric(p.a, p.b, p.c, p.alpha, p.beta, p.gamma));
    const int hm = int(p.a * qMax) + 1, km = int(p.b * qMax) + 1, lm = int(p.c * qMax) + 1;
    if (double(2 * hm + 1) * (2 * km + 1) * (2 * lm + 1) > 4e6 || hm > 2000 || km > 2000 || lm > 2000) return t;
    const QVector<Site> cell = sitesOf(p);
    QVector<int> kind;   // per site
    bool all = true;
    for (const Site &st : cell) {
        int j = 0;
        while (j < t.el.size() && !(t.el[j] == st.el && std::abs(t.B[j] - st.B) < 1e-9)) ++j;
        if (j == t.el.size()) {
            const Dispersion d = dispersion(st.el, lambda);
            all &= std::isfinite(d.f1);
            t.el << st.el, t.B << st.B, t.fp << (std::isfinite(d.f1) ? std::complex<double>(d.f1, d.f2) : std::complex<double>(0, 0));
        }
        kind << j;
    }
    if (!all) std::fill(t.fp.begin(), t.fp.end(), std::complex<double>(0, 0));
    t.dispersion = all;
    struct Raw { int h, k, l; double qq; };
    QVector<Raw> raw;
    for (int h = -hm; h <= hm; ++h)
        for (int k = -km; k <= km; ++k)
            for (int l = -lm; l <= lm; ++l) {
                if (!h && !k && !l) continue;
                const double qq = q(gs, h, k, l);
                if (qq > qMax * qMax || qq < qMin * qMin) continue;
                raw.push_back({h, k, l, qq}), t.all.insert(StructureTerms::hklKey(h, k, l));
            }
    std::sort(raw.begin(), raw.end(), [](const Raw &a, const Raw &b) { return std::tie(a.qq, a.h, a.k, a.l) < std::tie(b.qq, b.h, b.k, b.l); });
    QSet<qint64> used;
    for (const Raw &r : raw) {
        const qint64 key = StructureTerms::hklKey(r.h, r.k, r.l);
        if (used.contains(key)) continue;
        // the orbit: h·R for every operator, and the Friedel mates
        QSet<qint64> orbit;
        orbit << key << StructureTerms::hklKey(-r.h, -r.k, -r.l);
        for (const SymOp &o : p.ops) {
            double v[3] = {0, 0, 0};
            for (int j = 0; j < 3; ++j) v[j] = r.h * o.r[0][j] + r.k * o.r[1][j] + r.l * o.r[2][j];
            const int a = int(std::lround(v[0])), b = int(std::lround(v[1])), c = int(std::lround(v[2]));
            orbit << StructureTerms::hklKey(a, b, c) << StructureTerms::hklKey(-a, -b, -c);
        }
        int mult = 0;
        for (qint64 m : orbit) if (t.all.contains(m) && !used.contains(m)) used.insert(m), ++mult;
        StructureTerms::Group g{r.h, r.k, r.l, mult, QVector<std::complex<double>>(t.el.size(), 0)};
        for (int i = 0; i < cell.size(); ++i) {
            const double ph = 2 * kPi * (r.h * cell[i].x + r.k * cell[i].y + r.l * cell[i].z);
            g.A[kind[i]] += cell[i].occ * std::complex<double>(std::cos(ph), std::sin(ph));
        }
        t.groups << g;
        if (!(t.f2(int(t.groups.size()) - 1, std::sqrt(r.qq) / 2) >= 1e-6 * mult)) t.groups.removeLast();   // systematic absence
    }
    return t;
}

QVector<Reflection> absolutePattern(const Phase &p, double lambda, double tthMax, double tthMin) {
    return p.atoms.isEmpty() ? QVector<Reflection>() : pattern(p, lambda, tthMax, tthMin, 1);
}

QMap<QString, double> formulaAtoms(const QString &formula) {
    QString t;
    for (const QChar &c : formula) t += c.unicode() >= 0x2080 && c.unicode() <= 0x2089 ? QChar('0' + c.unicode() - 0x2080) : c;
    t.remove(QLatin1Char(' '));
    t.remove(QLatin1Char('\''));
    static const QRegularExpression tok(QStringLiteral("\\G(?:([A-Z][a-z]?)|(\\()|(\\)))(\\d*\\.?\\d*)"));
    QVector<QMap<QString, double>> stack{{}};
    int at = 0;
    while (at < t.size()) {
        const auto m = tok.match(t, at);
        if (!m.hasMatch()) return {};
        const double n = m.captured(4).isEmpty() ? 1 : m.captured(4).toDouble();
        if (!m.captured(1).isEmpty()) {
            if (!knownElement(m.captured(1))) return {};
            stack.last()[m.captured(1)] += n;
        } else if (!m.captured(2).isEmpty()) {
            if (!m.captured(4).isEmpty()) return {};
            stack.push_back({});
        } else {
            if (stack.size() < 2) return {};
            const auto in = stack.takeLast();
            for (auto i = in.cbegin(); i != in.cend(); ++i) stack.last()[i.key()] += n * i.value();
        }
        at = int(m.capturedEnd());
    }
    return stack.size() == 1 ? stack.first() : QMap<QString, double>();
}

CellContent cellContent(const Phase &p) {
    CellContent c;
    const auto named = formulaAtoms(p.formula);
    for (const Site &s : sitesOf(p)) c.atoms[s.el] += s.occ;
    if (p.atoms.isEmpty()) c.atoms = named;
    else {   // formula units per cell from the elements that have sites; then the elements without a site
        QVector<double> z;
        for (auto i = c.atoms.cbegin(); i != c.atoms.cend(); ++i) if (named.value(i.key()) > 0) z << i.value() / named.value(i.key());
        std::sort(z.begin(), z.end());
        if (!z.isEmpty())
            for (auto i = named.cbegin(); i != named.cend(); ++i)
                if (!c.atoms.contains(i.key())) c.atoms[i.key()] = i.value() * z[z.size() / 2], c.added << i.key();
    }
    c.mass = 0;
    for (auto i = c.atoms.cbegin(); i != c.atoms.cend(); ++i) c.mass += i.value() * dispersion(i.key(), 1.540598).mass;
    c.known = !c.atoms.isEmpty() && c.mass > 0;
    return c;
}

namespace {
double binomTail(int n, int k, double p) {   // P(X ≥ k), X ~ Bin(n, p)
    if (k <= 0) return 1;
    double sum = 0, lg = 0;
    for (int j = 0; j <= n; ++j) {
        if (j > 0) lg += std::log(double(n - j + 1) / j);
        if (j >= k) sum += std::exp(lg + j * std::log(std::max(p, 1e-300)) + (n - j) * std::log(std::max(1 - p, 1e-300)));
    }
    return std::min(1.0, sum);
}

struct Cover {   // the share of the scan within ±t of some measured peak: the chance a random line lands on one
    QVector<double> tt;
    double lo, hi;
    double at(double t) const {
        QVector<QPair<double, double>> iv;
        for (double p : tt) iv << qMakePair(std::max(lo, p - t), std::min(hi, p + t));
        double covered = 0, end = -1e9;
        for (const auto &v : iv) {   // tt is sorted
            if (v.second <= end) continue;
            covered += v.second - std::max(v.first, end);
            end = v.second;
        }
        return std::clamp(covered / std::max(hi - lo, 1e-9), 1e-6, 0.999);
    }
};

// one phase against the peaks. dTol: relative d mismatch allowed on top of tol (a loose first pass for a cell that
// differs from the reference); refined: cell parameters already fitted to these peaks (taken off the chance test)
// The verdict from the lines found, the chance test and the intensities. Peaks in `shared` belong to phases already
// found: their areas include those phases, so they are left out of the intensity test (they still count as found).
void judge(const Pattern &pt, Match &m, const QSet<int> &shared) {
    double oneOff = INFINITY;   // how far the nearest line lies from its peak, unshifted: what counts when there is only one
    for (int i = 0; i < m.refl.size(); ++i)
        if (m.peakOf[i] >= 0 && m.refl[i].intensity >= 2) oneOff = std::min(oneOff, std::abs(pt.peaks[m.peakOf[i]].tth - m.refl[i].tth));
    // intensities: a phase that is there gives observed/calculated ratios that agree within texture (here 4×) over
    // its lines; lines that only coincide with other phases' peaks scatter. Largest group of ratios within 4×:
    // plate-like crystals (graphite, clays) lie flat: their 00l lines are scaled apart from the rest,
    // so the two groups are judged each on its own
    m.textured.clear();
    {
        // cubic phases have no basal lines, but rolled foils (Cu, Al) and sheets are textured: one family of lines
        // ({h00}, {hh0} or {hhh}) may be scaled apart from the rest, when that makes more of the intensities agree
        const bool cubic = m.cell.system == QLatin1String("cubic");
        auto family = [](const Reflection &r) {
            const int h = std::abs(r.h), k = std::abs(r.k), l = std::abs(r.l);
            const int zeros = (h == 0) + (k == 0) + (l == 0);
            if (zeros == 2) return 1;                                              // h00
            if (zeros == 1 && (h == k || k == l || h == l)) return 2;              // hh0
            if (zeros == 0 && h == k && k == l) return 3;                          // hhh
            return 0;
        };
        QMap<int, double> calc;
        QMap<int, bool> basal;
        QMap<int, int> fam;   // per peak: the family all its lines belong to, or 0
        QMap<int, QString> famHkl;
        for (int i = 0; i < m.refl.size(); ++i)
            if (m.peakOf.value(i, -1) >= 0 && m.refl[i].intensity >= 2 && !shared.contains(m.peakOf[i])) {
                const int k = m.peakOf[i];
                const bool b = !cubic && m.refl[i].h == 0 && m.refl[i].k == 0 && m.refl[i].l != 0;
                const int f = family(m.refl[i]);
                fam[k] = !calc.contains(k) ? f : (fam[k] == f ? f : 0);
                if (f && !famHkl.contains(k)) famHkl[k] = QStringLiteral("%1%2%3").arg(std::abs(m.refl[i].h)).arg(std::abs(m.refl[i].k)).arg(std::abs(m.refl[i].l));
                calc[k] += m.refl[i].intensity;
                basal[k] = (basal.contains(k) ? basal[k] : true) && b;
            }
        // the most ratios within 4× of each other, per group, summed over the groups; also the median of that agreeing set
        struct Agree { int n = 0; double centre = 0; };
        auto agree = [](QVector<double> g) {
            std::sort(g.begin(), g.end());
            Agree r;
            for (int a = 0, b = 0; a < g.size(); ++a) {
                while (b < g.size() && g[b] - g[a] <= std::log(4.0)) ++b;
                if (b - a > r.n) {
                    r.n = b - a;
                    const int n = b - a;
                    r.centre = n % 2 ? g[a + n / 2] : (g[a + n / 2 - 1] + g[a + n / 2]) / 2;
                }
            }
            return r;
        };
        auto split = [&](int apart, QVector<double> *g0, QVector<double> *g1, QStringList *hkl, QSet<int> *peaks) {
            for (auto it = calc.cbegin(); it != calc.cend(); ++it) {
                if (!(pt.peaks[it.key()].area > 0)) continue;
                const double v = std::log(pt.peaks[it.key()].area / it.value());
                const bool own = apart ? fam.value(it.key()) == apart : basal[it.key()];
                (own ? *g1 : *g0) << v;
                if (own && hkl) *hkl << famHkl.value(it.key());
                if (own && peaks) *peaks << it.key();
            }
        };
        QVector<double> g0, g1;
        split(0, &g0, &g1, nullptr, nullptr);
        m.consistent = agree(g0).n + agree(g1).n, m.peaksHit = g0.size() + g1.size();
        m.texFamily = 0, m.texScale = 1, m.texBase = NAN, m.texPeaks.clear(), m.textured.clear();
        const int plainConsistent = m.consistent;
        // texture (rolled foil, sheet): tried only when the plain test fails on intensities. One family may take its own
        // scale when all its lines agree with each other, the scale is within 50× of the rest, at least four lines are found
        // and at least two of the others agree among themselves; then the family counts as one agreeing observation
        // per line. A single wild line (500×) or a family whose orders disagree is never rescued.
        const double need = m.chance < 1e-3 ? 0.6 : 0.8;   // the share Present asks for at this chance
        const bool plainFits = m.peaksHit > 0 && m.consistent >= need * m.peaksHit && m.consistent >= 3;
        if (cubic && !plainFits && m.peaksHit >= 4) {
            int best = 0, bestC = m.consistent;
            double bestDev = 0;
            for (int f = 1; f <= 3; ++f) {
                QVector<double> a0, a1;
                split(f, &a0, &a1, nullptr, nullptr);
                if (a1.isEmpty()) continue;
                const Agree r0 = agree(a0), r1 = agree(a1);
                if (r0.n < 2 || r1.n != a1.size()) continue;              // the rest carries the test; the family agrees within
                if (r0.n < 0.6 * a0.size()) continue;                      // the rest must fit on its own
                bool wild = false;   // and no other line wildly off: rolled foils show a second family a few times (up to ~20×) off,
                for (double v : a0) wild = wild || std::abs(v - r0.centre) > std::log(20.0);   // a 500× line is not texture
                if (wild) continue;
                const double dev = std::abs(r1.centre - r0.centre);
                if (dev > std::log(50.0)) continue;                        // beyond what texture does
                const int c = r0.n + r1.n;
                if (c > bestC || (best && c == bestC && dev > bestDev)) best = f, bestC = c, bestDev = dev;
            }
            if (best) {
                QVector<double> a0, a1;
                QStringList hkl;
                split(best, &a0, &a1, &hkl, &m.texPeaks);
                m.consistent = bestC;
                m.texFamily = best;
                m.texScale = std::exp(agree(a1).centre - agree(a0).centre);
                m.texBase = std::exp(agree(a0).centre);   // the phase's own scale (observed area / calculated), for explainedBy
                const double x = m.texScale;
                hkl.removeDuplicates();
                m.textured = QStringLiteral("%1 %2× %3").arg(hkl.join(QStringLiteral("/")))
                                 .arg(x >= 1 ? x : 1 / x, 0, 'f', 1)
                                 .arg(x >= 1 ? QStringLiteral("stronger") : QStringLiteral("weaker"));
            }
            // texture is kept only when it makes the phase Present; otherwise the plain count stands and nothing is textured
            const bool presentWith = m.found >= 3 && m.score >= 0.6 && m.consistent >= 3 && m.consistent >= 0.6 * m.peaksHit
                && (m.chance < 1e-3 || (m.chance < 1e-2 && m.score >= 0.8 && m.consistent >= 0.8 * m.peaksHit));
            if (best && !presentWith) {
                m.consistent = plainConsistent;
                m.texFamily = 0, m.texScale = 1, m.texBase = NAN, m.texPeaks.clear(), m.textured.clear();
            }
            // a rolled foil shows two or more families many times too strong (Al: 220 and 311 a hundred times 111 and 200), which no
            // single family's scale describes. Its lines are then identified by their positions alone: four or more, every line in
            // range but one weak one found, by chance less than once in 10⁴. The intensities are not those of a powder.
            // two groups of lines: the weak ones (two or more) the baseline, the strong ones more than ten times above all of them.
            // A foil has two or more strong lines; a single wild line is not a foil
            int farStrong = 0;
            {
                QVector<double> all = g0 + g1;
                std::sort(all.begin(), all.end());
                int at = 0;   // the widest gap: all[at - 1] | all[at]
                for (int k = 2; k + 2 <= all.size(); ++k) if (at == 0 || all[k] - all[k - 1] > all[at] - all[at - 1]) at = k;
                if (at > 0 && all[at] - all[at - 1] > std::log(10.0)) farStrong = int(all.size()) - at;
            }
            if (!m.texFamily && !presentWith && farStrong >= 2 && m.missingStrong.isEmpty() && m.found >= 4 && m.found >= m.lines - 1 && m.chance < 1e-4 && m.score >= 0.8) {
                m.texFamily = 4, m.texScale = 1, m.texBase = NAN, m.texPeaks.clear();
                m.consistent = m.peaksHit;
                m.textured = QStringLiteral("line intensities far from a powder's");
            }
        }
    }
    const bool fits = m.peaksHit > 0 && m.consistent >= 0.6 * m.peaksHit;
    const QString missing = m.missingStrong.isEmpty() ? QString()
        : QStringLiteral("; strong line(s) missing (%1): preferred orientation, or another phase").arg(m.missingStrong.join(QStringLiteral(", ")));
    if (m.found >= 3 && m.score >= 0.6 && m.consistent >= 3 && fits
        && (m.chance < 1e-3 || (m.chance < 1e-2 && m.score >= 0.8 && m.consistent >= 0.8 * m.peaksHit))) {
        m.verdict = Match::Present;
        m.why = QStringLiteral("%1 of %2 lines found").arg(m.found).arg(m.lines) + missing;
        if (m.strongLines > 0)
            m.why += QStringLiteral(", judged on its %1 strongest: the weaker lines may be too weak to be seen").arg(m.strongLines);
        if (m.texFamily == 4)
            m.why += QStringLiteral("; identified by the positions of its lines: their intensities are far from a powder's, as in a rolled foil or sheet");
        else if (!m.textured.isEmpty())
            m.why += QStringLiteral("; textured: %1 than in a powder, consistent with preferred orientation as in a rolled foil or sheet").arg(m.textured);
    } else if (m.found >= 3 && m.peaksHit >= 3 && !fits && m.chance < 0.05 && m.score < 0.7) {
        m.verdict = Match::Absent;
        m.why = QStringLiteral("%1 of %2 lines fall on peaks, but their intensities do not fit this phase (%3 of %4 agree)")
                    .arg(m.found).arg(m.lines).arg(m.consistent).arg(m.peaksHit);
    } else if (m.found >= 3 && m.peaksHit >= 3 && !fits && m.chance < 0.05) {
        m.verdict = Match::Possible;
        m.why = QStringLiteral("%1 of %2 lines found, but their intensities agree only in part (%3 of %4): other phases may share its lines")
                    .arg(m.found).arg(m.lines).arg(m.consistent).arg(m.peaksHit) + missing;
    } else if (m.found == 1 && (m.lines > 1 || oneOff > 0.10)) {
        // one line is a position any phase can have: no evidence when other lines are missing, or when it has to be shifted to fit
        m.verdict = Match::Absent;
        m.why = m.lines > 1 ? QStringLiteral("only 1 of %1 lines found: no evidence").arg(m.lines)
                            : QStringLiteral("its only line in range fits only when shifted by %1°: no evidence").arg(oneOff, 0, 'f', 2);
    } else if (m.found >= 1 && m.score >= 0.5 && (m.chance < 0.05 || m.lines <= 2)) {
        m.verdict = Match::Possible;
        m.why = (m.lines <= 2 ? QStringLiteral("only %1 line(s) in range, %2 found: cannot confirm").arg(m.lines).arg(m.found)
                 : m.found < 3 ? QStringLiteral("only %1 of %2 lines found: cannot confirm").arg(m.found).arg(m.lines)
                               : QStringLiteral("%1 of %2 lines found, weaker evidence").arg(m.found).arg(m.lines)) + missing;
    } else {
        m.verdict = Match::Absent;
        m.why = QStringLiteral("%1 of %2 lines found (about %3 % of its lines would meet a peak by chance)").arg(m.found).arg(m.lines).arg(100 * m.cover, 0, 'f', 0);
    }
}

Match matchOne(const Pattern &pt, const QVector<Reflection> &refl, int ip, double shiftLo, double shiftHi, double tol, double dTol,
               const Cover &cov, int refined) {
    const double lo = cov.lo, hi = cov.hi;
    Match best;
    best.phase = ip;
    best.score = -1;
    for (double shift = shiftLo; shift <= shiftHi + 1e-9; shift += 0.01) {
        Match m;
        m.phase = ip, m.shift = shift;
        double total = 0, got = 0, pSum = 0;
        QVector<bool> hit(pt.peaks.size(), false);
        // lines: reflections closer than the tolerance merge into one (they cannot be told apart)
        struct Line { double tth, I, tol; int peak; QString hkl; };
        QVector<Line> lines;
        for (const Reflection &r : refl) {
            const double t = r.tth + shift;
            if (t < lo || t > hi) continue;
            const double tl = tol + 2 * std::tan(t / 2 * kDeg) * dTol / kDeg;
            int bi = -1;
            for (int k = 0; k < pt.peaks.size(); ++k)
                if (std::abs(pt.peaks[k].tth - t) <= tl && (bi < 0 || std::abs(pt.peaks[k].tth - t) < std::abs(pt.peaks[bi].tth - t))) bi = k;
            m.refl << r;
            m.peakOf << bi;
            const QString hkl = QStringLiteral("%1%2%3").arg(r.h).arg(r.k).arg(r.l);
            if (!lines.isEmpty() && t - lines.last().tth < tol) {
                Line &L = lines.last();
                L.tth = (L.tth * L.I + t * r.intensity) / std::max(L.I + r.intensity, 1e-12), L.I += r.intensity;
                if (L.peak < 0) L.peak = bi;
            } else lines.push_back({t, r.intensity, tl, bi, hkl});
        }
        double top = 0;
        for (const Line &L : lines) top = std::max(top, L.I);
        QVector<std::tuple<double, bool, double>> counted;   // the lines counted: intensity, found, chance to meet a peak
        for (const Line &L : lines) {
            if (L.I < 0.02 * top) continue;   // too weak to be expected
            total += L.I;
            if (L.peak >= 0 && hit[L.peak]) {   // unresolved from a line already on this peak: one observation, counted once
                got += L.I;
                continue;
            }
            ++m.lines;
            pSum += cov.at(L.tol);
            counted.push_back({L.I, L.peak >= 0, cov.at(L.tol)});
            if (L.peak >= 0) got += L.I, ++m.found, hit[L.peak] = true;
            else if (L.I >= 0.3 * top) m.missingStrong << QStringLiteral("%1 at %2°").arg(L.hkl).arg(L.tth, 0, 'f', 2);
        }
        m.score = total > 0 ? got / total : 0;
        m.explained = pt.peaks.isEmpty() ? 0 : double(std::count(hit.begin(), hit.end(), true)) / pt.peaks.size();
        m.cover = m.lines ? pSum / m.lines : 0;
        // parameters fitted to these peaks buy their matches: each takes one line off the test
        m.chance = binomTail(std::max(0, m.lines - refined), m.found - refined, m.cover);
        // the lines found are its strongest ones and every strong line is found: the weaker lines may be lost in the noise
        // (a broad hump, a phase with many weak lines). Then it is judged on its lines down to the weakest it needs: the
        // strongest k lines in range, every one of them found (five or more), cut only between lines of clearly different
        // intensity (a tie is never split), with the longest such k. The k is chosen from the scan, so the chance is
        // multiplied by the number of cuts there were to choose from.
        m.strongLines = 0;
        if (m.found >= 5 && m.found < m.lines && m.missingStrong.isEmpty()) {
            std::stable_sort(counted.begin(), counted.end(), [](const auto &a, const auto &b) { return std::get<0>(a) > std::get<0>(b); });
            auto cutAfter = [&](int k) { return k == counted.size() || std::get<0>(counted[k]) < std::get<0>(counted[k - 1]) * (1 - 1e-3); };
            int cuts = 0;
            for (int k = 5; k < counted.size(); ++k) cuts += cutAfter(k);
            double c = 0, bestC = 0;
            int bestK = 0;
            for (int k = 1; k < counted.size(); ++k) {
                const auto &[I, found, p] = counted[k - 1];
                if (!found) break;   // every line down to the cut found
                (void)I;
                c += p;
                if (k >= 5 && cutAfter(k)) bestK = k, bestC = c;
            }
            if (bestK > 0) {
                const double ch = std::min(1.0, binomTail(std::max(0, bestK - refined), bestK - refined, bestC / bestK) * std::max(1, cuts));
                if (ch < m.chance) m.strongLines = bestK, m.chance = ch, m.score = 1;
            }
        }
        auto key = [](const Match &x) { return std::make_tuple(-std::log10(std::max(x.chance, 1e-300)), x.score, -std::abs(x.shift)); };
        if (best.score < 0 || key(m) > key(best)) best = m;
    }
    Match &m = best;
    if (m.score < 0) m.score = 0;
    // the best of several zero shifts: about (range / tolerance + 1) independent tries, so the chance is multiplied by that
    m.chance = std::min(1.0, m.chance * std::max(1.0, (shiftHi - shiftLo) / tol + 1));
    judge(pt, m, {});
    return best;
}
}  // namespace

bool parseCard(const QString &text, const QString &fallbackName, QVector<Phase> *phases, QString *error) {
    const QStringList lines = text.split(QRegularExpression(QStringLiteral("\r?\n")));
    static const QRegularExpression sep(QStringLiteral("[\\s,;\\t]+")), pdf(QStringLiteral("\\b(\\d{2}-\\d{3}-\\d{4}|\\d{2}-\\d{4})\\b"));
    Phase p;
    p.name = fallbackName;
    // the table: a header with d or 2θ and an intensity, then rows of numbers
    int head = -1, cd = -1, ct = -1, ci = -1, ch = -1, ck = -1, cl = -1;
    for (int k = 0; k < lines.size() && head < 0; ++k) {
        const QStringList w = lines[k].trimmed().toLower().split(sep, Qt::SkipEmptyParts);
        int d = -1, t = -1, i = -1, h = -1, kk = -1, l = -1;
        for (int j = 0; j < w.size(); ++j) {
            const QString &x = w[j];
            if (d < 0 && (x == "d" || x.startsWith("d(") || x.startsWith("d-sp") || x == "d-spacing" || x == "dspacing" || x == "d(a)" || x == "d(å)")) d = j;
            else if (t < 0 && (x.contains("2theta") || x.contains("2-theta") || x.contains("2θ") || x == "2th" || x == "2t")) t = j;
            else if (i < 0 && (x == "i" || x.startsWith("int") || x.startsWith("i/i") || x.startsWith("i(") || x == "irel" || x == "i-rel")) i = j;
            else if (x == "h") h = j;
            else if (x == "k") kk = j;
            else if (x == "l") l = j;
        }
        if ((d >= 0 || t >= 0) && i >= 0) head = k, cd = d, ct = t, ci = i, ch = h, ck = kk, cl = l;
    }
    static const QRegularExpression rir(QStringLiteral("(?:I/Ic(?:or)?|RIR)\\b[^\\d\\n]{0,12}(\\d+\\.?\\d*)"), QRegularExpression::CaseInsensitiveOption);
    for (int k = 0; k < head && !std::isfinite(p.iic); ++k)
        if (const auto m = rir.match(lines[k]); m.hasMatch() && m.captured(1).toDouble() > 0.05 && m.captured(1).toDouble() < 100) p.iic = m.captured(1).toDouble();
    if (head < 0) {
        if (error) *error = QStringLiteral("no table with d (or 2θ) and intensity columns");
        return false;
    }
    // above the table: name, PDF number, cell, wavelength
    auto value = [&](const QString &key) {
        const QRegularExpression re(QStringLiteral("(?:^|[\\s,;])") + key + QStringLiteral("\\s*[=:]\\s*([0-9]+\\.?[0-9]*)"), QRegularExpression::CaseInsensitiveOption);
        for (int k = 0; k < head; ++k) {
            const auto m = re.match(lines[k]);
            if (m.hasMatch()) return m.captured(1).toDouble();
        }
        return double(NAN);
    };
    for (int k = 0; k < head; ++k) {
        const QString l = lines[k].trimmed();
        const auto m = pdf.match(l);
        if (m.hasMatch() && p.source.isEmpty()) p.source = QStringLiteral("PDF ") + m.captured(1);
        for (const char *key : {"name:", "chemical name:", "mineral name:", "compound name:", "formula:", "chemical formula:"})
            if (l.startsWith(QLatin1String(key), Qt::CaseInsensitive)) {
                const QString v = l.mid(int(qstrlen(key))).trimmed();
                if (!v.isEmpty() && (p.name == fallbackName || QLatin1String(key).contains(QLatin1String("name")))) p.name = v;
                if (QLatin1String(key).contains(QLatin1String("formula"))) p.formula = v;
            }
    }
    p.a = value(QStringLiteral("a")), p.b = value(QStringLiteral("b")), p.c = value(QStringLiteral("c"));
    double al = value(QStringLiteral("alpha")), be = value(QStringLiteral("beta")), ga = value(QStringLiteral("gamma"));
    for (int k = 0; k < head; ++k)   // AMCSD: "CELL PARAMETERS: a b c alpha beta gamma"
        if (lines[k].contains(QLatin1String("CELL PARAMETERS"), Qt::CaseInsensitive)) {
            const QStringList w = lines[k].section(QLatin1Char(':'), 1).trimmed().split(sep, Qt::SkipEmptyParts);
            if (w.size() >= 6) p.a = w[0].toDouble(), p.b = w[1].toDouble(), p.c = w[2].toDouble(), al = w[3].toDouble(), be = w[4].toDouble(), ga = w[5].toDouble();
        }
    if (p.name == fallbackName)   // AMCSD: the first non-empty line is the name
        for (int k = 0; k < head; ++k)
            if (!lines[k].trimmed().isEmpty()) {
                if (!lines[k].contains(QLatin1Char(':')) && !lines[k].contains(QLatin1Char('='))) p.name = lines[k].trimmed();
                break;
            }
    p.alpha = std::isfinite(al) ? al : 90, p.beta = std::isfinite(be) ? be : 90, p.gamma = std::isfinite(ga) ? ga : 90;
    // cards give only the free lengths: a alone is cubic, a and c tetragonal or hexagonal; a and b alone is incomplete
    const bool givenB = std::isfinite(p.b), givenC = std::isfinite(p.c);
    if (std::isfinite(p.a) && !givenB) p.b = p.a;
    if (std::isfinite(p.a) && !givenC) p.c = givenB ? NAN : p.a;
    double lam = value(QStringLiteral("wavelength"));
    if (!std::isfinite(lam)) lam = value(QStringLiteral("lambda"));
    bool assumed = false;
    for (int k = head + 1; k < lines.size(); ++k) {
        const QStringList w = lines[k].trimmed().split(sep, Qt::SkipEmptyParts);
        auto num = [&](int c) {
            if (c < 0 || c >= w.size()) return double(NAN);
            bool ok = false;
            const double v = QString(w[c]).remove(QLatin1Char('*')).toDouble(&ok);
            return ok ? v : double(NAN);
        };
        double d = num(cd);
        const double I = num(ci);
        if (!std::isfinite(d) && ct >= 0 && std::isfinite(num(ct))) {
            if (!std::isfinite(lam)) lam = 1.540598, assumed = true;
            d = dSpacing(num(ct), lam);
        }
        if (!(d > 0) || !std::isfinite(I) || I < 0) {
            if (!p.sticks.isEmpty() && w.isEmpty()) break;   // the table ends at a blank line
            continue;
        }
        Reflection r{0, 0, 0, 1, d, NAN, I};
        if (ch >= 0 && ck >= 0 && cl >= 0 && std::isfinite(num(ch) + num(ck) + num(cl))) r.h = int(num(ch)), r.k = int(num(ck)), r.l = int(num(cl));
        p.sticks << r;
    }
    if (p.sticks.isEmpty()) {
        if (error) *error = QStringLiteral("no lines in the table");
        return false;
    }
    if (assumed) p.notes << QStringLiteral("2θ converted to d with Cu Kα1 (the card gives no wavelength)");
    p.system = std::isfinite(p.a) ? crystalSystem(0, p) : QString();
    if (!std::isfinite(p.a)) p.a = p.b = p.c = NAN;
    phases->push_back(p);
    return true;
}

bool readCard(const QString &path, QVector<Phase> *phases, QString *error) {
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) {
        if (error) *error = f.errorString();
        return false;
    }
    if (f.size() > 16 << 20) {
        if (error) *error = QStringLiteral("larger than 16 MB");
        return false;
    }
    const int before = phases->size();
    if (!parseCard(QString::fromUtf8(f.readAll()), QFileInfo(path).completeBaseName(), phases, error)) return false;
    Phase &p = (*phases)[before];
    p.source = p.source.isEmpty() ? QFileInfo(path).fileName() : QFileInfo(path).fileName() + QStringLiteral(" (") + p.source + QStringLiteral(")");
    return true;
}

bool readReference(const QString &path, QVector<Phase> *phases, QString *error) {
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) {
        if (error) *error = f.errorString();
        return false;
    }
    const QByteArray head = f.read(65536);
    static const QRegularExpression cif(QStringLiteral("(^|\\n)\\s*data_\\S*"));
    if (path.endsWith(QLatin1String(".cif"), Qt::CaseInsensitive) || (cif.match(QString::fromUtf8(head)).hasMatch() && head.contains("_cell_length_a")))
        return readCif(path, phases, error);
    return readCard(path, phases, error);
}

static Phase atShare(const Phase &mix, double x) {   // the solid solution at composition x: cell linear between the ends, Li occupancy x
    Phase q = mix;
    const auto &e = mix.ends[0], &f = mix.ends[1];
    q.a = e[0] + x * (f[0] - e[0]), q.b = e[1] + x * (f[1] - e[1]), q.c = e[2] + x * (f[2] - e[2]);
    for (Atom &a : q.atoms) if (a.element == mix.mixElement) a.occ = x;
    return q;
}

Phase solidSolution(const Phase &without, const Phase &with, const QString &element, const QString &name, const QString &formula) {
    Phase mix = with;
    mix.ends = {{without.a, without.b, without.c}, {with.a, with.b, with.c}};
    mix.endNames = {without.name, with.name};
    mix.mixElement = element;
    mix.name = name, mix.formula = formula;
    mix.source = QStringLiteral("%1, %2").arg(with.source, without.source);
    return atShare(mix, 0.5);
}

QVector<Phase> phasesIn(const QString &folder) {
    QVector<Phase> out;
    QFile idx(folder + QStringLiteral("/index.csv"));
    if (!idx.open(QIODevice::ReadOnly | QIODevice::Text)) return out;
    QHash<QString, int> at;   // file: its place in out
    const QStringList lines = QString::fromUtf8(idx.readAll()).split(QLatin1Char('\n'), Qt::SkipEmptyParts);
    for (int k = 1; k < lines.size(); ++k) {
        const QStringList c = lines[k].split(QLatin1Char(','));
        const auto col = [&](int i) { return c.value(i).trimmed(); };
        if (col(0) == QLatin1String("mix")) {   // mix,name,formula,element,file without it,file with it
            if (at.contains(col(4)) && at.contains(col(5))) out << solidSolution(out[at[col(4)]], out[at[col(5)]], col(3), col(1), col(2));
            continue;
        }
        QVector<Phase> one;
        QFile f(folder + QLatin1Char('/') + col(0));
        if (!f.open(QIODevice::ReadOnly) || !parseCif(QString::fromUtf8(f.readAll()), &one, nullptr) || one.isEmpty()) continue;
        one[0].name = col(1);
        one[0].airSensitive = col(2) == QLatin1String("air");
        static const QRegularExpression id(QStringLiteral("_(\\d{7})\\.cif$"));
        if (id.match(col(0)).hasMatch()) one[0].source = QStringLiteral("COD ") + id.match(col(0)).captured(1);
        at[col(0)] = int(out.size());
        out << one[0];
    }
    return out;
}

QString ownPhaseFolder() { return QStandardPaths::writableLocation(QStandardPaths::GenericDataLocation) + QStringLiteral("/LibreXRD/phases"); }

bool sameCrystal(const Phase &a, const Phase &b) {
    if (a.atoms.isEmpty() || b.atoms.isEmpty() || !a.ends.isEmpty() || !b.ends.isEmpty()) return false;
    if (a.system != b.system || a.ops.size() != b.ops.size()) return false;
    for (auto [x, y] : {std::pair{a.a, b.a}, std::pair{a.b, b.b}, std::pair{a.c, b.c}})
        if (!(std::abs(x / y - 1) < 0.01)) return false;
    for (auto [x, y] : {std::pair{a.alpha, b.alpha}, std::pair{a.beta, b.beta}, std::pair{a.gamma, b.gamma}})
        if (!(std::abs(x - y) < 1)) return false;
    QSet<QString> ea, eb;
    for (const Atom &t : a.atoms) ea << t.element;
    for (const Atom &t : b.atoms) eb << t.element;
    if (ea != eb) return false;
    // the same content per cell (occupancies, vacancies) and the same calculated lines (positions of the atoms; independent
    // of the origin chosen): anything else may be a different structure, and both are kept
    const CellContent ca = cellContent(a), cb = cellContent(b);
    for (auto i = ca.atoms.cbegin(); i != ca.atoms.cend(); ++i)
        if (!(std::abs(i.value() - cb.atoms.value(i.key())) <= 0.02 * std::max(i.value(), 1.0))) return false;
    auto lines = [](const Phase &p) {
        QVector<Reflection> v;
        for (const Reflection &r : powderPattern(p, 1.540598, 100)) if (r.intensity >= 3) v << r;
        std::sort(v.begin(), v.end(), [](const Reflection &x, const Reflection &y) { return x.d > y.d; });
        return v;
    };
    const QVector<Reflection> la = lines(a), lb = lines(b);
    if (la.size() != lb.size()) return false;
    for (int i = 0; i < la.size(); ++i)
        if (!(std::abs(la[i].d / lb[i].d - 1) < 0.015 && std::abs(la[i].intensity - lb[i].intensity) <= 4)) return false;
    return true;
}

void dropBuiltInRepeats(QVector<Phase> *phases) {
    QVector<Phase> out;
    for (const Phase &p : *phases) {
        bool repeated = false;
        if (p.builtIn)
            for (const Phase &q : *phases) if (!q.builtIn && sameCrystal(p, q)) { repeated = true; break; }
        if (!repeated) out << p;
    }
    *phases = out;
}

QVector<Phase> builtInPhases() {
    initPhaseResources();
    QVector<Phase> v = phasesIn(QStringLiteral(":/phases"));
    for (Phase &p : v) p.builtIn = true;
    v += phasesIn(ownPhaseFolder());
    dropBuiltInRepeats(&v);
    return v;
}

static CellFit refineLines(const Pattern &pt, const Phase &p, const Match &m, const QSet<int> &exclude, bool displaced);

namespace {
// A solid solution: every composition between the end members is tried in small steps, the cell is refined on the lines
// found and the match made again with that cell. It is named only when the evidence is clear (Present) and the refined
// cell lies between the end members on all three axes, at one and the same composition.
Match matchMix(const Pattern &pt, const Phase &mix, int ip, double tol, const Cover &cov) {
    Match none;
    none.phase = ip, none.cell = mix, none.why = QStringLiteral("no cell between the end members fits");
    constexpr int steps = 19;   // x = 0.05 … 0.95
    const double lo = std::max(0.0, cov.lo - 1), hi = cov.hi + 1;
    QVector<Match> tries;
    for (int i = 1; i <= steps; ++i) {
        const Phase q = atShare(mix, i / double(steps + 1));
        Match m = matchOne(pt, powderPattern(q, pt.l1, hi, lo), ip, -0.30, 0.30, tol, 0.002, cov, 0);
        m.cell = q;
        if (m.found >= 5) tries << m;
    }
    std::sort(tries.begin(), tries.end(), [](const Match &a, const Match &b) { return std::make_tuple(a.chance, -a.score) < std::make_tuple(b.chance, -b.score); });
    const auto &e = mix.ends[0], &f = mix.ends[1];
    for (int i = 0; i < std::min(5, int(tries.size())); ++i) {
        const CellFit c = refineCell(pt, tries[i].cell, tries[i]);
        if (!c.ok || std::abs(c.zero) > 0.30) continue;
        const double v0 = e[0] * e[1] * e[2], v1 = f[0] * f[1] * f[2], x = (c.volume - v0) / (v1 - v0);
        const double xa = (c.a - e[0]) / (f[0] - e[0]), xb = (c.b - e[1]) / (f[1] - e[1]), xc = (c.c - e[2]) / (f[2] - e[2]);
        // near an end the end member itself is the answer; a and b carry the composition, c hardly changes (0.09 Å)
        if (!(x > 0.1 && x < 0.9) || std::abs(xa - xb) > 0.25 || std::abs(x - (xa + xb) / 2) > 0.15 || !(xc > -0.35 && xc < 1.35)) continue;
        Phase q = atShare(mix, x);
        q.a = c.a, q.b = c.b, q.c = c.c, q.cellRefined = true;
        Match s = matchOne(pt, powderPattern(q, pt.l1, hi, lo), ip, std::max(-0.30, c.zero - 0.03), std::min(0.30, c.zero + 0.03), tol, 0, cov, c.parameters);
        s.cell = q, s.x = x;
        if (c.zeroFixed) s.chance *= (0.60 / tol + 1) / ((std::min(0.30, c.zero + 0.03) - std::max(-0.30, c.zero - 0.03)) / tol + 1);   // the zero of the wide search, as for the other phases
        s.chance = std::min(1.0, s.chance * steps);   // the compositions tried
        judge(pt, s, {});
        if (s.verdict == Match::Present) return s;
    }
    return none;
}
}  // namespace

// ---- minor phases beside a clear one -------------------------------------------------------------------------------
// A phase of many lines leaves few peaks over, and a minor phase must be judged on those: a line that falls on a line of
// the clear phase is no evidence. The clear phase also gives the offset of the scan, so the lines of the others are
// expected within a few hundredths of a degree.
namespace {
// the relative change of all axes that this phase's lines ask for, fitted together with a free offset
double cellChange(const Pattern &pt, const Phase &ref, const Match &m) {
    double n = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (int i = 0; i < m.refl.size(); ++i) {
        const Reflection &r = m.refl[i];
        const double sine = pt.l1 / (2 * ref.d(r.h, r.k, r.l));
        if (m.peakOf[i] < 0 || r.intensity < 2 || !(sine > 0 && sine < 1)) continue;
        const double th = std::asin(sine), x = -2 * std::tan(th) / kDeg, y = pt.peaks[m.peakOf[i]].tth - 2 * th / kDeg, w = std::sqrt(r.intensity);
        n += w, sx += w * x, sy += w * y, sxx += w * x * x, sxy += w * x * y;
    }
    const double det = n * sxx - sx * sx;
    return det > 1e-6 * n * n ? std::abs((n * sxy - sx * sy) / det) : INFINITY;
}

// ---- cubic look-alikes: two cells within 1.5 % ----------------------------------------------------------------------
// Si, CaF₂ and CeO₂ (Al and LiF; NiO and LaB₆) have lines at nearly the same angles. A displaced sample moves its lines by
// s·cos θ and so looks like another cell. Each reference is asked: how well do its own cell, a zero error, a displacement
// and its intensities explain the measured lines?
// χ² of the positions (own: of this reference's lines alone), of the intensities; the change of cell in standard errors
struct Fits { double lines = 0, own = 0, sizes = 0, cell = 0; int used = 0; bool ok = false; };

// the measured lines to which another phase gives a noticeable part (one that is there and not of the group asked about)
QSet<int> linesOf(const Pattern &pt, const Match &o, const QSet<int> &asked) {
    QVector<double> scales;   // area per calculated intensity, on the lines of its own
    for (int min : {10, 2}) {
        for (int i = 0; i < o.refl.size(); ++i)
            if (o.peakOf[i] >= 0 && o.refl[i].intensity >= min && !asked.contains(o.peakOf[i])) scales << pt.peaks[o.peakOf[i]].area / o.refl[i].intensity;
        if (!scales.isEmpty()) break;
    }
    std::sort(scales.begin(), scales.end());
    const double scale = scales.isEmpty() ? INFINITY : scales[scales.size() / 2];
    QSet<int> out;
    for (int i = 0; i < o.refl.size(); ++i)
        for (int k = 0; k < pt.peaks.size(); ++k)   // also a line hidden in the flank of a stronger peak: it moves and widens that peak
            if ((k == o.peakOf[i] || std::abs(o.refl[i].tth + o.shift - pt.peaks[k].tth) < std::max(0.15, pt.peaks[k].fwhm)) && o.refl[i].intensity * scale > 0.05 * pt.peaks[k].area) out << k;
    return out;
}

double solve(std::vector<std::vector<double>> n, std::vector<double> g, std::vector<double> *x) {   // N x = g; returns g·x
    const int k = int(g.size());
    const std::vector<double> g0 = g;
    for (int c = 0; c < k; ++c)   // N is positive definite (each parameter has a limit): no pivoting
        for (int r = 0; r < k; ++r) {
            if (r == c) continue;
            const double f = n[r][c] / n[c][c];
            for (int j = c; j < k; ++j) n[r][j] -= f * n[c][j];
            g[r] -= f * g[c];
        }
    double sum = 0;
    x->resize(k);
    for (int c = 0; c < k; ++c) (*x)[c] = g[c] / n[c][c], sum += g0[c] * (*x)[c];
    return sum;
}

// a: the match that gives the measured lines; ref: the reference asked; clear: another phase that shows the offset, or null;
// foreign: the lines of all other phases, clear among them; mixed: those that clear shares with one of the others
Fits howWell(const Pattern &pt, const Match &a, const Phase &ref, const Phase &other, const Match *clear, const Phase *clearRef, const QSet<int> &foreign, const QSet<int> &mixed) {
    constexpr double kZero = 0.05, kDisplaced = 0.25, kCell = 0.0007, kClearCell = 0.0015, kPosition = 0.006, kSize = 0.35;
    Fits f;
    const double lo = std::min(pt.scan.tth.first(), pt.scan.tth.last()), hi = std::max(pt.scan.tth.first(), pt.scan.tth.last());
    const auto byN = [&](const Phase &p) {   // h²+k²+l² -> intensity
        QMap<int, double> I;
        for (const Reflection &r : powderPattern(p, pt.l1, 179, 0)) I[r.h * r.h + r.k * r.k + r.l * r.l] += r.intensity;
        return I;
    };
    const QMap<int, double> mine = byN(ref), theirs = byN(other);
    QMap<int, int> peak;
    for (int i = 0; i < a.refl.size(); ++i)
        if (a.peakOf[i] >= 0 && a.refl[i].intensity >= 2) peak[a.refl[i].h * a.refl[i].h + a.refl[i].k * a.refl[i].k + a.refl[i].l * a.refl[i].l] = a.peakOf[i];
    const int k = clear ? 4 : 3;
    std::vector<std::vector<double>> n(k, std::vector<double>(k, 0));
    std::vector<double> g(k, 0), x;
    n[0][0] = 1 / (kZero * kZero), n[1][1] = 1 / (kDisplaced * kDisplaced), n[2][2] = 1 / (kCell * kCell);
    if (clear) n[3][3] = 1 / (kClearCell * kClearCell);
    double yy = 0;
    int used = 0;
    struct Line { double y, sig, cosine, tangent; };
    QVector<Line> own;
    const auto line = [&](double d, int pk, int cell, double extra) {
        const double sine = pt.l1 / (2 * d);
        if (!(sine < 1) || !pt.peaks[pk].fitted) return;
        const double th = std::asin(sine), y = pt.peaks[pk].tth - 2 * th / kDeg, sig = std::hypot(std::isfinite(pt.peaks[pk].sigmaTth) ? pt.peaks[pk].sigmaTth : 0.02, kPosition, extra);
        std::vector<double> J(k, 0);
        J[0] = 1, J[1] = std::cos(th), J[cell] = -2 * std::tan(th) / kDeg;
        for (int r = 0; r < k; ++r) { g[r] += J[r] * y / (sig * sig); for (int c = 0; c < k; ++c) n[r][c] += J[r] * J[c] / (sig * sig); }
        yy += y * y / (sig * sig);
        if (cell == 2) own << Line{y, sig, std::cos(th), std::tan(th)};
    };
    for (auto it = peak.cbegin(); it != peak.cend(); ++it)
        if (!foreign.contains(it.value())) line(ref.a / std::sqrt(double(it.key())), it.value(), 2, 0), ++used;
    if (clear) {
        QSet<int> asked(peak.cbegin(), peak.cend()), seen;
        for (int i = 0; i < clear->refl.size(); ++i) {
            const int pk = clear->peakOf[i];
            if (pk < 0 || asked.contains(pk) || mixed.contains(pk) || seen.contains(pk) || clear->refl[i].intensity < 10) continue;
            seen << pk, line(clearRef->d(clear->refl[i].h, clear->refl[i].k, clear->refl[i].l), pk, 3, 0.015);
        }
    }
    if (used < 2) return f;
    f.used = used;
    f.lines = yy - solve(n, g, &x);
    f.cell = std::abs(x[2]) / kCell;
    f.own = x[0] * x[0] / (kZero * kZero) + x[1] * x[1] / (kDisplaced * kDisplaced) + f.cell * f.cell;
    for (const Line &q : own) f.own += std::pow((q.y - x[0] - x[1] * q.cosine + 2 * x[2] * q.tangent / kDeg) / q.sig, 2);
    // intensities: every line that one of the two references has, found or not
    struct Size { double seen, calc, floor, cap; };
    QVector<Size> sizes;
    QVector<double> widths;
    for (int pk : peak) if (pt.peaks[pk].fwhm > 0) widths << pt.peaks[pk].fwhm;
    if (widths.isEmpty()) return f;
    std::sort(widths.begin(), widths.end());
    const double fwhm = widths[widths.size() / 2];
    QSet<int> all;
    for (const auto &m : {mine, theirs}) for (auto it = m.cbegin(); it != m.cend(); ++it) if (it.value() >= 2) all << it.key();
    for (int N : all) {
        const double sine = pt.l1 * std::sqrt(double(N)) / (2 * ref.a * (1 + x[2]));   // where the lines found say it is
        if (!(sine < 1)) continue;
        const double th = std::asin(sine), t = 2 * th / kDeg + x[0] + x[1] * std::cos(th), Im = mine.value(N), It = theirs.value(N);
        if (t < lo + 0.5 || t > hi - 0.5) continue;
        int pk = peak.value(N, -1);
        bool hidden = false;
        for (int q = 0; q < pt.peaks.size(); ++q) {
            const double off = std::abs(pt.peaks[q].tth - t);
            if (foreign.contains(q) && off < 0.4) hidden = true;
            if (pk < 0 && off < 0.15) pk = q;
        }
        if (hidden) continue;
        double seen = 0, floor = 0;
        if (pk >= 0) seen = pt.peaks[pk].area, floor = pt.peaks[pk].snr > 0 ? 2 * seen / pt.peaks[pk].snr : 0;
        else {
            double level = 0;
            int c = 0;
            for (int i = 0; i < pt.scan.tth.size(); ++i) if (std::abs(pt.scan.tth[i] - t) < 0.5) level += std::max(0.0, pt.scan.counts[i]), ++c;
            const double f2 = pt.noise2(t);   // one count, in the units of the scan
            floor = 5 * std::sqrt(f2 * std::max(f2, level / std::max(1, c))) * fwhm;   // the peak search needs 5 standard errors
        }
        const bool telling = std::min(Im, It) < 0.1 * std::max(Im, It);   // one of the two has no such line: texture is no excuse
        sizes << Size{seen, Im, floor, telling ? 25. : 4.};
    }
    f.sizes = INFINITY;
    for (const Size &s : sizes) {
        if (!(s.seen > 0) || s.calc < 5) continue;
        const double scale = s.seen / s.calc;
        double chi = 0;
        for (const Size &q : sizes) { const double z = std::log((q.seen + q.floor + 1e-9) / (scale * q.calc + q.floor + 1e-9)) / kSize; chi += std::min(q.cap, z * z); }
        f.sizes = std::min(f.sizes, chi);
    }
    if (!std::isfinite(f.sizes) && !sizes.isEmpty()) {   // its lines all lie under other phases': what remains are lines it does not have
        f.sizes = 0;
        for (const Size &q : sizes) if (q.calc < 0.5) { const double z = std::log((q.seen + q.floor + 1e-9) / (q.floor + 1e-9)) / kSize; f.sizes += std::min(q.cap, z * z); }
    }
    f.ok = std::isfinite(f.sizes);
    return f;
}

bool lookAlike(const Phase &a, const Phase &b) {
    return a.system == QLatin1String("cubic") && b.system == a.system && a.ends.isEmpty() && b.ends.isEmpty() && std::abs(a.a / b.a - 1) < 0.015;
}

void settleLookAlikes(const Pattern &pt, const QVector<Phase> &phases, QVector<Match> &out, double tol, const Cover &cov) {
    constexpr double kSure = 9;
    for (int i = 0; i < out.size(); ++i) {
        if (out[i].verdict != Match::Present || !out[i].cell.ends.isEmpty() || !out[i].twinOf.isEmpty() || out[i].ruledOut) continue;
        const Match first = out[i];
        const Phase &pa = phases[first.phase];
        QSet<int> peaks;
        for (int q = 0; q < first.peakOf.size(); ++q) if (first.peakOf[q] >= 0 && first.refl[q].intensity >= 2) peaks << first.peakOf[q];
        QVector<int> group{i};
        const auto isCard = [](const Phase &p) { return !p.sticks.isEmpty() && std::any_of(p.sticks.cbegin(), p.sticks.cend(), [](const Reflection &r) { return !(r.h || r.k || r.l); }); };
        if (isCard(pa)) continue;
        for (int j = 0; j < out.size(); ++j) {
            if (j == i || out[j].ruledOut || !out[j].twinOf.isEmpty() || !lookAlike(pa, phases[out[j].phase]) || isCard(phases[out[j].phase])) continue;
            int alone = 0;   // peaks that lie on no line of the first: then both can be there
            if (out[j].verdict == Match::Present)
                for (int q = 0; q < out[j].peakOf.size(); ++q) {
                    if (out[j].peakOf[q] < 0 || out[j].refl[q].intensity < 2 || peaks.contains(out[j].peakOf[q])) continue;
                    const double t = pt.peaks[out[j].peakOf[q]].tth;
                    if (std::none_of(first.refl.cbegin(), first.refl.cend(), [&](const Reflection &r) { return std::abs(r.tth + first.shift - t) < 0.2; })) ++alone;
                }
            // two peaks where each has one line: both are there (a displaced sample has one peak per line)
            for (int q = 0; q < out[j].peakOf.size() && !alone; ++q) {
                const Reflection &r = out[j].refl[q];
                const int pk = out[j].peakOf[q], N = r.h * r.h + r.k * r.k + r.l * r.l;
                if (pk < 0 || r.intensity < 5 || peaks.contains(pk)) continue;
                for (int z = 0; z < first.peakOf.size(); ++z) {
                    const Reflection &o = first.refl[z];
                    const int pz = first.peakOf[z];
                    if (pz >= 0 && o.intensity >= 5 && o.h * o.h + o.k * o.k + o.l * o.l == N && std::min(pt.peaks[pk].area, pt.peaks[pz].area) > 0.03 * std::max(pt.peaks[pk].area, pt.peaks[pz].area)) alone = 2;
                }
            }
            if (alone < 2) group << j;
        }
        if (group.size() < 2) continue;
        const Match *clear = nullptr;
        for (const Match &o : out) {
            if (o.verdict != Match::Present || o.found < 6 || !(o.chance < 1e-5) || o.cellOff > 0.004 || o.phase == first.phase || !phases[o.phase].ends.isEmpty()) continue;
            if (std::any_of(group.cbegin(), group.cend(), [&](int j) { return &out[j] == &o; })) continue;
            int shared = 0;
            for (int q = 0; q < o.peakOf.size(); ++q) shared += o.peakOf[q] >= 0 && o.refl[q].intensity >= 2 && peaks.contains(o.peakOf[q]);
            if (shared <= std::max(1.0, 0.34 * peaks.size())) { clear = &o; break; }
        }
        const Phase *clearRef = clear ? &phases[clear->phase] : nullptr;
        QSet<int> foreign, mixed;
        for (int j = 0; j < out.size(); ++j) {
            const Match &o = out[j];
            if (o.verdict != Match::Present || o.ruledOut || !o.twinOf.isEmpty() || group.contains(j)) continue;
            const QSet<int> its = linesOf(pt, o, peaks);
            foreign |= its;
            if (&o != clear) mixed |= its;
        }
        // is reference x better than y? > 0: yes, beyond kSure: certainly
        const auto better = [&](int x, int y) {
            const Phase &px = phases[out[x].phase], &py = phases[out[y].phase];
            const Fits fx = howWell(pt, first, px, py, clear, clearRef, foreign, mixed), fy = howWell(pt, first, py, px, clear, clearRef, foreign, mixed);
            if (!fx.ok || !fy.ok) return 0.0;
            const double lines = fy.lines - fx.lines, sizes = fy.sizes - fx.sizes, sum = lines + sizes;
            const bool against = std::min(lines, sizes) < -kSure && std::max(lines, sizes) > kSure;
            const bool strange = (sum > 0 ? fx : fy).cell > 3 && std::abs(sizes) < kSure;   // the cell is neither's
            return against || strange ? std::clamp(sum, -kSure, kSure) : sum;
        };
        int best = i;
        for (int j : group) if (j != best && better(j, best) > 0) best = j;
        {   // the lines are not those of any of them: another phase of this kind, judged as before
            const int o = group[best == group[0] ? 1 : 0];
            const Fits f = howWell(pt, first, phases[out[best].phase], phases[out[o].phase], clear, clearRef, foreign, mixed);
            if (f.ok && f.used < 3 && peaks.size() > 2 * f.used) continue;   // most lines lie under other phases': two do not show whether one phase or two gave them
            if (f.ok && (f.own > 4 * f.used + 20 || f.own - f.cell * f.cell > 2 * f.used + 10)) continue;   // scattered about any cell: more than one phase
        }
        QVector<int> open;
        for (int j : group) if (j != best && better(best, j) <= kSure) open << j;
        if (best != i) {   // the same peaks, read as the other phase
            const Phase &pb = phases[out[best].phase];
            Phase q = pb;
            q.a = q.b = q.c = first.cell.a, q.cellRefined = true;
            Match m = matchOne(pt, powderPattern(q, pt.l1, cov.hi + 1, std::max(0.0, cov.lo - 1)), out[best].phase, std::max(-0.30, first.shift - 0.03), std::min(0.30, first.shift + 0.03), tol, 0, cov, first.cell.cellRefined ? 2 : 0);
            m.cell = q, m.cellOff = std::abs(q.a / pb.a - 1);
            judge(pt, m, {});
            if (out[best].verdict != Match::Present || out[best].found < m.found) out[best] = m;
            if (out[best].verdict != Match::Present) out[best].verdict = Match::Present, out[best].why = QStringLiteral("%1 of %2 lines found").arg(m.found).arg(m.lines);
        }
        {   // a displaced sample: a cell and an offset that follow its lines, so that none is left over for another phase
            Match &m = out[best];
            const auto miss = [&](const Match &x) {
                double s = 0;
                int n = 0;
                for (int q = 0; q < x.refl.size(); ++q) if (x.peakOf[q] >= 0 && x.refl[q].intensity >= 2) s += std::pow(pt.peaks[x.peakOf[q]].tth - x.refl[q].tth - x.shift, 2), ++n;
                return n ? std::sqrt(s / n) : INFINITY;
            };
            Match from = m;   // the lines of the first match, which found them
            if (from.found < first.found) from = first;
            const CellFit f = refineCell(pt, phases[m.phase], from);
            if (miss(m) > 0.02 && f.ok && !f.zeroFixed && std::abs(f.a / phases[m.phase].a - 1) < 0.006 && std::abs(f.zero) < 0.45) {
                Phase q = phases[m.phase];
                q.a = q.b = q.c = f.a, q.cellRefined = true;
                Match s = matchOne(pt, powderPattern(q, pt.l1, cov.hi + 1, std::max(0.0, cov.lo - 1)), m.phase, f.zero - 0.01, f.zero + 0.01, tol, 0, cov, f.parameters);
                s.cell = q, s.cellOff = std::abs(f.a / phases[m.phase].a - 1);
                judge(pt, s, {});
                if (s.verdict == Match::Present && s.found >= m.found && miss(s) < 0.5 * miss(m)) m = s;
            }
        }
        const QString name = phases[out[best].phase].name;
        QStringList either;
        for (int j : group) {
            if (j == best) continue;
            const QString other = phases[out[j].phase].name;
            const bool undecided = open.contains(j);
            if (undecided) either << other;
            else out[best].settled << other;
            if (out[j].verdict == Match::Absent && !undecided) continue;
            out[j].verdict = Match::Possible, out[j].ruledOut = true, out[j].twins = QStringList{name}, out[j].twinOf = name;
            out[j].why += undecided ? QStringLiteral("; %1 fits the same peaks: one or the other").arg(name) : QStringLiteral("; the cell and the intensities are those of %1").arg(name);
        }
        out[best].orElse = either;
        if (!either.isEmpty()) out[best].why += QStringLiteral("; %1 fits the same peaks: one or the other").arg(either.join(QStringLiteral(" or ")));
        if (best > i) out.move(best, i);
    }
}

struct Own {            // what a phase finds among the peaks the phases before it leave over
    double gain = -99;  // log of the odds against chance: positions and sizes that agree, less the lines that should be there
    int lines = 0;      // peaks of its own
    int weak = 0;       // of those, too weak for the peak search and measured at their positions
    bool strongest = false, secondMissing = false;   // the strongest line is there, or hidden under another phase's
    bool strongPeak = false;   // a listed peak of its own on one of its strong lines (40 % and more)
    double shift = 0, off = 0;   // offset used; the mean distance of its lines, in standard errors
    QSet<int> peaks;
    bool ownOffset = false;
};
constexpr double kOwnPresent = 9;   // about 1 in 8000 for one reference; some 50 are tried

int lineGroup(const Reflection &r, bool cubic) {   // lines that texture scales together (0: the rest)
    const int h = std::abs(r.h), k = std::abs(r.k), l = std::abs(r.l), zeros = (h == 0) + (k == 0) + (l == 0);
    if (!cubic) return zeros == 2 && l ? 1 : 0;
    return zeros == 2 ? 1 : zeros == 1 && (h == k || k == l || h == l) ? 2 : h == k && k == l ? 3 : 0;
}

struct OwnLine { double tth, I; int group; };
QVector<OwnLine> ownLines(const QVector<Reflection> &refl, bool cubic, double lo, double hi) {
    QVector<OwnLine> out;
    for (const Reflection &r : refl) {
        if (r.tth < lo || r.tth > hi || r.intensity < 1) continue;
        const int g = lineGroup(r, cubic);
        if (!out.isEmpty() && r.tth - out.last().tth < 0.06) {
            OwnLine &L = out.last();
            if (L.group != g) L.group = 0;
            L.tth = (L.tth * L.I + r.tth * r.intensity) / (L.I + r.intensity), L.I += r.intensity;
        } else out.push_back({r.tth, r.intensity, g});
    }
    double top = 0;
    for (const OwnLine &L : out) top = std::max(top, L.I);
    for (OwnLine &L : out) L.I *= 100 / std::max(top, 1e-9);
    return out;
}

double weakWindow(double fwhm, double sigma) { return std::max(0.6 * fwhm, 1.2 * sigma); }   // ± around the line, °

// a line too weak for the peak search, measured where it must be: net counts within the peak width over those beside it
double lineSignificance(const Pattern &pt, double t, double fwhm, double sigma, double *height) {
    const QVector<double> &x = pt.scan.tth, &c = pt.scan.counts;
    const bool up = x.first() <= x.last();
    const double in = weakWindow(fwhm, sigma), from = in + 0.4 * fwhm, to = from + std::max(fwhm, 0.15);
    auto at = [&](int i) { return up ? i : int(x.size()) - 1 - i; };
    int i = 0;
    for (int a = 0, b = int(x.size()); a < b;) { const int m = (a + b) / 2; if (x[at(m)] < t - to) a = m + 1, i = a; else b = m; }
    double sum = 0, side = 0;
    int n = 0, left = 0, right = 0;
    for (; i < x.size() && x[at(i)] <= t + to; ++i) {
        const double dt = x[at(i)] - t;
        if (std::abs(dt) <= in) sum += c[at(i)], ++n;
        else if (std::abs(dt) >= from) side += c[at(i)], ++(dt < 0 ? left : right);
    }
    if (n < 3 || left < 3 || right < 3) return NAN;
    const double base = side / (left + right), net = sum - n * base, f2 = pt.noise2(t), var = f2 * (std::max(sum, f2) + double(n) * n * std::max(base, f2) / (left + right));   // f2: one count
    *height = net / n * 1.4;   // mean over the window → top
    return net / std::sqrt(std::max(var, 1e-12));
}

// a result that can be used comes before one whose second line is missing, then the larger gain
bool better(const Own &a, const Own &b) {
    const bool ua = a.lines >= 2 && !a.secondMissing, ub = b.lines >= 2 && !b.secondMissing;
    return ua != ub ? ua : a.gain > b.gain;
}

// free: peaks left over. cellErr: relative error of the reference's d. zeroErr: standard error of the offset (°)
Own ownEvidence(const Pattern &pt, const QVector<OwnLine> &lines, bool cubic, const QSet<int> &free, const QVector<QPair<double, double>> &known, double shift, double zeroErr, double cellErr) {
    Own best;
    best.shift = shift;
    if (free.isEmpty() || lines.isEmpty()) return best;
    const double range = std::abs(pt.scan.tth.last() - pt.scan.tth.first()), density = std::max(4.0, double(free.size())) / std::max(range, 1.0);
    const double step = range / std::max(1, int(pt.scan.tth.size()) - 1);
    struct Hit { int peak = -1; double z = 0, sigma = 1; };
    QVector<Hit> hits(lines.size());
    int second = -1, first = 0;
    for (int i = 0; i < lines.size(); ++i) if (lines[i].I > lines[first].I) first = i;
    for (int i = 0; i < lines.size(); ++i) if (i != first && (second < 0 || lines[i].I > lines[second].I)) second = i;
    const bool plates = !cubic && lines[first].group == 1;   // the strongest line is a 00l: lies flat, the others may be weak
    for (int i = 0; i < lines.size(); ++i) {
        const double t = lines[i].tth + shift, cell = 2 * std::tan(t / 2 * kDeg) * cellErr / kDeg;
        for (int k : free) {
            const Peak &p = pt.peaks[k];
            const double s = std::sqrt(zeroErr * zeroErr + cell * cell + std::pow(p.fitted && std::isfinite(p.sigmaTth) ? std::min(p.sigmaTth, 0.05) : 0.03, 2));
            hits[i].sigma = hits[i].peak < 0 ? std::hypot(zeroErr, cell) : hits[i].sigma;
            const double z = (p.tth - t) / s;
            if (std::abs(z) < 3 && (hits[i].peak < 0 || std::abs(z) < std::abs(hits[i].z))) hits[i] = {k, z, s};
        }
    }
    for (int b = 0; b < lines.size(); ++b) {   // each line found in turn sets the scale
        if (hits[b].peak < 0 || lines[b].I < 10) continue;
        const Peak &pb = pt.peaks[hits[b].peak];
        if (!(pb.area > 0)) continue;
        const double scale = pb.area / lines[b].I;
        Own o;
        o.gain = 0, o.shift = shift;
        double zz = 0;
        QVector<double> bumps;   // where weak lines were measured: the same counts are not used twice
        for (int i = 0; i < lines.size(); ++i) {
            const bool other = lines[i].group != lines[b].group && (!cubic || lines[i].group || lines[b].group);   // texture may scale it apart
            const double t = lines[i].tth + shift, expected = scale * lines[i].I;
            double ratio = -INFINITY;
            if (hits[i].peak >= 0 && !o.peaks.contains(hits[i].peak)) {
                ratio = std::log(pt.peaks[hits[i].peak].area / expected);
                if (std::abs(ratio) < std::log(other ? 12.0 : 4.0)) {
                    const double misfit = std::max(0.0, std::abs(ratio) - std::log(other ? 5.0 : 2.0)) / 0.5;
                    const double g = std::log(0.4 / hits[i].sigma / density) - hits[i].z * hits[i].z / 2 - misfit * misfit / 2;
                    o.gain += (other && std::abs(ratio) > std::log(3.0) ? 0.7 : 1.0) * g;
                    ++o.lines, o.peaks << hits[i].peak, zz += std::abs(hits[i].z);
                    if (i == first) o.strongest = true;
                    if (lines[i].I >= 0.4 * lines[first].I) o.strongPeak = true;
                    continue;
                }
                if (ratio > 0) { if (i == first) o.strongest = true; continue; }   // a larger peak of something else hides it
            }
            // not found: would it be seen?
            bool hidden = false;
            for (const Peak &p : pt.peaks)
                hidden = hidden || (std::abs(p.tth - t) < std::max(0.12, 1.2 * p.fwhm) && p.area > 0.5 * expected);
            if (hidden) { if (i == first) o.strongest = true; continue; }
            const int at = std::clamp(int((t - std::min(pt.scan.tth.first(), pt.scan.tth.last())) / step), 0, int(pt.scan.counts.size()) - 1);
            const int point = pt.scan.tth.first() <= pt.scan.tth.last() ? at : int(pt.scan.counts.size()) - 1 - at;
            const double y = std::max(pt.noise2(t), pt.scan.counts[point]);   // one count at least, in the units of the scan
            const double h = pb.height * lines[i].I / lines[b].I, snr = h / std::sqrt(std::max(pt.noise2(t), 1e-18) * (y + h));
            const bool slack = other && (cubic || plates);
            // a weaker line than the peak search finds still counts when the scan rises there as it should
            for (const auto &q : known) hidden = hidden || (std::abs(q.first - t) < 1.5 * pb.fwhm + 0.05 && q.second > 0.25 * expected);
            if (hidden && pt.scan.counts[point] - pt.bg.value(point) > 0.5 * h) {   // on the flank of a taken line, which is high enough to hold it
                if (i == first) o.strongest = true;
                continue;
            }
            const double in = weakWindow(pb.fwhm, hits[i].sigma);
            // the counts of a listed peak are no weak line
            for (const Peak &p : pt.peaks) hidden = hidden || (std::abs(p.tth - t) < in + 0.5 * p.fwhm && p.area > 0.15 * expected);
            if (!hidden && snr > 1.2 && snr < 25) {
                if (std::any_of(bumps.cbegin(), bumps.cend(), [&](double b) { return std::abs(b - t) < 2 * in; })) continue;
                double top = 0;
                const double sig = lineSignificance(pt, t, pb.fwhm, hits[i].sigma, &top), f = top > 0 ? std::abs(std::log(top / h)) : INFINITY;
                if (sig >= 3.5 && f < std::log(other ? 5.0 : 2.5)) {
                    o.gain += std::min(5.0, 1.1 * sig - 0.5), ++o.lines, ++o.weak, bumps << t;
                    if (i == second) o.secondMissing = false;
                    continue;
                }
            }
            if (snr < 8) continue;
            o.gain -= snr < 15 ? (slack ? 0.5 : 1.5) : (slack ? 1.5 : 4.0);
            if (snr >= 15 && !slack && (i == second || i == first)) o.secondMissing = true;
        }
        if (o.lines) o.off = zz / o.lines;
        // texture can take a strong line away; many clear peaks of its own outweigh that
        if (!cubic && o.lines - o.weak >= 5 && o.gain >= kOwnPresent + 8) o.secondMissing = false;
        if (better(o, best)) best = o;
    }
    return best;
}

double offsetOf(const Pattern &pt, const Match &m, double *err) {   // the scan's offset, from the lines of a clear phase
    const CellFit f = refineCell(pt, m.cell, m);
    if (f.ok && !f.zeroFixed && std::isfinite(f.szero) && f.szero < 0.03 && std::abs(f.zero) <= 0.35) {
        *err = std::hypot(0.012, f.szero);
        return f.zero;
    }
    QVector<double> r;
    for (int i = 0; i < m.refl.size(); ++i) if (m.peakOf[i] >= 0 && m.refl[i].intensity >= 5) r << pt.peaks[m.peakOf[i]].tth - m.refl[i].tth;
    std::sort(r.begin(), r.end());
    *err = 0.025;
    return r.isEmpty() ? m.shift : r[r.size() / 2];
}

// the peaks that are not (mostly) lines of this phase: elsewhere than its lines, or over 3× its intensity there
void takeAway(const Pattern &pt, const Match &m, double zero, double zeroErr, QSet<int> *free, QVector<QPair<double, double>> *known) {
    const QVector<int> ex = explainedBy(pt, m);
    const QSet<int> size(ex.cbegin(), ex.cend());
    QVector<double> scale;
    for (int k : ex) {
        double c = 0;
        for (int i = 0; i < m.refl.size(); ++i) if (m.peakOf[i] == k) c += m.refl[i].intensity;
        if (c > 0) scale << pt.peaks[k].area / c;
    }
    std::sort(scale.begin(), scale.end());
    const double s = scale.isEmpty() ? 0 : scale[scale.size() / 2];
    for (const Reflection &r : m.refl) *known << qMakePair(r.tth + zero, s * r.intensity);
    for (int k = 0; k < pt.peaks.size(); ++k) {
        if (!free->contains(k)) continue;
        const Peak &p = pt.peaks[k];
        const double reach = std::max(0.04, 4 * std::hypot(zeroErr, std::isfinite(p.sigmaTth) ? p.sigmaTth : 0.03));
        double c = 0;
        for (const Reflection &r : m.refl) if (std::abs(r.tth + zero - p.tth) <= std::max(reach, 0.3 * p.fwhm)) c += r.intensity;
        if (c > 0 && (p.area <= 3 * s * c || (size.contains(k) && c >= 2))) free->remove(k);
    }
}
}  // namespace

// Judges every phase but the clearest again, on the peaks left over. The best is taken first, with its peaks; and so on.
// Match::own keeps the number of peaks of its own. Nothing is done when no phase is clear.
static void judgeMinor(const Pattern &pt, const QVector<Phase> &phases, QVector<Match> &out, double tol, const Cover &cov) {
    const auto clear = std::find_if(out.begin(), out.end(), [](const Match &m) { return m.verdict == Match::Present && !m.texFamily && m.found >= 8 && m.chance < 1e-5; });
    if (clear == out.end()) return;
    const int lead = int(clear - out.begin());
    double zeroErr = 0;
    const double zero = offsetOf(pt, out[lead], &zeroErr);
    QSet<int> free;
    QVector<QPair<double, double>> known;   // the lines of the phases taken: position, area expected
    for (int k = 0; k < pt.peaks.size(); ++k) free << k;
    takeAway(pt, out[lead], zero, zeroErr, &free, &known);
    struct Way { QVector<OwnLine> lines; double cost; int parameters; bool reference; };
    QVector<QVector<Way>> ways(out.size());
    for (int j = 0; j < out.size(); ++j) {
        const Match &m = out[j];
        if (j == lead || m.ruledOut || (!phases[m.phase].ends.isEmpty() && m.verdict != Match::Present)) continue;
        const Phase &ref = phases[m.phase];
        const bool cubic = ref.system == QLatin1String("cubic");
        if (ref.ends.isEmpty()) ways[j] << Way{ownLines(powderPattern(ref, pt.l1, cov.hi, cov.lo), cubic, cov.lo, cov.hi), 0, 0, true};
        if (m.cell.cellRefined && m.found >= 4) {
            const int n = cubic ? 1 : ref.system == QLatin1String("hexagonal") || ref.system == QLatin1String("trigonal") || ref.system == QLatin1String("tetragonal") ? 2 : 3;
            ways[j] << Way{ownLines(m.refl, cubic, cov.lo, cov.hi), 3.5 * n + std::min(8.0, std::pow(m.cellOff / 0.002, 2) / 2), n, false};
        }
    }
    auto evidence = [&](int j, Phase *cell) {
        Own best;
        const bool cubic = phases[out[j].phase].system == QLatin1String("cubic");
        for (const Way &w : ways[j]) {
            auto consider = [&](Own o, double cost, int least) {
                if (o.lines < least) return;
                o.gain -= cost;
                if (better(o, best)) best = o, *cell = w.reference ? phases[out[j].phase] : out[j].cell;
            };
            const double cellErr = w.reference ? 0.0007 : 0.0003;
            consider(ownEvidence(pt, w.lines, cubic, free, known, zero, zeroErr, cellErr), w.cost, w.parameters ? w.parameters + 3 : 1);
            // at another height than the rest (a sheet under a powder): only when three lines and more agree on it
            if (free.size() < 3) continue;
            for (double d = -0.20; d <= 0.201; d += 0.02) {
                if (std::abs(d) < 0.03) continue;
                Own o = ownEvidence(pt, w.lines, cubic, free, known, zero + d, 0.012, w.reference ? 0.0005 : 0.0003);
                o.ownOffset = true;
                consider(o, w.cost + 4, w.parameters + 3);
            }
        }
        return best;
    };
    QSet<int> done{lead};
    for (;;) {
        int best = -1;
        Own bo;
        Phase bc;
        QVector<Own> all(out.size());
        QVector<Phase> cells(out.size());
        for (int j = 0; j < out.size(); ++j) {
            if (done.contains(j) || ways[j].isEmpty()) continue;
            all[j] = evidence(j, &cells[j]);
        }
        for (int j = 0; j < out.size(); ++j) {
            const Own &o = all[j];
            // one listed peak on a weak line, and the rises of the scan at others: any weak line of a phase already found does that.
            // More is needed then: good odds, and its strongest line under another phase's, or five lines
            if (o.lines - o.weak < 2 && !o.strongPeak && (o.gain < kOwnPresent + 3 || !(o.strongest || o.lines >= 5))) continue;
            if (o.lines < 2 || o.secondMissing || (best >= 0 && o.gain <= bo.gain)) continue;
            double need = kOwnPresent + (phases[out[j].phase].airSensitive ? 4 : 0) + (o.lines - o.weak < 2 ? 1 : 0);
            // somewhat less is enough when nothing else comes near for the same peaks
            bool alone = true;
            for (int i = 0; i < out.size(); ++i) alone = alone && (i == j || all[i].gain < o.gain - 3 || !all[i].peaks.intersects(o.peaks));
            if (alone) need -= 2;
            if (o.gain >= need) best = j, bo = o, bc = cells[j];
        }
        if (best < 0) break;
        done << best;
        Match &m = out[best];
        if (std::abs(m.shift - bo.shift) > 0.04 || m.verdict == Match::Absent) {   // the lines at the offset found
            Match s = matchOne(pt, powderPattern(bc, pt.l1, cov.hi + 1, std::max(0.0, cov.lo - 1)), m.phase, bo.shift - 0.02, bo.shift + 0.02, tol, 0, cov, 0);
            s.cell = bc, s.x = m.x, s.cellOff = bc.cellRefined ? m.cellOff : 0;
            judge(pt, s, {});
            m = s;
        }
        if (m.verdict != Match::Present) {
            m.verdict = Match::Present;
            m.why = QStringLiteral("%1 of %2 lines found, %3 of them on peaks that no other phase explains").arg(m.found).arg(m.lines).arg(bo.lines);
        }
        m.own = bo.lines;
        free -= bo.peaks;
        takeAway(pt, m, bo.shift, bo.ownOffset ? 0.012 : zeroErr, &free, &known);
    }
    // the rest: one peak of its own is a possibility, none is no evidence
    QMap<int, QVector<QPair<double, int>>> claim;   // peak -> (gain, match)
    for (int j = 0; j < out.size(); ++j) {
        if (done.contains(j) || ways[j].isEmpty()) continue;
        Match &m = out[j];
        Phase c;
        const Own o = evidence(j, &c);
        m.own = o.lines;
        if (o.lines >= 1 && o.strongest && !o.secondMissing && o.gain > 1) {
            for (int k : o.peaks) claim[k] << qMakePair(o.gain, j);
            if (std::abs(m.shift - o.shift) > 0.04 || m.found == 0) {
                Match s = matchOne(pt, powderPattern(c, pt.l1, cov.hi + 1, std::max(0.0, cov.lo - 1)), m.phase, o.shift - 0.02, o.shift + 0.02, tol, 0, cov, 0);
                s.cell = c, s.own = o.lines;
                m = s;
            }
            m.verdict = Match::Possible;
            m.why = QStringLiteral("%1 of %2 lines found, but only %3 on a peak that no other phase explains: cannot confirm").arg(m.found).arg(m.lines).arg(o.lines);
        } else if (m.verdict != Match::Absent) {
            m.verdict = Match::Possible;   // the check against the phases before it follows
            m.own = 0;
        }
    }
    for (auto it = claim.begin(); it != claim.end(); ++it) {
        if (it.value().size() < 2) continue;
        std::sort(it.value().begin(), it.value().end(), [](const auto &a, const auto &b) { return a.first > b.first; });
        QStringList names;
        for (const auto &c : it.value()) names << phases[out[c.second].phase].name;
        for (const auto &c : it.value())
            out[c.second].why += QStringLiteral("; the peak at %1° fits %2 (best first)").arg(pt.peaks[it.key()].tth, 0, 'f', 2).arg(names.join(QStringLiteral(", ")));
    }
}

QVector<Match> matchPhases(const Pattern &pt, const QVector<Phase> &phases, double tol) {
    QVector<Match> out;
    if (pt.scan.tth.isEmpty() || phases.isEmpty()) return out;
    Cover cov;
    cov.lo = std::min(pt.scan.tth.first(), pt.scan.tth.last()), cov.hi = std::max(pt.scan.tth.first(), pt.scan.tth.last());
    for (const Peak &p : pt.peaks) cov.tt << p.tth;
    std::sort(cov.tt.begin(), cov.tt.end());
    // plain Present before texture-rescued Present: a phase that needs its own family scale never takes peaks first
    auto rank = [](const Match &x) { return std::make_tuple(int(x.verdict), x.texFamily == 0, -std::log10(std::max(x.chance, 1e-300)), x.score); };
    for (int ip = 0; ip < phases.size(); ++ip) {
        if (!phases[ip].ends.isEmpty()) {
            out << matchMix(pt, phases[ip], ip, tol, cov);
            continue;
        }
        const QVector<Reflection> refl = powderPattern(phases[ip], pt.l1, cov.hi + 1, std::max(0.0, cov.lo - 1));
        Match m = matchOne(pt, refl, ip, -0.30, 0.30, tol, 0, cov, 0);
        m.cell = phases[ip];
        judge(pt, m, {});   // again, now that the crystal system is known (cubic texture)
        // the sample's cell differs from the reference's (temperature, composition): a loose pass that
        // allows 0.8 % in d, the cell refined on its lines (each axis within 1.5 % of the reference), then a strict pass
        const Match loose = matchOne(pt, refl, ip, -0.30, 0.30, tol, 0.008, cov, 0);
        for (const Match &start : {loose, m}) {
            if (start.found < 3) continue;
            const CellFit f = refineCell(pt, phases[ip], start);
            const Phase &r = phases[ip];
            if (!f.ok || std::abs(f.a / r.a - 1) > 0.015 || std::abs(f.b / r.b - 1) > 0.015 || std::abs(f.c / r.c - 1) > 0.015
                || std::abs(f.alpha - r.alpha) > 1 || std::abs(f.beta - r.beta) > 1 || std::abs(f.gamma - r.gamma) > 1
                || std::abs(f.zero) > 0.30)   // the zero stays within the shifts searched
                continue;
            Phase q = r;
            q.cellRefined = true;
            q.a = f.a, q.b = f.b, q.c = f.c, q.alpha = f.alpha, q.beta = f.beta, q.gamma = f.gamma;
            Match s = matchOne(pt, powderPattern(q, pt.l1, cov.hi + 1, std::max(0.0, cov.lo - 1)), ip, std::max(-0.30, f.zero - 0.03), std::min(0.30, f.zero + 0.03), tol, 0, cov,
                               f.parameters);
            s.cell = q;
            s.cellOff = std::max({std::abs(f.a / r.a - 1), std::abs(f.b / r.b - 1), std::abs(f.c / r.c - 1)});
            if (f.zeroFixed) {   // the zero is the matched one, from the whole ±0.3° search: that search counts, not the rematch's
                const double width = std::min(0.30, f.zero + 0.03) - std::max(-0.30, f.zero - 0.03);
                s.chance = std::min(1.0, s.chance * (0.60 / tol + 1) / (width / tol + 1));
            }
            judge(pt, s, {});
            if (rank(s) > rank(m)) m = s;
            break;
        }
        out << m;
    }
    for (Match &mix : out) {   // a solid solution and its end members: one of them is the answer
        if (phases[mix.phase].ends.isEmpty() || mix.verdict != Match::Present) continue;
        const auto &ends = phases[mix.phase].ends;
        const double v0 = ends[0][0] * ends[0][1] * ends[0][2], v1 = ends[1][0] * ends[1][1] * ends[1][2];
        QVector<Match *> members;
        bool pure = false;   // an end member found with (nearly) its own cell: that is the simpler answer
        for (Match &m : out) {
            const Phase &p = phases[m.phase];
            if (!p.ends.isEmpty() || p.atoms.isEmpty() || p.ops.size() != phases[mix.phase].ops.size()) continue;
            for (const auto &c : ends)
                if (std::abs(p.a / c[0] - 1) < 0.006 && std::abs(p.b / c[1] - 1) < 0.006 && std::abs(p.c / c[2] - 1) < 0.006) {
                    members << &m;
                    const double x = (m.cell.volume() - v0) / (v1 - v0);
                    pure = pure || (m.verdict == Match::Present && (x < 0.1 || x > 0.9));
                    break;
                }
        }
        if (pure) mix.verdict = Match::Absent, mix.ruledOut = true, mix.why = QStringLiteral("an end member with its own cell explains the lines");
        else for (Match *m : members)
            m->verdict = Match::Absent, m->ruledOut = true, m->why = QStringLiteral("the cell found lies between the end members: see %1").arg(phases[mix.phase].name);
    }
    std::sort(out.begin(), out.end(), [&](const Match &a, const Match &b) { return rank(a) > rank(b); });
    // a phase whose lines overlap those of a phase already found: judge its intensities on its own peaks only
    {
        QSet<int> taken;
        for (Match &m : out) {
            if ((m.verdict != Match::Present || m.texFamily) && m.found >= 3 && !m.ruledOut) {   // a texture-rescued verdict must survive too
                QSet<int> mine;
                for (int i = 0; i < m.peakOf.size(); ++i) if (m.peakOf[i] >= 0) mine << m.peakOf[i];
                if (mine.intersects(taken)) judge(pt, m, taken);
            }
            if (m.verdict == Match::Present) for (int k : explainedBy(pt, m)) taken << k;
        }
        // a strong peak no phase found explains, on the strongest line of one candidate only: that candidate is present.
        // Two candidates for the same peak stay possible: the scan cannot choose between them.
        QMap<int, QVector<int>> claim;   // peak -> candidate matches
        QSet<int> near;   // peaks on any line of a phase found
        for (const Match &m : out)
            if (m.verdict == Match::Present)
                for (int i = 0; i < m.refl.size(); ++i) if (m.peakOf[i] >= 0 && m.refl[i].intensity >= 2) near << m.peakOf[i];
        for (int j = 0; j < out.size(); ++j) {
            const Match &m = out[j];
            if (m.verdict != Match::Possible || m.found < 3 || m.score < 0.6 || m.chance >= 0.05) continue;
            if (m.peaksHit < 2 || m.consistent < 0.6 * m.peaksHit) continue;
            // the strongest calculated line: inequivalent reflections at one spacing (same d) count together, but
            // different lines that merely fall on one measured peak do not
            QMap<int, double> onPeak;
            for (int i = 0; i < m.refl.size(); ++i) {
                if (m.peakOf[i] < 0) continue;
                double same = 0;
                for (int q = 0; q < m.refl.size(); ++q)
                    if (std::abs(m.refl[q].d - m.refl[i].d) < 1e-4 * m.refl[i].d) same += m.refl[q].intensity;
                onPeak[m.peakOf[i]] = std::max(onPeak.value(m.peakOf[i]), same);
            }
            for (auto it = onPeak.cbegin(); it != onPeak.cend(); ++it) {
                const int k = it.key();
                if (it.value() >= 99.9 && !near.contains(k) && pt.peaks[k].snr >= 20 && !claim[k].contains(j)
                    && explainedBy(pt, m).contains(k)) claim[k] << j;   // and its intensity fits the phase
            }
        }
        for (auto it = claim.cbegin(); it != claim.cend(); ++it) {
            const double t = pt.peaks[it.key()].tth;
            if (it.value().size() == 1) {
                Match &m = out[it.value().first()];
                if (m.verdict == Match::Present) continue;
                m.verdict = Match::Present;
                m.why = QStringLiteral("%1 of %2 lines found; no other reference explains the peak at %3°, on its strongest line")
                            .arg(m.found).arg(m.lines).arg(t, 0, 'f', 2);
            } else {
                QStringList names;
                for (int j : it.value()) names << phases[out[j].phase].name;
                for (int j : it.value())
                    out[j].why += QStringLiteral("; the peak at %1° is either %2").arg(t, 0, 'f', 2).arg(names.join(QStringLiteral(" or ")));
            }
        }
        std::stable_sort(out.begin(), out.end(), [&](const Match &a, const Match &b) { return rank(a) > rank(b); });
    }
    auto peaksOf = [](const Match &m) {   // the peaks it accounts for; by position alone when its intensities fix none
        QSet<int> s(m.explains.cbegin(), m.explains.cend());
        if (s.isEmpty())
            for (int i = 0; i < m.peakOf.size(); ++i) if (m.peakOf[i] >= 0 && m.refl[i].intensity >= 2) s << m.peakOf[i];
        return s;
    };
    // Two phases for the same peaks (Si and CaF₂ have nearly the same cell): a scan has one offset, that of the clearest
    // other phase; without one, the cells decide. The one that needs an offset of its own comes second, unless it finds clearly more.
    auto orderLookAlikes = [&](bool last) {
        for (Match &m : out) m.explains = explainedBy(pt, m);
        for (int j = 1; j < out.size(); ++j) {
            const Match b = out[j];
            if (b.verdict == Match::Absent || b.ruledOut) continue;
            const QSet<int> sb = peaksOf(b);
            for (int i = 0; i < j; ++i) {
                const Match a = out[i];
                const QSet<int> sa = peaksOf(a);
                const int both = QSet<int>(sa).intersect(sb).size();
                if (a.own >= 2 || b.own >= 2 || a.verdict != b.verdict || both < 2 || both < 0.8 * sa.size() || both < 0.8 * sb.size() || b.found < a.found - 1 || b.score < a.score - 0.1) continue;
                const Match *clear = nullptr;   // a clear phase that shares hardly a line with the two
                for (const Match &o : out)
                    if (&o != &out[i] && &o != &out[j] && o.verdict == Match::Present && o.found >= 6 && o.chance < 1e-5
                        && peaksOf(o).intersect(sa).size() <= std::max(1.0, 0.34 * sa.size())) { clear = &o; break; }
                if (clear) {
                    if (std::abs(b.shift - clear->shift) + 0.1 > std::abs(a.shift - clear->shift)) continue;
                } else {   // no offset is assumed: the one that needs the smaller change of its cell comes first
                    const double ca = cellChange(pt, phases[a.phase], a), cb = cellChange(pt, phases[b.phase], b);
                    if (!(cb + 0.002 < ca)) {
                        if (last && std::abs(ca - cb) <= 0.002) out[i].why += QStringLiteral("; %1 fits the same peaks: one or the other").arg(phases[b.phase].name);
                        continue;
                    }
                }
                out.move(j, i);
                break;
            }
        }
    };
    settleLookAlikes(pt, phases, out, tol, cov);
    orderLookAlikes(false);   // before the clear phase is chosen: it must be the right one of two
    judgeMinor(pt, phases, out, tol, cov);
    std::stable_sort(out.begin(), out.end(), [&](const Match &a, const Match &b) { return rank(a) > rank(b); });
    for (Match &m : out)   // before the lines are shared out, so that a phase left out here takes none from another
        if (phases[m.phase].airSensitive && m.verdict == Match::Possible)
            m.verdict = Match::Absent, m.twins.clear(), m.twinOf.clear(), m.why += QStringLiteral("; not named on weak evidence, because it does not last in air");
    orderLookAlikes(true);
    // phases whose found lines are (nearly) all lines of a stronger match: the data cannot tell them apart
    for (int j = 1; j < out.size(); ++j) {
        if (out[j].verdict == Match::Absent || out[j].own >= 1 || (out[j].ruledOut && !out[j].twinOf.isEmpty())) continue;   // peaks of its own: not a twin
        const QSet<int> sj = peaksOf(out[j]);
        if (sj.isEmpty()) continue;
        QSet<int> before;   // what the stronger, not absent, phases already account for
        QVector<QPair<int, int>> share;   // (shared peaks, match index)
        for (int i = 0; i < j; ++i) {
            if (out[i].verdict == Match::Absent || !out[i].twinOf.isEmpty()) continue;
            const QSet<int> si = peaksOf(out[i]);
            before += si;
            const int n = QSet<int>(sj).intersect(si).size();
            if (n) share << qMakePair(n, i);
        }
        if (QSet<int>(sj).intersect(before).size() < 0.8 * sj.size()) continue;
        std::sort(share.begin(), share.end(), [](const auto &a, const auto &b) { return a.first > b.first; });
        QStringList names;
        for (int k = 0; k < std::min(2, int(share.size())); ++k) names << phases[out[share[k].second].phase].name;
        out[j].twins = names;
        out[j].twinOf = names.join(QStringLiteral(" and "));
        if (out[j].verdict == Match::Present) out[j].verdict = Match::Possible;
        out[j].why += QStringLiteral("; its lines are accounted for by %1: the data cannot tell it apart").arg(out[j].twinOf);
    }
    for (Match &m : out)
        if (m.own == 0 && m.verdict != Match::Absent && m.twinOf.isEmpty())
            m.verdict = Match::Absent, m.why += QStringLiteral("; no evidence: it explains no peak that the phases found leave over");
    // One scan has one offset (sample height). When a phase found beyond doubt shows it, a merely possible one that fits
    // only with an offset of its own is chance.
    if (const auto clear = std::find_if(out.cbegin(), out.cend(), [](const Match &o) { return o.verdict == Match::Present && o.twinOf.isEmpty() && o.found >= 6 && o.chance < 1e-5; }); clear != out.cend()) {
        const double offset = clear->shift;
        for (Match &m : out)
            if (m.verdict == Match::Possible && m.twinOf.isEmpty() && std::abs(m.shift - offset) > 0.2)
                m.verdict = Match::Absent, m.why += QStringLiteral("; fits only with an offset of %1°, the phases found have %2°").arg(m.shift, 0, 'f', 2).arg(offset, 0, 'f', 2);
    }
    for (Match &m : out) {   // a phase that does not last in air: a few lines that happen to fit are no reason to name it
        if (!phases[m.phase].airSensitive) continue;
        if (m.verdict == Match::Present) m.why += QStringLiteral("; this phase does not last in air: likely only if the sample was measured without air contact");
        else if (m.verdict == Match::Possible)
            m.verdict = Match::Absent, m.twins.clear(), m.twinOf.clear(), m.why += QStringLiteral("; not named on weak evidence, because it does not last in air");
    }
    // Strong lines that would have to be seen and are not count against a phase. Judged only where most of the lines are
    // missing; texture moves intensity between lines, but does not leave a few of forty.
    for (Match &m : out) {
        if (m.verdict != Match::Present || !m.textured.isEmpty() || m.lines < 8 || 3 * m.found >= m.lines) continue;
        QVector<double> scale;   // measured height / calculated intensity on the lines found
        for (int i = 0; i < m.refl.size(); ++i)
            if (const int k = m.peakOf.value(i, -1); k >= 0 && m.refl[i].intensity >= 2) scale << pt.peaks[k].height / m.refl[i].intensity;
        if (scale.isEmpty()) continue;
        const double typical = *std::min_element(scale.cbegin(), scale.cend());   // the others may be partly another phase's
        QStringList gone;
        int strongSeen = 0;
        for (int i = 0; i < m.refl.size(); ++i) {
            if (m.refl[i].intensity < 30) continue;
            if (m.peakOf.value(i, -1) >= 0) { ++strongSeen; continue; }
            const double t = m.refl[i].tth + m.shift;
            if (pt.bg.size() != pt.scan.tth.size() || t < std::min(pt.scan.tth.first(), pt.scan.tth.last()) || t > std::max(pt.scan.tth.first(), pt.scan.tth.last())) continue;
            const bool up = pt.scan.tth.last() > pt.scan.tth.first();
            const auto at = up ? std::lower_bound(pt.scan.tth.cbegin(), pt.scan.tth.cend(), t) - pt.scan.tth.cbegin()
                               : std::lower_bound(pt.scan.tth.crbegin(), pt.scan.tth.crend(), t) - pt.scan.tth.crbegin();
            const int k0 = std::clamp(int(up ? at : pt.scan.tth.size() - 1 - at), 0, int(pt.bg.size()) - 1);
            // the smallest peak the search finds there: height ≥ k f √(background + height)
            const double f2 = pt.noise2(t), k2 = pt.minSnr * pt.minSnr, B = std::max(1.0, pt.bg[k0] / f2);   // B in counts: one count at least
            const double seen = f2 * (k2 + std::sqrt(k2 * k2 + 4 * k2 * B)) / 2;
            if (typical * m.refl[i].intensity > 3 * seen) gone << QStringLiteral("%1%2%3 at %4°").arg(m.refl[i].h).arg(m.refl[i].k).arg(m.refl[i].l).arg(t, 0, 'f', 1);
        }
        if (gone.size() < 2 || gone.size() < strongSeen) continue;
        m.verdict = Match::Possible;
        m.why = QStringLiteral("only %1 of %2 lines found; strong lines absent: %3").arg(m.found).arg(m.lines).arg(gone.mid(0, 5).join(QStringLiteral(", ")));
    }
    std::stable_sort(out.begin(), out.end(), [&](const Match &a, const Match &b) { return int(a.verdict) > int(b.verdict); });
    return out;
}

QVector<int> strongerThanPredicted(const Pattern &pt, const QVector<Match> &ms) {
    QSet<int> at, ok;
    for (const Match &m : ms) {
        if (m.verdict == Match::Absent || !m.twinOf.isEmpty()) continue;   // "not needed" phases are not reported
        for (int i = 0; i < m.refl.size(); ++i)
            if (m.peakOf.value(i, -1) >= 0 && m.refl[i].intensity >= 2) at << m.peakOf[i];
        for (int k : explainedBy(pt, m)) ok << k;
    }
    QVector<int> out;
    for (int k : at) if (!ok.contains(k)) out << k;
    std::sort(out.begin(), out.end());
    return out;
}

QVector<int> explainedBy(const Pattern &pt, const Match &m, const QSet<int> &shared) {
    // the phase's scale: median of observed area / calculated intensity over its own lines (not those other phases share);
    // a peak is explained when it is no more than 3× what the phase predicts there. A non-cubic phase's 00l lines take
    // their own scale, as in judge() (plates lying flat); a cubic textured family its own (texScale)
    const bool cubic = m.cell.system == QLatin1String("cubic");
    QMap<int, double> calc;
    QMap<int, bool> basal;
    for (int i = 0; i < m.refl.size(); ++i)
        if (m.peakOf.value(i, -1) >= 0 && m.refl[i].intensity >= 2) {
            const int k = m.peakOf[i];
            calc[k] += m.refl[i].intensity;
            const bool b = !cubic && m.refl[i].h == 0 && m.refl[i].k == 0 && m.refl[i].l != 0;
            basal[k] = (basal.contains(k) ? basal[k] : true) && b;
        }
    auto median = [](QVector<double> v) {
        std::sort(v.begin(), v.end());
        return v.isEmpty() ? NAN : v.size() % 2 ? v[v.size() / 2] : (v[v.size() / 2 - 1] + v[v.size() / 2]) / 2;
    };
    QVector<double> r0, r1, all;   // r1: 00l lines (non-cubic)
    for (auto it = calc.cbegin(); it != calc.cend(); ++it) {
        if (!(pt.peaks[it.key()].area > 0) || m.texPeaks.contains(it.key())) continue;
        const double v = pt.peaks[it.key()].area / it.value();
        all << v;
        if (shared.contains(it.key())) continue;
        (basal.value(it.key()) ? r1 : r0) << v;
    }
    QVector<int> out;
    if (m.texFamily == 4) return calc.keys().toVector();   // identified by positions: its intensities predict nothing
    if (all.isEmpty()) return out;
    double s0 = m.texFamily && m.texBase > 0 ? m.texBase : median(r0.isEmpty() && r1.isEmpty() ? all : r0.isEmpty() ? r1 : r0);
    const double s1 = r1.isEmpty() ? s0 : median(r1);
    for (auto it = calc.cbegin(); it != calc.cend(); ++it) {
        const double sc = m.texPeaks.contains(it.key()) ? s0 * m.texScale : basal.value(it.key()) ? s1 : s0;
        if (pt.peaks[it.key()].area <= 3 * sc * it.value()) out << it.key();
    }
    return out;
}

QVector<int> unexplainedPeaks(const Pattern &pt, const QVector<Match> &ms, double tol) {
    QVector<bool> hit(pt.peaks.size(), false);   // no line of a found phase there at all
    for (const Match &m : ms) {
        if (m.verdict == Match::Absent || !m.twinOf.isEmpty()) continue;   // "not needed" phases are not reported
        for (int i = 0; i < m.refl.size(); ++i)
            if (m.peakOf.value(i, -1) >= 0 && m.refl[i].intensity >= 2) hit[m.peakOf[i]] = true;
        // a weak peak on a weak calculated line (below the 2 % used for matching) is that line
        QVector<double> scale;   // and so is a clearer one no more than 3× as strong as calculated (a very strong phase shows its weakest lines)
        for (int k : explainedBy(pt, m)) {
            double c = 0;
            for (int i = 0; i < m.refl.size(); ++i) if (m.peakOf[i] == k) c += m.refl[i].intensity;
            if (c > 0) scale << pt.peaks[k].area / c;
        }
        std::sort(scale.begin(), scale.end());
        const double usual = scale.isEmpty() ? 0 : scale[scale.size() / 2];
        for (int k = 0; k < pt.peaks.size(); ++k) {
            double here = 0;   // together: equivalent lines may be listed apart when the atoms are given to few digits
            for (const Reflection &r : m.refl) if (std::abs(r.tth + m.shift - pt.peaks[k].tth) <= tol) here += r.intensity;
            if (here >= 0.3 && (pt.peaks[k].snr < 10 || pt.peaks[k].area <= 3 * usual * here)) hit[k] = true;
        }
    }
    // a peak much wider than the rest holds unresolved lines: a line anywhere under its excess width explains it
    QVector<double> widths;
    for (const Peak &p : pt.peaks) widths << p.fwhm;
    std::sort(widths.begin(), widths.end());
    const double typical = widths.isEmpty() ? 0 : widths[widths.size() / 2];
    for (int k = 0; k < hit.size(); ++k) {
        const double reach = 0.5 * (pt.peaks[k].fwhm - typical);
        if (hit[k] || reach <= tol) continue;
        for (const Match &m : ms) {
            if (m.verdict == Match::Absent || !m.twinOf.isEmpty()) continue;
            for (const Reflection &r : m.refl)
                if (r.intensity >= 2 && std::abs(r.tth + m.shift - pt.peaks[k].tth) <= reach) hit[k] = true;
        }
    }
    QVector<int> out;
    for (int k = 0; k < hit.size(); ++k) if (!hit[k]) out << k;
    return out;
}

CellFit refineCell(const Pattern &pt, const Phase &p, const Match &m, const QSet<int> &exclude) { return refineLines(pt, p, m, exclude, false); }

CellFit refineSampleCell(const Pattern &pt, const Phase &p, const Match &m, const QSet<int> &exclude) {
    CellFit plain = refineLines(pt, p, m, exclude, false);
    if (!plain.ok) return plain;
    const CellFit s = refineLines(pt, p, m, exclude, true);
    if (!s.ok) return plain;
    // one line more than cell terms: the plain fit held the zero error at the mean offset of the lines, which a cell change also causes
    if (plain.zeroFixed || std::abs(s.displacement) > 2 * s.sdisplacement) return s;
    // no displacement seen: the plain fit. A small one could still be there: at least the uncertainty of the fit that allows it
    const auto wider = [](double &e, double se, double x, double y) { e = std::hypot(std::max(e, se), x - y); };
    wider(plain.sa, s.sa, plain.a, s.a), wider(plain.sb, s.sb, plain.b, s.b), wider(plain.sc, s.sc, plain.c, s.c), wider(plain.svolume, s.svolume, plain.volume, s.volume);
    wider(plain.salpha, s.salpha, plain.alpha, s.alpha), wider(plain.sbeta, s.sbeta, plain.beta, s.beta), wider(plain.sgamma, s.sgamma, plain.gamma, s.gamma);
    return plain;
}

// displaced: a sample above or below the axis moves its lines by s·cos θ, fitted beside the zero error
static CellFit refineLines(const Pattern &pt, const Phase &p, const Match &m, const QSet<int> &exclude, bool displaced) {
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
    int np = basis.size() + 1;   // + the zero shift
    // observations: each calculated reflection matched to a peak that no other, distinguishable reflection claims
    struct Obs { int h, k, l; double tth; };
    QVector<Obs> obs;
    for (int i = 0; i < m.refl.size(); ++i) {
        const int pk = m.peakOf.value(i, -1);
        // matched lines of at least 2 % (as in the matching), on fitted peaks no other phase claims
        if (pk < 0 || !pt.peaks[pk].fitted || m.refl[i].intensity < 2 || exclude.contains(pk)) continue;
        if (!(m.refl[i].h || m.refl[i].k || m.refl[i].l)) continue;   // an unindexed card line fixes no cell parameter
        bool shared = false;
        for (int j = 0; j < m.refl.size(); ++j)
            if (j != i && m.peakOf.value(j) == pk && std::abs(m.refl[j].d - m.refl[i].d) > 1e-4 * m.refl[i].d && m.refl[j].intensity > 0.2 * m.refl[i].intensity)
                shared = true;
        bool again = false;
        for (const Obs &o : obs) again |= o.tth == pt.peaks[pk].tth;
        if (!shared && !again) obs.push_back({m.refl[i].h, m.refl[i].k, m.refl[i].l, pt.peaks[pk].tth});
    }
    f.used = obs.size();
    bool fitZero = displaced || obs.size() >= np + 1;   // too few lines: the zero shift stays at the matched one
    if (!fitZero) np -= 1;
    if (obs.size() < np + (displaced ? 0 : 1)) {   // displaced: the limits below stand for the lines missing
        f.why = QStringLiteral("%1 resolved reflections for %2 cell parameters: too few to refine").arg(obs.size()).arg(np);
        return f;
    }
    np += displaced;
    f.zeroFixed = !fitZero;
    f.parameters = np;
    // start from the reference cell
    const M3 g0 = inv(metric(p.a, p.b, p.c, p.alpha, p.beta, p.gamma));
    const std::array<double, 6> T0{g0[0][0], g0[1][1], g0[2][2], 2 * g0[1][2], 2 * g0[0][2], 2 * g0[0][1]};
    QVector<double> par(basis.size() + 2, 0);   // the cell terms, the zero error, the displacement
    for (int j = 0; j < basis.size(); ++j) {   // least-squares projection of T0 on the basis (exact when the cell obeys the system)
        double num = 0, den = 0;
        for (int k = 0; k < 6; ++k) num += basis[j][k] * T0[k], den += basis[j][k] * basis[j][k];
        par[j] = num / den;
    }
    par[basis.size()] = displaced ? 0 : m.shift;
    const double lam = pt.l1;
    // a zero error and a displacement move the lines nearly alike over a short range; both have limits (standard deviations in
    // degrees). Few lines say little about their own scatter: kLine counts as much as kLineWeight lines.
    constexpr double kZero = 0.08, kDisplaced = 0.25, kLine = 0.004, kLineWeight = 2;
    auto terms = [&](const QVector<double> &pp) {
        std::array<double, 6> T{};
        for (int j = 0; j < basis.size(); ++j) for (int k = 0; k < 6; ++k) T[k] += pp[j] * basis[j][k];
        return T;
    };
    auto calc = [&](const std::array<double, 6> &T, const Obs &o, double *dtdq) {
        const double Q = T[0] * o.h * o.h + T[1] * o.k * o.k + T[2] * o.l * o.l + T[3] * o.k * o.l + T[4] * o.h * o.l + T[5] * o.h * o.k;
        if (!(Q > 1e-12)) return double(NAN);
        const double sn = lam * std::sqrt(Q) / 2;
        if (sn >= 1) return double(NAN);
        if (dtdq) *dtdq = lam / (2 * std::sqrt(Q) * std::sqrt(1 - sn * sn)) / kDeg;
        return 2 * std::asin(sn) / kDeg;
    };
    QVector<double> N(np * np), cov(np * np);
    double rss = 0, s2 = kLine * kLine;   // the variance of one line
    bool converged = false;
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
            const double cosine = std::cos(c / 2 * kDeg), r = o.tth - (c + par[basis.size()] + par[basis.size() + 1] * cosine);
            rss += r * r;
            QVector<double> J(np);
            const std::array<double, 6> hk{double(o.h * o.h), double(o.k * o.k), double(o.l * o.l), double(o.k * o.l), double(o.h * o.l), double(o.h * o.k)};
            for (int j = 0; j < basis.size(); ++j) {
                double dq = 0;
                for (int k = 0; k < 6; ++k) dq += basis[j][k] * hk[k];
                J[j] = dt * dq;
            }
            if (fitZero) J[basis.size()] = 1;
            if (displaced) J[basis.size() + 1] = cosine;
            for (int a = 0; a < np; ++a) {
                g[a] += J[a] * r;
                for (int b = 0; b < np; ++b) N[a * np + b] += J[a] * J[b];
            }
        }
        if (displaced) {
            // the limits are in degrees, the lines in units of their scatter, which the fit itself shows (settled in a few rounds)
            const std::pair<int, double> limits[] = {{int(basis.size()), kZero}, {int(basis.size()) + 1, kDisplaced}};
            if (it > 0 && it < 12) {
                double free = obs.size() - np + kLineWeight;
                for (const auto &[k, limit] : limits) free += std::clamp(s2 / (limit * limit) * cov[k * np + k], 0.0, 1.0);   // as far as its limit holds it, a parameter is not fitted
                s2 = (rss + kLineWeight * kLine * kLine) / free;
            }
            for (const auto &[k, limit] : limits) {
                const double w = s2 / (limit * limit);
                N[k * np + k] += w, g[k] -= w * par[k];
            }
        }
        if (bad) { f.why = QStringLiteral("the refinement left the reachable range"); return f; }
        // invert N (Gauss–Jordan) for the step and the covariance
        QVector<double> M(np * 2 * np, 0);
        double diagMax = 0;
        for (int a = 0; a < np; ++a) diagMax = std::max(diagMax, std::abs(N[a * np + a]));
        for (int a = 0; a < np; ++a) { for (int b = 0; b < np; ++b) M[a * 2 * np + b] = N[a * np + b]; M[a * 2 * np + np + a] = 1; }
        for (int c = 0; c < np; ++c) {
            int pv = c;
            for (int r = c + 1; r < np; ++r) if (std::abs(M[r * 2 * np + c]) > std::abs(M[pv * 2 * np + c])) pv = r;
            if (std::abs(M[pv * 2 * np + c]) < 1e-12 * std::max(1e-300, diagMax)) { f.why = QStringLiteral("the reflections do not fix every cell parameter"); return f; }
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
            step = std::max(step, std::abs(da) / std::max(std::abs(par[a]), a < basis.size() ? 1e-6 : 1.0));   // the zero error and the displacement: in degrees, 0 is a good answer
        }
        if (step < 1e-10 && (!displaced || it >= 12)) { converged = true; break; }
    }
    if (!converged) { f.why = QStringLiteral("the refinement did not converge"); return f; }
    if (!displaced) s2 = rss / std::max(1, int(obs.size()) - np);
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
    f.a = c0[0], f.b = c0[1], f.c = c0[2], f.alpha = c0[3], f.beta = c0[4], f.gamma = c0[5], f.volume = c0[6], f.zero = par[basis.size()];
    for (double &v : var) v = std::max(0.0, v);   // round-off can leave a tiny negative variance
    f.sa = std::sqrt(var[0]), f.sb = std::sqrt(var[1]), f.sc = std::sqrt(var[2]), f.salpha = std::sqrt(var[3]), f.sbeta = std::sqrt(var[4]), f.sgamma = std::sqrt(var[5]);
    f.svolume = std::sqrt(var[6]), f.szero = fitZero ? std::sqrt(std::max(0.0, cov[basis.size() * np + basis.size()] * s2)) : 0.0;
    if (displaced) f.displacement = par[basis.size() + 1], f.sdisplacement = std::sqrt(std::max(0.0, cov[np * np - 1] * s2));
    Phase fitted;
    fitted.a = f.a, fitted.b = f.b, fitted.c = f.c, fitted.alpha = f.alpha, fitted.beta = f.beta, fitted.gamma = f.gamma;
    f.ok = std::isfinite(f.a + f.b + f.c + f.volume + f.alpha + f.beta + f.gamma + f.zero)
           && std::all_of(cov.cbegin(), cov.cend(), [](double v) { return std::isfinite(v); }) && validCell(fitted);
    if (!f.ok) f.why = QStringLiteral("no valid cell");
    return f;
}

}  // namespace xrd
