#include "core/hall.h"

#include <QRegularExpression>
#include <QSet>
#include <cmath>

namespace xrd {
namespace {

// integer operators: translations in 1/24 of the cell edges (twelfths, and room for the shifts)
struct Op {
    int r[3][3] = {};
    int t[3] = {};
};
constexpr int kDiv = 24, kMaxOps = 192;

int mod(int v) { return ((v % kDiv) + kDiv) % kDiv; }

Op mul(const Op &a, const Op &b) {
    Op c;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) c.r[i][j] += a.r[i][k] * b.r[k][j];
        c.t[i] = a.t[i];
        for (int k = 0; k < 3; ++k) c.t[i] += a.r[i][k] * b.t[k];
        c.t[i] = mod(c.t[i]);
    }
    return c;
}

QByteArray key(const Op &o) {
    QByteArray k;
    for (const auto &row : o.r) for (int v : row) k += char(v + 8);
    for (int v : o.t) k += char(mod(v) + 1);
    return k;
}

Op make(std::initializer_list<int> m) {
    Op o;
    int k = 0;
    for (int v : m) o.r[k / 3][k % 3] = v, ++k;
    return o;
}

// the operator seen along another axis: axis z -> x (1) or y (2), the indices moved round
Op turned(const Op &o, int axis) {   // axis: 0 x, 1 y, 2 z
    const int s = (axis + 1) % 3;    // z (2) goes to axis: index i -> (i + s) mod 3
    Op q;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) q.r[(i + s) % 3][(j + s) % 3] = o.r[i][j];
    return q;
}

}  // namespace

QVector<SymOp> hallOperators(const QString &symbol) {
    QString s = symbol.simplified();
    if (s.size() > 60) return {};
    QVector<Op> gen;
    Op one = make({1, 0, 0, 0, 1, 0, 0, 0, 1});
    int shift[3] = {0, 0, 0};
    if (const int p = int(s.indexOf(QLatin1Char('('))); p >= 0) {   // an origin shift in twelfths: (0 0 1); other changes of basis are not read
        static const QRegularExpression v(QStringLiteral("^\\((-?\\d+) (-?\\d+) (-?\\d+)\\)$"));
        const auto m = v.match(s.mid(p).trimmed());
        if (!m.hasMatch()) return {};
        for (int k = 0; k < 3; ++k) shift[k] = m.captured(k + 1).toInt() * kDiv / 12;
        s = s.left(p).trimmed();
    }
    const QStringList w = s.split(QLatin1Char(' '), Qt::SkipEmptyParts);
    if (w.isEmpty()) return {};
    QString lattice = w[0].toUpper();
    if (lattice.startsWith(QLatin1Char('-'))) {
        Op inv = make({-1, 0, 0, 0, -1, 0, 0, 0, -1});
        gen << inv;
        lattice.remove(0, 1);
    }
    if (lattice.size() != 1) return {};
    auto centring = [&](int a, int b, int c) {   // in twelfths
        Op o = one;
        o.t[0] = mod(a * 2), o.t[1] = mod(b * 2), o.t[2] = mod(c * 2);
        gen << o;
    };
    switch (lattice[0].unicode()) {
    case 'P': break;
    case 'A': centring(0, 6, 6); break;
    case 'B': centring(6, 0, 6); break;
    case 'C': centring(6, 6, 0); break;
    case 'I': centring(6, 6, 6); break;
    case 'R': centring(8, 4, 4), centring(4, 8, 8); break;
    case 'F': centring(0, 6, 6), centring(6, 0, 6); break;
    default: return {};
    }
    int firstN = 0, firstAxis = 2, count = 0;
    static const QRegularExpression part(QStringLiteral("^(-?)([12346])([12345]?)([xyz]?)(['\"*]?)([12345]?)([abcnuvwd]*)$"));
    for (int k = 1; k < w.size(); ++k) {
        QString token = w[k];
        const auto m = part.match(token);
        if (!m.hasMatch() || ++count > 4) return {};
        const bool improper = !m.captured(1).isEmpty();
        const int n = m.captured(2).toInt();
        const QString screwText = m.captured(3) + m.captured(6);
        if (screwText.size() > 1) return {};
        const int screw = screwText.toInt();
        if (screw >= n) return {};
        QString axis = m.captured(4), diag = m.captured(5);
        if (n == 1) axis = QStringLiteral("z"), diag.clear();
        else if (axis.isEmpty() && diag.isEmpty()) {
            if (count == 1) axis = QStringLiteral("z");
            else if (n == 2 && count == 2) {
                if (firstN == 2 || firstN == 4) axis = QStringLiteral("x");
                else diag = QStringLiteral("'");
            } else if (n == 3) diag = QStringLiteral("*");
            else axis = QStringLiteral("z");
        }
        Op o;
        int dir = firstAxis;   // the axis a screw translation runs along
        if (diag == QLatin1String("*")) {
            if (n != 3) return {};
            o = make({0, 0, 1, 1, 0, 0, 0, 1, 0});
        } else if (!diag.isEmpty()) {
            if (n != 2) return {};
            const int about = axis.isEmpty() ? firstAxis : axis[0].unicode() - 'x';
            o = turned(diag == QLatin1String("'") ? make({0, -1, 0, -1, 0, 0, 0, 0, -1}) : make({0, 1, 0, 1, 0, 0, 0, 0, -1}), about);
        } else {
            dir = axis[0].unicode() - 'x';
            o = n == 1   ? one
                : n == 2 ? make({-1, 0, 0, 0, -1, 0, 0, 0, 1})
                : n == 3 ? make({0, -1, 0, 1, -1, 0, 0, 0, 1})
                : n == 4 ? make({0, -1, 0, 1, 0, 0, 0, 0, 1})
                         : make({1, -1, 0, 1, 0, 0, 0, 0, 1});
            o = turned(o, dir);
        }
        if (improper) for (auto &row : o.r) for (int &v : row) v = -v;
        if (screw) o.t[dir] += kDiv * screw / n;
        for (const QChar c : m.captured(7)) {
            const int h = kDiv / 2, q = kDiv / 4;
            switch (c.unicode()) {
            case 'a': o.t[0] += h; break;
            case 'b': o.t[1] += h; break;
            case 'c': o.t[2] += h; break;
            case 'n': o.t[0] += h, o.t[1] += h, o.t[2] += h; break;
            case 'u': o.t[0] += q; break;
            case 'v': o.t[1] += q; break;
            case 'w': o.t[2] += q; break;
            case 'd': o.t[0] += q, o.t[1] += q, o.t[2] += q; break;
            }
        }
        for (int &v : o.t) v = mod(v);
        if (count == 1) firstN = n, firstAxis = dir;
        gen << o;
    }
    // the origin shift: t' = t + v - R v
    for (Op &o : gen)
        for (int i = 0; i < 3; ++i) {
            int rv = 0;
            for (int j = 0; j < 3; ++j) rv += o.r[i][j] * shift[j];
            o.t[i] = mod(o.t[i] + shift[i] - rv);
        }
    // close the group
    QVector<Op> all{one};
    QSet<QByteArray> have{key(one)};
    for (int i = 0; i < all.size(); ++i)
        for (const Op &g : gen) {
            const Op o = mul(g, all[i]);
            if (have.contains(key(o))) continue;
            if (all.size() >= kMaxOps) return {};   // not a space group
            have << key(o);
            all << o;
        }
    QVector<SymOp> out;
    for (const Op &o : all) {
        SymOp q;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) q.r[i][j] = o.r[i][j];
            q.t[i] = double(o.t[i]) / kDiv;
        }
        out << q;
    }
    return out;
}

bool sameGroup(const QVector<SymOp> &a, const QVector<SymOp> &b) {
    auto keys = [](const QVector<SymOp> &v) {
        QSet<QByteArray> s;
        for (const SymOp &o : v) {
            Op q;
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) q.r[i][j] = int(std::lround(o.r[i][j]));
                q.t[i] = mod(int(std::lround(o.t[i] * kDiv)));
            }
            s << key(q);
        }
        return s;
    };
    return keys(a) == keys(b);
}

}  // namespace xrd
