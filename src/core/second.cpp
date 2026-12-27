#include "core/second.h"

#include <algorithm>
#include <numeric>

// Two descriptions of the lines of one phase are compared on the scan itself. One cell: every line with an intensity of
// its own, and a second, concentric part of another width, also of its own intensity, so that strain, small crystals and
// faults that broaden some lines more than others are covered. Two cells: every line twice, the second set moved by the
// other cell and with one common share. Only a set of lines moved as the structure demands makes the second better.
namespace xrd {
namespace {
constexpr double kShape = 0.03;   // relative error of the calculated line shape

struct Line { int h, k, l; double I; };
struct Column { int from = 0; QVector<double> v; };
using Vec = QVector<double>;

struct Model {
    QVector<double> x, y, var;
    QVector<char> on;      // points used
    QVector<Line> lines;
    Phase cell;
    double l1 = 0, l2 = 0, ratio = 0, scale = 1, lo = 0, hi = 0, sinMean = 0.3;
    int axes = 1;          // free axes: 1 cubic, 2 a and c, 3 all
    bool two = false;      // two cells, or one cell and a concentric part
    // p: cell (axes), offset, ln width, tan term, eta, asymmetry | one: ln width ratio | two: cell (axes), ln width ratio, share
    int size() const { return axes + 5 + (two ? axes + 2 : 1); }
    std::array<double, 3> factors(const double *p) const {
        if (axes == 1) return {1 + p[0], 1 + p[0], 1 + p[0]};
        if (axes == 2) return {1 + p[0], 1 + p[0], 1 + p[1]};
        return {1 + p[0], 1 + p[1], 1 + p[2]};
    }
    double place(const Line &l, const std::array<double, 3> &f, double off, double lambda) const {
        Phase c = cell;
        c.a *= f[0], c.b *= f[1], c.c *= f[2];
        return twoTheta(c.d(l.h, l.k, l.l), lambda) + off;
    }
    int at(double t) const { return int(std::lower_bound(x.cbegin(), x.cend(), t) - x.cbegin()); }
    void add(Column &c, double t, double w, double eta, double asym, double area) const {   // one line of area `area`, wider to low angles
        if (!std::isfinite(t)) return;
        const double u = std::clamp(asym / std::tan(std::clamp(t, 5.0, 175.0) * M_PI / 360), -0.4, 0.4), wl = w * (1 + u), wr = w * (1 - u);
        const double k = area / (w * (eta * M_PI / 2 + (1 - eta) * std::sqrt(M_PI / std::log(2.0)) / 2));
        for (int i = std::max(at(t - 5 * w), c.from); i < c.from + c.v.size() && x[i] < t + 5 * w; ++i) c.v[i - c.from] += k * pseudoVoigt(x[i], t, x[i] < t ? wl : wr, eta);
    }
    // residuals (weighted) for p; the linear intensities are solved for
    bool residual(const Vec &p, Vec *res, Vec *model = nullptr) const {
        const auto f1 = factors(p.constData()), f2 = two ? factors(p.constData() + axes + 5) : f1;
        const double off = p[axes], w0 = std::exp(p[axes + 1]), wt = p[axes + 2], eta = std::clamp(p[axes + 3], 0.0, 1.0), as = p[axes + 4];
        const double wr = std::exp(two ? p[2 * axes + 5] : p[axes + 5]), share = two ? p[2 * axes + 6] : 0;
        const int n = int(lines.size()), per = two ? 1 : 2, nodes = std::max(2, int((hi - lo) / 12) + 2), N = n * per + nodes;
        QVector<Column> col(N);
        Vec prior(N, 0), sd(N, 1);
        for (int i = 0; i < n; ++i) {
            const double t1 = place(lines[i], f1, off, l1), t1b = place(lines[i], f1, off, l2), t2 = two ? place(lines[i], f2, off, l1) : t1, t2b = two ? place(lines[i], f2, off, l2) : t1b;
            if (!std::isfinite(t1) || !std::isfinite(t2)) return false;
            const double w = std::sqrt(w0 * w0 + std::pow(wt * std::tan(t1 * M_PI / 360), 2)), w2 = std::clamp(w * wr, 0.02, 3.0), wide = 5 * std::max(w, w2);
            const double from = std::min(t1, t2) - wide, to = std::max({t1, t2, t1b, t2b}) + wide;
            for (int q = 0; q < per; ++q) {
                Column &c = col[i * per + q];
                c.from = at(from), c.v.fill(0, std::max(0, at(to) - c.from));
                const auto pair = [&](double a, double b, double width, double area) { add(c, a, width, eta, as, area / (1 + ratio)); if (ratio > 0) add(c, b, width, eta, as, area * ratio / (1 + ratio)); };
                if (two) pair(t1, t1b, w, 1 - share), pair(t2, t2b, w2, share);
                else pair(t1, t1b, q ? w2 : w, 1);
                prior[i * per + q] = q ? 0 : scale * lines[i].I, sd[i * per + q] = 0.4 * scale * (lines[i].I + 0.5);
            }
        }
        for (int j = 0; j < nodes; ++j) {   // what the background is off by
            const double step = (hi - lo) / (nodes - 1), mid = lo + j * step;
            Column &c = col[n * per + j];
            c.from = at(mid - step), c.v.resize(std::max(0, at(mid + step) - c.from));
            for (int i = 0; i < c.v.size(); ++i) c.v[i] = 1 - std::abs(x[c.from + i] - mid) / step;
            sd[n * per + j] = 0.02 * scale * 100 / std::max(0.02, w0);
        }
        QVector<char> out(N, 0);
        Vec A(N, 0);
        for (int pass = 0; pass < 3; ++pass) {
            QVector<Vec> M(N, Vec(N, 0));
            Vec b(N, 0);
            for (int i = 0; i < N; ++i) {
                if (out[i]) { M[i][i] = 1; continue; }
                const Column &c = col[i];
                double s = 0;
                for (int k = 0; k < c.v.size(); ++k) if (on[c.from + k]) s += c.v[k] * y[c.from + k] / var[c.from + k];
                b[i] = s + prior[i] / sd[i] / sd[i], M[i][i] = 1 / sd[i] / sd[i];
                for (int j = 0; j <= i; ++j) {
                    if (out[j]) continue;
                    const Column &d = col[j];
                    const int u = std::max(c.from, d.from), v = std::min(c.from + int(c.v.size()), d.from + int(d.v.size()));
                    double z = 0;
                    for (int k = u; k < v; ++k) if (on[k]) z += c.v[k - c.from] * d.v[k - d.from] / var[k];
                    M[i][j] += z;
                }
            }
            for (int i = 0; i < N; ++i) {   // Cholesky
                for (int j = 0; j <= i; ++j) {
                    double z = M[i][j];
                    const double *mi = M[i].constData(), *mj = M[j].constData();
                    for (int k = 0; k < j; ++k) z -= mi[k] * mj[k];
                    if (i == j) { if (!(z > 0)) return false; M[i][i] = std::sqrt(z); }
                    else M[i][j] = z / M[j][j];
                }
            }
            for (int i = 0; i < N; ++i) { double z = b[i]; for (int k = 0; k < i; ++k) z -= M[i][k] * A[k]; A[i] = z / M[i][i]; }
            for (int i = N - 1; i >= 0; --i) { double z = A[i]; for (int k = i + 1; k < N; ++k) z -= M[k][i] * A[k]; A[i] = z / M[i][i]; }
            bool again = false;
            for (int i = 0; i < n * per; ++i) if (!out[i] && A[i] < 0) out[i] = 1, again = true;
            if (!again) break;
        }
        for (int i = 0; i < n * per; ++i) A[i] = std::max(0.0, A[i]);
        Vec m(x.size(), 0);
        for (int i = 0; i < N; ++i) for (int k = 0; k < col[i].v.size(); ++k) m[col[i].from + k] += A[i] * col[i].v[k];
        res->clear();
        res->reserve(x.size() + N);
        for (int k = 0; k < x.size(); ++k) *res << (on[k] ? (y[k] - m[k]) / std::sqrt(var[k]) : 0);
        for (int i = 0; i < N; ++i) *res << (A[i] - prior[i]) / sd[i];
        if (model) *model = m;
        return true;
    }
    void hold(Vec &p) const {
        for (int i = 0; i < axes; ++i) p[i] = std::clamp(p[i], -0.01, 0.01);
        p[axes] = std::clamp(p[axes], -0.4, 0.4), p[axes + 1] = std::clamp(p[axes + 1], std::log(0.03), std::log(2.0)), p[axes + 2] = std::clamp(p[axes + 2], 0.0, 2.0);
        p[axes + 3] = std::clamp(p[axes + 3], 0.0, 1.0), p[axes + 4] = std::clamp(p[axes + 4], -0.08, 0.08);
        if (!two) { p[axes + 5] = std::clamp(p[axes + 5], std::log(1.3), std::log(6.0)); return; }
        for (int i = 0; i < axes; ++i) p[axes + 5 + i] = std::clamp(p[axes + 5 + i], -0.07, 0.07);
        p[2 * axes + 5] = std::clamp(p[2 * axes + 5], std::log(0.5), std::log(3.0)), p[2 * axes + 6] = std::clamp(p[2 * axes + 6], 0.0, 0.97);
    }
    static double sum(const Vec &r) { return std::inner_product(r.cbegin(), r.cend(), r.cbegin(), 0.0); }
    double refine(Vec &p, int rounds, QVector<Vec> *cov = nullptr) const {
        const int n = size();
        Vec r;
        hold(p);
        if (!residual(p, &r)) return INFINITY;
        double q = sum(r), damp = 1e-2;
        QVector<Vec> H;
        for (int it = 0; it < rounds; ++it) {
            QVector<Vec> J(n);
            for (int i = 0; i < n; ++i) {
                Vec t = p;
                double h = i < axes || (two && i >= axes + 5 && i < 2 * axes + 5) ? 5e-5 : 5e-3;
                t[i] += h, hold(t);
                if (t[i] == p[i]) t[i] -= h, h = -h;
                if (!residual(t, &J[i])) return INFINITY;
                for (int k = 0; k < r.size(); ++k) J[i][k] = (J[i][k] - r[k]) / h;
            }
            H = QVector<Vec>(n, Vec(n, 0));
            Vec g(n, 0);
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j <= i; ++j) H[i][j] = H[j][i] = std::inner_product(J[i].cbegin(), J[i].cend(), J[j].cbegin(), 0.0);
                g[i] = -std::inner_product(J[i].cbegin(), J[i].cend(), r.cbegin(), 0.0);
            }
            bool better = false;
            double was = q;
            for (int t = 0; t < 5 && !better; ++t, damp *= 8) {
                Vec d = solve(H, g, damp), u = p, s;
                for (int i = 0; i < n; ++i) u[i] += d[i];
                hold(u);
                if (residual(u, &s) && sum(s) < q) p = u, r = s, q = sum(s), better = true, damp /= 40;
            }
            if (!better || was - q < 1e-3 * q) break;
        }
        if (cov) {
            cov->clear();
            for (int j = 0; j < n; ++j) { Vec e(n, 0); e[j] = 1; *cov << solve(H, e, 1e-9); }
        }
        return q;
    }
    static Vec solve(QVector<Vec> a, Vec b, double damp) {
        const int n = int(b.size());
        for (int i = 0; i < n; ++i) a[i][i] = a[i][i] * (1 + damp) + 1e-9;
        for (int i = 0; i < n; ++i)   // symmetric and positive: no exchange of rows
            for (int r = i + 1; r < n; ++r) {
                const double q = a[r][i] / a[i][i];
                for (int c = i; c < n; ++c) a[r][c] -= q * a[i][c];
                b[r] -= q * b[i];
            }
        for (int i = n - 1; i >= 0; --i) { for (int c = i + 1; c < n; ++c) b[i] -= a[i][c] * b[c]; b[i] /= a[i][i]; }
        return b;
    }
};
}  // namespace

QString SecondCell::cellText() const {
    const auto n = [](double v, double s) { return QString::number(v, 'f', s < 0.0007 ? 4 : s < 0.007 ? 3 : 2); };
    if (system == QLatin1String("cubic")) return QStringLiteral("a %1 Å").arg(n(cell[0], sCell[0]));
    if (system == QLatin1String("tetragonal") || system == QLatin1String("hexagonal")) return QStringLiteral("a %1, c %2 Å").arg(n(cell[0], sCell[0]), n(cell[2], sCell[2]));
    return QStringLiteral("a %1, b %2, c %3 Å").arg(n(cell[0], sCell[0]), n(cell[1], sCell[1]), n(cell[2], sCell[2]));
}

SecondCell secondCell(const Pattern &pt, const QVector<Match> &ms, int which) {
    SecondCell out;
    out.match = which;
    const Match &m = ms[which];
    const auto &tth = pt.scan.tth;
    if (m.verdict != Match::Present || !m.twinOf.isEmpty() || m.cell.ops.isEmpty() || m.found < 3 || tth.size() < 100 || tth.first() > tth.last()) return out;
    Vec widths;
    for (int i = 0; i < m.refl.size(); ++i) if (const int k = m.peakOf.value(i, -1); k >= 0 && pt.peaks[k].fitted) widths << pt.peaks[k].fwhm;
    if (widths.size() < 3) return out;
    std::sort(widths.begin(), widths.end());
    const double w = std::clamp(widths[widths.size() / 3], 0.04, 1.5);

    Model one;
    one.cell = m.cell, one.l1 = pt.l1, one.l2 = pt.l2, one.ratio = std::isfinite(pt.ratio) && pt.l2 > 0 ? pt.ratio : 0;
    if (!(one.ratio > 0)) one.l2 = one.l1, one.ratio = 0;
    out.system = m.cell.system;
    one.axes = m.cell.system == QLatin1String("cubic") ? 1 : m.cell.system == QLatin1String("tetragonal") || m.cell.system == QLatin1String("hexagonal") ? 2 : 3;
    // the lines, equal spacings together, the strongest 32
    QVector<QPair<double, Line>> list;
    for (const Reflection &r : m.refl) {
        if (!list.isEmpty() && std::abs(list.last().first - r.tth) < 1e-4) list.last().second.I += r.intensity;
        else list.push_back({r.tth, {r.h, r.k, r.l, r.intensity}});
    }
    list.erase(std::remove_if(list.begin(), list.end(), [&](const auto &a) { return a.second.I < 1 || a.first + m.shift < tth.first() + w || a.first + m.shift > tth.last() - w; }), list.end());
    std::sort(list.begin(), list.end(), [](const auto &a, const auto &b) { return a.second.I > b.second.I; });
    if (list.size() > 32) list.resize(32);
    if (list.size() < 3) return out;
    one.lo = 1e9, one.hi = 0;
    double all = 0;
    for (const auto &a : list) one.lines << a.second, all += a.second.I, one.lo = std::min(one.lo, a.first + m.shift), one.hi = std::max(one.hi, a.first + m.shift);
    one.lo = std::max(tth.first(), one.lo * 0.95 - 8 * w), one.hi = std::min(tth.last(), one.hi * 1.05 + 8 * w);
    // the scan without its background and without the peaks of other phases, in steps of a fifth of the width
    const int bin = std::max(1, int(w / 5 / std::abs(pt.scan.step())));
    QVector<const Peak *> foreign;
    QVector<char> known(pt.peaks.size(), 0);
    for (int i = 0; i < m.refl.size(); ++i) if (const int k = m.peakOf.value(i, -1); k >= 0 && m.refl[i].intensity >= 1) known[k] = 1;
    QVector<QPair<double, double>> blank;
    for (const Match &o : ms) {
        if (&o == &m || o.verdict != Match::Present || !o.twinOf.isEmpty()) continue;
        QSet<int> mine;
        for (int i = 0; i < o.refl.size(); ++i) if (const int k = o.peakOf.value(i, -1); k >= 0 && o.refl[i].intensity >= 1) mine << k;
        for (int k : mine) { const Peak &p = pt.peaks[k]; const double h = known[k] ? 2 * p.fwhm : 1.2 * p.fwhm; blank.push_back({p.tth - h, (one.ratio > 0 ? kAlpha2Position(p.tth, one.l1, one.l2) : p.tth) + h}); if (!known[k]) foreign << &p; }
    }
    for (int i = 0; i + bin <= tth.size(); i += bin) {
        double x = 0, y = 0, v = 0;
        for (int k = i; k < i + bin; ++k) x += tth[k], y += pt.scan.counts[k] - pt.bg[k], v += pt.noise2(tth[k]) * std::max(1.0, pt.scan.counts[k]);
        x /= bin, y /= bin, v /= bin * bin;
        if (x < one.lo || x > one.hi) continue;
        for (const Peak *p : foreign) {
            const double t2 = one.ratio > 0 ? kAlpha2Position(p->tth, one.l1, one.l2) : p->tth, e = std::clamp(p->eta, 0.0, 1.0);
            if (x < p->tth - 8 * p->fwhm || x > t2 + 8 * p->fwhm) continue;
            y -= p->height * (pseudoVoigt(x, p->tth, p->fwhm, e) + (one.ratio > 0 ? one.ratio * pseudoVoigt(x, t2, p->fwhm, e) : 0));
        }
        one.x << x, one.y << y, one.var << v;
        one.on << std::none_of(blank.cbegin(), blank.cend(), [&](const auto &b) { return x > b.first && x < b.second; });
    }
    const int N = int(one.x.size());
    if (N < 60) return out;
    double area = 0;
    for (int i = 1; i < N; ++i) if (one.on[i]) area += std::max(0.0, one.y[i]) * (one.x[i] - one.x[i - 1]);
    one.scale = area / all;
    for (int i = 0; i < N; ++i) {   // the shape is not known better than this; the highest of the neighbours, for the flanks
        double top = 0;
        for (int k = std::max(0, i - 2); k <= std::min(N - 1, i + 2); ++k) top = std::max(top, one.y[k]);
        one.var[i] += std::pow(kShape * top, 2);
    }
    Vec p(one.size(), 0);
    p[one.axes] = m.shift, p[one.axes + 1] = std::log(w), p[one.axes + 2] = 0.1 * w, p[one.axes + 3] = 0.5, p[one.axes + 5] = std::log(2.5);
    const Vec begin = p;
    const double qOne = one.refine(p, 8);
    if (!std::isfinite(qOne)) return out;
    const double dof = std::accumulate(one.on.cbegin(), one.on.cend(), 0.0);
    out.chiOne = qOne / dof;
    if (out.chiOne < 1.1) return out;   // one cell describes everything

    Model two = one;
    two.two = true;
    // where the second set may lie: intensity left at its places when the first is taken away at the cell the peaks gave
    QVector<QPair<double, std::array<double, 3>>> starts;
    {
        Vec place;
        for (const Line &l : one.lines) place << one.place(l, {1, 1, 1}, m.shift, pt.l1);
        Vec rest = one.y;   // points on the first set say nothing
        for (int i = 0; i < N; ++i) if (!one.on[i]) rest[i] = NAN;
        const double unit = one.scale / (1.3 * w);   // height of a line of intensity 1
        const auto score = [&](const std::array<double, 3> &e) {
            double got = 0, asked = 0;
            for (int i = 0; i < one.lines.size(); ++i) {
                const Line &l = one.lines[i];
                if (l.I < 8) continue;
                const double t = one.place(l, {1 + e[0], 1 + e[1], 1 + e[2]}, m.shift, pt.l1);
                double near = 1e9;
                for (int k = 0; k < place.size(); ++k) if (one.lines[k].I > 0.1 * l.I) near = std::min(near, std::abs(t - place[k]));
                if (near < 0.9 * w || !std::isfinite(t)) continue;
                const int k = one.at(t);
                if (k < 1 || k >= N - 1 || std::isnan(rest[k])) continue;
                asked += l.I, got += l.I * std::clamp((rest[k - 1] + rest[k] + rest[k + 1]) / 3 / (unit * l.I), 0.0, 0.6);
            }
            return asked > 0.15 * all ? got / asked * std::sqrt(std::min(1.0, asked / all / 0.5)) : 0;
        };
        const int ax0 = one.axes;
        const double fine = one.axes == 1 ? 0.001 : one.axes == 2 ? 0.0025 : 0.005;
        const int reach = int(0.055 / fine);
        for (int a = -reach; a <= reach; ++a)
            for (int b = one.axes == 3 ? -reach : 0; b <= (one.axes == 3 ? reach : 0); ++b)
                for (int c = one.axes > 1 ? -reach : 0; c <= (one.axes > 1 ? reach : 0); ++c) {
                    const std::array<double, 3> e{a * fine, one.axes == 3 ? b * fine : a * fine, one.axes == 1 ? a * fine : c * fine};
                    starts.push_back({score(e), e});
                }
        std::sort(starts.begin(), starts.end(), [](const auto &a, const auto &b) { return a.first > b.first; });
        QVector<QPair<double, std::array<double, 3>>> few;
        for (const auto &s : starts) {
            if (few.size() >= (ax0 == 1 ? 4 : 8) || s.first < 0.02) break;
            if (std::none_of(few.cbegin(), few.cend(), [&](const auto &o) { return std::max({std::abs(o.second[0] - s.second[0]), std::abs(o.second[1] - s.second[1]), std::abs(o.second[2] - s.second[2])}) < 2.5 * fine; })) few << s;
        }
        for (double e : {-0.012, -0.005, 0.005, 0.012}) few.push_back({0, {e, e, e}});
        starts = few;
    }
    double best = INFINITY;
    Vec pTwo;
    const int ax = one.axes;
    QVector<QPair<double, Vec>> tried;
    for (const auto &s : starts)
        for (int from : {0, 1}) {   // the first cell as the peaks gave it, or as the fit with one cell moved it
            Vec t(two.size(), 0);
            for (int i = 0; i < ax + 5; ++i) t[i] = from ? p[i] : begin[i];
            t[ax + 5] = s.second[0] + (from ? p[0] : 0);
            if (ax > 1) t[2 * ax + 4] = s.second[2] + (from ? p[ax - 1] : 0);
            if (ax == 3) t[ax + 6] = s.second[1] + (from ? p[1] : 0);
            t[2 * ax + 6] = 0.25;
            Vec r;
            two.hold(t);
            if (two.residual(t, &r)) tried.push_back({Model::sum(r), t});
        }
    const auto less = [](const auto &a, const auto &b) { return a.first < b.first; };
    std::sort(tried.begin(), tried.end(), less);
    if (tried.size() > 6) tried.resize(6);
    for (auto &t : tried) t.first = two.refine(t.second, 2);
    std::sort(tried.begin(), tried.end(), less);
    for (int i = 0; i < std::min(2, int(tried.size())); ++i) {
        Vec t = tried[i].second;
        if (const double q = two.refine(t, 10); q < best) best = q, pTwo = t;
    }
    if (!std::isfinite(best)) return out;
    QVector<Vec> cov;
    best = std::min(best, two.refine(pTwo, 2, &cov));
    out.chiTwo = best / dof;
    Vec r1, r2;
    one.residual(p, &r1), two.residual(pTwo, &r2);
    const auto f1 = two.factors(pTwo.constData()), f2 = two.factors(pTwo.constData() + ax + 5);
    double weight = 0, good = 0;
    for (const Line &l : one.lines) {   // which lines gain by it
        const double a = two.place(l, f1, pTwo[ax], pt.l1), b = two.place(l, f2, pTwo[ax], pt.l1);
        double u = 0, v = 0;
        for (int k = two.at(std::min(a, b) - w); k < std::min(N, two.at(std::max(a, b) + w)); ++k) u += r1[k] * r1[k], v += r2[k] * r2[k];
        if (l.I < 5 || std::abs(a - b) < 0.3 * w) continue;
        weight += l.I, ++out.tested;
        if (v < 0.9 * u - 1) good += l.I, ++out.lines;
    }
    const double share = pTwo[2 * ax + 6], s = std::sqrt(std::max(0.0, cov[2 * ax + 6][2 * ax + 6]) * std::max(1.0, out.chiTwo));
    // the first set stays the phase found (its cell is the one refined from the peaks), even when the second is the larger share
    const double len[3] = {m.cell.a, m.cell.b, m.cell.c}, minor = std::min(share, 1 - share);
    for (int i = 0; i < 3; ++i) {
        const int at = (ax == 1 ? 0 : ax == 2 ? (i == 2) : i);
        const auto sd = [&](int k) { return len[i] * std::sqrt(std::max(0.0, cov[k][k]) * std::max(1.0, out.chiTwo)); };
        out.main[i] = len[i] * f1[i], out.cell[i] = len[i] * f2[i], out.sMain[i] = sd(at), out.sCell[i] = sd(ax + 5 + at);
    }
    out.offset = pTwo[ax];
    out.share = share, out.sShare = std::hypot(s, 0.12 * share * (1 - share) / 0.25 * 0.5 + 0.01);
    out.strongest = s > 0 ? minor / s : 0;
    const bool gains = qOne - best > 80 * std::max(1.0, out.chiTwo) && best < 0.92 * qOne && out.tested >= 2 && out.lines >= 2 && good > 0.6 * weight && minor > 0.02 && out.strongest > 4;
    // beside other phases the second set may take up what is left of their lines: only clear evidence counts there
    const bool clean = blank.isEmpty() || (out.lines >= 4 && good > 0.8 * weight && out.chiTwo < 3 && best < 0.6 * qOne && minor > 0.05 && s < 0.12);
    if (gains && clean) out.state = s < 0.12 && out.tested >= 3 && best < 0.82 * qOne ? SecondCell::Found : SecondCell::Suspected;
    return out;
}

}  // namespace xrd
