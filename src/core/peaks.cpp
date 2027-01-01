#include "core/peaks.h"

#include <QHash>
#include <QPair>
#include <algorithm>
#include <array>

namespace xrd {
namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kDeg = kPi / 180.0;
double sqr(double x) { return x * x; }

// least squares for a small model (Levenberg–Marquardt with numerical derivatives)
template <int N, typename F>
bool fitLm(const QVector<double> &x, const QVector<double> &y, const QVector<double> &w, std::array<double, N> &p, F model,
           const std::array<double, N> &lo, const std::array<double, N> &hi, std::array<double, N> *se = nullptr) {
    double lambda = 1e-3;
    auto cost = [&](const std::array<double, N> &q) {
        double c = 0;
        for (int i = 0; i < x.size(); ++i) c += w[i] * sqr(y[i] - model(x[i], q));
        return c;
    };
    double c0 = cost(p);
    std::array<std::array<double, N>, N> A{};
    for (int it = 0; it < 100; ++it) {
        std::array<double, N> g{};
        for (auto &r : A) r.fill(0);
        QVector<std::array<double, N>> J(x.size());
        for (int k = 0; k < N; ++k) {
            const double h = std::max(1e-6, std::abs(p[k]) * 1e-6);
            auto q = p;
            q[k] += h;
            for (int i = 0; i < x.size(); ++i) J[i][k] = (model(x[i], q) - model(x[i], p)) / h;
        }
        for (int i = 0; i < x.size(); ++i) {
            const double r = y[i] - model(x[i], p);
            for (int a = 0; a < N; ++a) {
                g[a] += w[i] * J[i][a] * r;
                for (int b = 0; b < N; ++b) A[a][b] += w[i] * J[i][a] * J[i][b];
            }
        }
        bool improved = false;
        for (int tries = 0; tries < 10 && !improved; ++tries) {
            // solve (A + λ diag A) δ = g by Gaussian elimination
            std::array<std::array<double, N + 1>, N> M{};
            for (int a = 0; a < N; ++a) {
                for (int b = 0; b < N; ++b) M[a][b] = A[a][b] + (a == b ? lambda * std::max(A[a][a], 1e-12) : 0);
                M[a][N] = g[a];
            }
            bool singular = false;
            for (int c = 0; c < N && !singular; ++c) {
                int piv = c;
                for (int r = c + 1; r < N; ++r) if (std::abs(M[r][c]) > std::abs(M[piv][c])) piv = r;
                if (std::abs(M[piv][c]) < 1e-300) { singular = true; break; }
                std::swap(M[c], M[piv]);
                for (int r = 0; r < N; ++r) {
                    if (r == c) continue;
                    const double f = M[r][c] / M[c][c];
                    for (int k = c; k <= N; ++k) M[r][k] -= f * M[c][k];
                }
            }
            if (singular) { lambda *= 10; continue; }
            auto q = p;
            for (int a = 0; a < N; ++a) q[a] = std::clamp(p[a] + M[a][N] / M[a][a], lo[a], hi[a]);
            const double c1 = cost(q);
            if (c1 < c0) {
                const bool small = c0 - c1 < 1e-9 * c0;
                p = q, c0 = c1, lambda = std::max(lambda / 10, 1e-12), improved = true;
                if (small) it = 1000;
            } else lambda *= 10;
        }
        if (!improved) break;
    }
    if (se) {   // standard errors from the curvature, scaled by the reduced χ²
        const int dof = std::max(1, int(x.size()) - N);
        const double s2 = c0 / dof;
        std::array<std::array<double, 2 * N>, N> M{};
        for (int a = 0; a < N; ++a) {
            for (int b = 0; b < N; ++b) M[a][b] = A[a][b];
            M[a][N + a] = 1;
        }
        for (int c = 0; c < N; ++c) {
            int piv = c;
            for (int r = c + 1; r < N; ++r) if (std::abs(M[r][c]) > std::abs(M[piv][c])) piv = r;
            if (std::abs(M[piv][c]) < 1e-300) { se->fill(NAN); return true; }
            std::swap(M[c], M[piv]);
            const double d = M[c][c];
            for (auto &v : M[c]) v /= d;
            for (int r = 0; r < N; ++r) {
                if (r == c) continue;
                const double f = M[r][c];
                for (int k = 0; k < 2 * N; ++k) M[r][k] -= f * M[c][k];
            }
        }
        for (int a = 0; a < N; ++a) (*se)[a] = std::sqrt(std::max(0.0, M[a][N + a] * s2));
    }
    return std::isfinite(c0);
}
}  // namespace

double pseudoVoigt(double x, double x0, double fwhm, double eta) {
    const double t = (x - x0) / (fwhm / 2);
    return eta / (1 + t * t) + (1 - eta) * std::exp(-std::log(2.0) * t * t);
}

double dSpacing(double tth, double lambda) { return lambda / (2 * std::sin(tth / 2 * kDeg)); }

double twoTheta(double d, double lambda) {
    const double s = lambda / (2 * d);
    return s > 0 && s < 1 ? 2 * std::asin(s) / kDeg : NAN;
}

double kAlpha2Position(double tth1, double l1, double l2) {
    const double s = l2 / l1 * std::sin(tth1 / 2 * kDeg);
    return s < 1 ? 2 * std::asin(s) / kDeg : NAN;
}

// SNIP (Ryan et al. 1988; Morháč et al. 1997) on the LLS-transformed counts: clips peaks narrower than the window
QVector<double> snipBackground(const QVector<double> &y, int m) {
    const int n = y.size();
    QVector<double> v(n), t(n);
    for (int i = 0; i < n; ++i) v[i] = std::log(std::log(std::sqrt(std::max(y[i], 0.0) + 1) + 1) + 1);
    m = std::min(m, n / 2);   // a window wider than the scan clips nothing more
    for (int p = 1; p <= m; ++p) {
        for (int i = 0; i < n; ++i) {
            if (i - p < 0 || i + p >= n) { t[i] = v[i]; continue; }
            t[i] = std::min(v[i], (v[i - p] + v[i + p]) / 2);
        }
        std::swap(v, t);
    }
    for (int i = 0; i < n; ++i) v[i] = sqr(std::exp(std::exp(v[i]) - 1) - 1) - 1;
    return v;
}

// How large the scatter is compared with sqrt(value): 1 for raw counts. From second differences of the points near the
// background, at three distances, the largest: smoothed data scatter less between neighbours than they really do.
static double noiseFactor(const QVector<double> &y, const QVector<double> &bg) {
    const int n = y.size();
    bool whole = true;   // raw counts are whole numbers: their noise is known
    for (int i = 0; i < n && whole; ++i) whole = std::abs(y[i] - std::round(y[i])) < 1e-6;
    double best = 0;
    for (int lag = 1; lag <= 3; ++lag) {
        QVector<double> r;
        for (int i = lag; i + lag < n; ++i) {
            const double v = y[i - lag] + 4 * y[i] + y[i + lag];
            if (!(v > 0) || y[i] > 1.3 * std::max(bg[i], 0.0) + 1e-12) continue;   // on a peak the shape itself bends
            r << std::abs(y[i - lag] - 2 * y[i] + y[i + lag]) / std::sqrt(v);
        }
        if (r.size() < 50) continue;
        std::nth_element(r.begin(), r.begin() + r.size() / 2, r.end());
        best = std::max(best, 1.4826 * r[r.size() / 2]);
    }
    return whole || !(best > 1e-6) || (best > 0.75 && best < 1.35) ? 1.0 : best;
}

Pattern analyse(const Scan &scan, const PeakOptions &o) {
    Pattern pt;
    pt.minSnr = o.minSnr;
    pt.scan = scan;
    if (scan.slit == Scan::SlitVariable) pt.scan.toFixedSlit();   // before any intensity is compared
    pt.l1 = scan.lambda1 > 0.1 ? scan.lambda1 : 1.540598;
    pt.l2 = scan.lambda2 > 0.1 ? scan.lambda2 : std::abs(pt.l1 - 1.540598) < 1e-3 ? 1.544426 : NAN;
    pt.ratio = std::isfinite(scan.ratio) ? scan.ratio : 0.5;
    const QVector<double> &x = scan.tth, &y = pt.scan.counts;
    const int n = x.size();
    const double step = std::abs(scan.step());
    if (n < 20 || !(step > 0)) {
        pt.notes << QStringLiteral("too few points for an analysis");
        return pt;
    }
    // window widths in points, in double and bounded by the scan before any int conversion (no overflow)
    auto points = [&](double deg) { return std::min(double(n / 2), std::round(deg / step)); };
    if (double(n) * points(4 * o.bgWindow) > 2e9) {
        pt.notes << QStringLiteral("step too fine for this range (%1 points): rebin the scan").arg(n);
        return pt;
    }
    pt.bg = snipBackground(y, std::max(2, int(points(o.bgWindow / 2))));
    // counting noise: sqrt(counts) when the file holds counts. Scaled values (a refinement's export, normalised data, cps)
    // have the same form with another factor, taken from the scatter in the data
    {
        QVector<double> raw = pt.bg;   // the counts as measured tell the noise
        if (pt.scan.converted()) for (int i = 0; i < n; ++i) raw[i] *= Scan::slitFactor(x[i]);
        pt.noise = noiseFactor(pt.scan.converted() ? pt.scan.measured : y, raw);
    }
    auto sigma = [&](int i) { const double f2 = pt.noise2(x[i]); return std::sqrt(f2 * std::max(y[i], f2)); };
    QVector<double> net(n);
    for (int i = 0; i < n; ++i) net[i] = y[i] - pt.bg[i];
    // search: local maxima of the 5-point smoothed net signal that stand minSnr σ above the background
    QVector<double> sm(n, 0);
    for (int i = 2; i + 2 < n; ++i) sm[i] = (net[i - 2] + 2 * net[i - 1] + 3 * net[i] + 2 * net[i + 1] + net[i + 2]) / 9;
    // a candidate is the highest smoothed point within ±0.15° (at least 3 steps) and stands minSnr σ above both the
    // background and the lowest point within ±1° (so a noise wiggle on a peak's flank is not a peak)
    const int w = std::max(3, int(points(0.15))), W = std::max(w + 1, int(points(1.0)));
    QVector<int> cand;
    for (int i = 3; i + 3 < n; ++i) {
        if (sm[i] <= o.minSnr * sigma(i)) continue;
        bool top = true;
        for (int k = std::max(0, i - w); k <= std::min(n - 1, i + w) && top; ++k) top = sm[k] < sm[i] || (sm[k] == sm[i] && k >= i);
        if (!top) continue;
        double lowL = sm[i], lowR = sm[i];
        for (int k = std::max(0, i - W); k < i; ++k) lowL = std::min(lowL, sm[k]);
        for (int k = i + 1; k <= std::min(n - 1, i + W); ++k) lowR = std::min(lowR, sm[k]);
        if (sm[i] - std::max(lowL, lowR) > o.minSnr * sigma(i) || sm[i] - std::min(lowL, lowR) > 2 * o.minSnr * sigma(i)) cand << i;
    }
    // a Kα2 shoulder of a stronger peak is not a peak of its own: within half the parent's width (at most
    // 0.03°, at least 1.5 steps) of where its Kα2 falls; narrow peaks keep a narrow window
    auto halfWidth = [&](int j) {   // full width at half maximum of the smoothed peak, in degrees
        int l = j, r = j;
        while (l > 0 && sm[l] > sm[j] / 2) --l;
        while (r + 1 < n && sm[r] > sm[j] / 2) ++r;
        return std::abs(x[r] - x[l]);
    };
    QVector<int> keep, order = cand;   // strongest first: a shoulder is tested only against peaks already kept (no "Kα2 of a Kα2")
    std::sort(order.begin(), order.end(), [&](int a, int b) { return sm[a] > sm[b]; });
    for (int i : order) {
        bool shoulder = false;
        for (int j : keep)
            if (j != i && pt.ratio > 0 && std::isfinite(pt.l2) && sm[j] > sm[i] && std::abs(kAlpha2Position(x[j], pt.l1, pt.l2) - x[i]) < std::max(1.5 * step, std::min(0.03, 0.5 * halfWidth(j)))
                && sm[i] < 1.3 * pt.ratio * sm[j] + 3 * sigma(i))   // up to 1.3× the expected Kα2: the doublet's own
                shoulder = true;
        if (!shoulder) keep << i;
    }
    std::sort(keep.begin(), keep.end());
    for (int i : keep) {
        Peak p;
        p.tth = x[i];
        p.height = net[i];
        // width from the half-height crossings of the smoothed signal
        int a = i, b = i;
        while (a > 0 && sm[a] > sm[i] / 2) --a;
        while (b + 1 < n && sm[b] > sm[i] / 2) ++b;
        p.fwhm = std::max(2 * step, std::abs(x[b] - x[a]));
        // fit a pseudo-Voigt Kα1 + Kα2 doublet (shared width and shape, Kα2 at ratio × height) on net counts
        const double half = o.fitWindow * p.fwhm / 2;
        QVector<double> fx, fy, fw;
        for (int k = 0; k < n; ++k)
            if (std::abs(x[k] - p.tth) <= half) fx << x[k], fy << net[k], fw << 1 / sqr(sigma(k));
        // plus a local straight-line correction to the background (the tails must not absorb its error)
        const double x0 = p.tth;
        auto model = [&](double t, const std::array<double, 6> &q) {
            double v = q[1] * pseudoVoigt(t, q[0], q[2], q[3]) + q[4] + q[5] * (t - x0);
            if (std::isfinite(pt.l2)) v += pt.ratio * q[1] * pseudoVoigt(t, kAlpha2Position(q[0], pt.l1, pt.l2), q[2], q[3]);
            return v;
        };
        const double hmax = 10 * std::max(p.height, 1.0) + 10;
        std::array<double, 6> q{p.tth, std::max(p.height, 1.0), p.fwhm, 0.5, 0, 0}, se{};
        const std::array<double, 6> lo{p.tth - p.fwhm, 0, step / 2, 0, -hmax, -hmax}, hi{p.tth + p.fwhm, hmax, 10 * p.fwhm, 1, hmax, hmax};
        if (fx.size() >= 10 && fitLm<6>(fx, fy, fw, q, model, lo, hi, &se)) {
            p.tth = q[0], p.height = q[1], p.fwhm = q[2], p.eta = q[3], p.sigmaTth = se[0], p.fitted = true;
        }
        // integrated intensity of the Kα1 line: pseudo-Voigt area
        p.area = p.height * p.fwhm / 2 * (std::isfinite(p.eta) ? p.eta * kPi + (1 - p.eta) * std::sqrt(kPi / std::log(2.0)) : std::sqrt(kPi / std::log(2.0)));
        int j = 0;
        while (j + 1 < n && x[j] < p.tth) ++j;
        p.snr = p.height / sigma(j);
        p.d = dSpacing(p.tth, pt.l1);
        if (p.snr < o.minSnr) continue;
        if (p.fwhm > o.bgWindow) pt.broad << p;   // wider than the background window: amorphous part, not a reflection
        else pt.peaks << p;
    }
    auto merge = [](QVector<Peak> &v) {   // two searches that converged on one reflection: keep the stronger
        std::sort(v.begin(), v.end(), [](const Peak &a, const Peak &b) { return a.snr > b.snr; });
        QVector<Peak> out;
        for (const Peak &p : v) {
            bool dup = false;
            for (const Peak &q : out) dup |= std::abs(p.tth - q.tth) < 0.5 * std::max(p.fwhm, q.fwhm);
            if (!dup) out << p;
        }
        std::sort(out.begin(), out.end(), [](const Peak &a, const Peak &b) { return a.tth < b.tth; });
        v = out;
    };
    merge(pt.peaks);
    // two lines closer than the search window (a minor phase's line beside another's, two phases of nearly the same cell) come
    // out as one wide peak. A peak much wider than its strong neighbours is fitted again as two lines of their width and shape;
    // the two are kept when they describe it better than one line of free width and shape (as many parameters) and each stands
    // minSnr σ on its own. A broad line of small crystallites keeps its own shape: two narrow lines do not fit it better.
    {
        QVector<Peak> wide = pt.peaks;
        QVector<const Peak *> strong;
        for (const Peak &p : wide) if (p.fitted && p.snr >= 15 && std::isfinite(p.eta)) strong << &p;
        QVector<Peak> out;
        for (const Peak &p : wide) {
            QVector<const Peak *> near;
            for (const Peak *q : strong) if (q != &p) near << q;
            if (!p.fitted || p.snr < 2 * o.minSnr || near.size() < 4) { out << p; continue; }
            std::partial_sort(near.begin(), near.begin() + 4, near.end(), [&](const Peak *a, const Peak *b) { return std::abs(a->tth - p.tth) < std::abs(b->tth - p.tth); });
            double fw[4], et[4];
            for (int j = 0; j < 4; ++j) fw[j] = near[j]->fwhm, et[j] = near[j]->eta;
            std::sort(fw, fw + 4), std::sort(et, et + 4);
            const double f = 0.5 * (fw[1] + fw[2]), e = 0.5 * (et[1] + et[2]);
            if (!(p.fwhm > 1.6 * f)) { out << p; continue; }
            const double half = 0.5 * o.fitWindow * f + p.fwhm, x0 = p.tth;
            QVector<double> fx, fy, fwt;
            for (int k = 0; k < n; ++k)
                if (std::abs(x[k] - x0) <= half) fx << x[k], fy << net[k], fwt << 1 / sqr(sigma(k));
            if (fx.size() < 12) { out << p; continue; }
            const bool k2 = std::isfinite(pt.l2);
            auto line = [&](double t, double at, double h, double fwhm, double eta) {
                double v = h * pseudoVoigt(t, at, fwhm, eta);
                if (k2) v += pt.ratio * h * pseudoVoigt(t, kAlpha2Position(at, pt.l1, pt.l2), fwhm, eta);
                return v;
            };
            // the peaks already found nearby are taken off first, in both models: neither line of a split may be one of them again
            QVector<const Peak *> others;
            for (const Peak &q : wide)
                if (&q != &p && q.fitted && std::isfinite(q.eta) && std::abs(q.tth - x0) < half + 3 * q.fwhm) others << &q;
            for (int i = 0; i < fx.size(); ++i)
                for (const Peak *q : others) fy[i] -= line(fx[i], q->tth, q->height, q->fwhm, q->eta);
            auto one = [&](double t, const std::array<double, 6> &q) { return line(t, q[0], q[1], q[2], q[3]) + q[4] + q[5] * (t - x0); };
            auto two = [&](double t, const std::array<double, 6> &q) { return line(t, q[0], q[1], f, e) + line(t, q[2], q[3], f, e) + q[4] + q[5] * (t - x0); };
            auto chi2 = [&](auto model, const auto &q) { double c = 0; for (int i = 0; i < fx.size(); ++i) c += fwt[i] * sqr(fy[i] - model(fx[i], q)); return c; };
            const double hmax = 10 * std::max(p.height, 1.0) + 10;
            std::array<double, 6> q1{p.tth, p.height, p.fwhm, std::clamp(p.eta, 0.0, 1.0), 0, 0};
            fitLm<6>(fx, fy, fwt, q1, one, {x0 - p.fwhm, 0, step / 2, 0, -hmax, -hmax}, {x0 + p.fwhm, hmax, 10 * p.fwhm, 1, hmax, hmax});
            const double c1 = chi2(one, q1);
            double c2 = INFINITY;
            std::array<double, 6> best{};
            for (double sep : {0.5, 0.8, 1.2}) {   // starts: the two lines that far apart, in widths of one line
                std::array<double, 6> q{x0 - 0.5 * sep * f, 0.6 * p.height, x0 + 0.5 * sep * f, 0.6 * p.height, 0, 0};
                if (!fitLm<6>(fx, fy, fwt, q, two, {x0 - p.fwhm, 0, x0 - p.fwhm, 0, -hmax, -hmax}, {x0 + p.fwhm, hmax, x0 + p.fwhm, hmax, hmax, hmax})) continue;
                if (const double c = chi2(two, q); c < c2) c2 = c, best = q;
            }
            bool repeats = false;   // a line of the split on a peak already found
            for (const Peak &q : wide)   // every peak already found, also one whose own fit failed
                if (&q != &p) for (int j : {0, 2}) repeats |= std::abs(best[j] - q.tth) < 0.5 * std::max(f, q.fwhm > 0 ? q.fwhm : f);
            if (!(c2 < 0.8 * c1 && c1 - c2 > 25) || std::abs(best[2] - best[0]) < 0.5 * f || repeats) { out << p; continue; }
            QVector<Peak> parts;   // both lines must stand on their own, or the peak stays as it was
            for (int j : {0, 2}) {
                Peak s = p;
                s.tth = best[j], s.height = best[j + 1], s.fwhm = f, s.eta = e, s.sigmaTth = NAN;
                s.area = s.height * f / 2 * (e * kPi + (1 - e) * std::sqrt(kPi / std::log(2.0)));
                int i = 0;
                while (i + 1 < n && x[i] < s.tth) ++i;
                s.snr = s.height / sigma(i), s.d = dSpacing(s.tth, pt.l1);
                s.sigmaTth = 0.5 * f / std::max(s.snr, 1.0);   // the error of a fitted position: about width / (2 SNR)
                if (s.snr >= o.minSnr) parts << s;
            }
            if (parts.size() == 2) out << parts;
            else out << p;
        }
        std::sort(out.begin(), out.end(), [](const Peak &a, const Peak &b) { return a.tth < b.tth; });
        pt.peaks = out;
    }
    // weak peaks: their own width and shape are poorly defined (the fit drifts to a narrow Gaussian and the local background takes
    // the tails), which made their areas too small. Their area is fitted again with the width and shape of the five nearest strong
    // peaks (position, height and the local background free); width, shape and height as listed stay those of the free fit.
    {
        constexpr double kStrong = 15, kWeak = 10;
        QVector<const Peak *> strong;
        for (const Peak &p : pt.peaks) if (p.fitted && p.snr >= kStrong && std::isfinite(p.eta)) strong << &p;
        if (strong.size() >= 5)
            for (Peak &p : pt.peaks) {
                if (!p.fitted || p.snr >= kWeak) continue;
                QVector<const Peak *> near = strong;
                std::partial_sort(near.begin(), near.begin() + 5, near.end(), [&](const Peak *a, const Peak *b) { return std::abs(a->tth - p.tth) < std::abs(b->tth - p.tth); });
                double fw[5], et[5];
                for (int j = 0; j < 5; ++j) fw[j] = near[j]->fwhm, et[j] = near[j]->eta;
                std::sort(fw, fw + 5), std::sort(et, et + 5);
                const double f = fw[2], e = et[2], half = o.fitWindow * f / 2, x0 = p.tth;
                QVector<double> fx, fy, fwt;
                for (int k = 0; k < n; ++k)
                    if (std::abs(x[k] - x0) <= half) fx << x[k], fy << net[k], fwt << 1 / sqr(sigma(k));
                if (fx.size() < 8) continue;
                auto model = [&](double t, const std::array<double, 4> &q) {
                    double v = q[1] * pseudoVoigt(t, q[0], f, e) + q[2] + q[3] * (t - x0);
                    if (std::isfinite(pt.l2)) v += pt.ratio * q[1] * pseudoVoigt(t, kAlpha2Position(q[0], pt.l1, pt.l2), f, e);
                    return v;
                };
                const double hmax = 10 * std::max(p.height, 1.0) + 10;
                std::array<double, 4> q{x0, std::max(p.height, 1.0), 0, 0};
                const std::array<double, 4> lo{x0 - f / 2, 0, -hmax, -hmax}, hi{x0 + f / 2, hmax, hmax, hmax};
                if (fitLm<4>(fx, fy, fwt, q, model, lo, hi) && q[1] > 0)
                    p.area = q[1] * f / 2 * (e * kPi + (1 - e) * std::sqrt(kPi / std::log(2.0)));
            }
    }
    // amorphous humps wider than the background window: the background itself bulges above a much wider one
    {
        const QVector<double> wide = snipBackground(y, std::max(4, int(points(4 * o.bgWindow))));
        QVector<double> hump(n);
        for (int i = 0; i < n; ++i) hump[i] = pt.bg[i] - wide[i];
        const int Wh = std::max(3, int(points(o.bgWindow)));
        for (int i = Wh; i + Wh < n; ++i) {
            bool top = hump[i] > 0;
            for (int k = i - Wh; k <= i + Wh && top; ++k) top = hump[k] < hump[i] || (hump[k] == hump[i] && k >= i);
            // a hump must stand out of the counting noise summed over its width, not per point
            if (!top || hump[i] < o.minSnr * sigma(i) / std::sqrt(double(Wh))) continue;
            int a = i, b = i;
            while (a > 0 && hump[a] > hump[i] / 2) --a;
            while (b + 1 < n && hump[b] > hump[i] / 2) ++b;
            Peak p;
            p.tth = x[i], p.height = hump[i], p.fwhm = std::abs(x[b] - x[a]), p.snr = hump[i] / sigma(i) * std::sqrt(double(Wh));
            p.d = dSpacing(p.tth, pt.l1);
            // the tails of crowded peaks also lift the narrow background: a hump must not be mostly under peaks
            // (in a crowded region the narrow background never comes down between the lines: peaks within the hump's
            // width that together stand far above it explain it)
            double under = 0, area = 0;
            for (const Peak &q : pt.peaks)
                if (std::abs(q.tth - p.tth) < p.fwhm / 2) under += 3 * q.fwhm, area += q.height * q.fwhm;
            if (p.fwhm > o.bgWindow && p.fwhm < 15 && under < 0.3 * p.fwhm && area < 0.5 * p.height * p.fwhm) pt.broad << p;   // wider than 15°: the background's own shape
        }
    }
    merge(pt.broad);
    if (!(scan.lambda1 > 0.1)) pt.notes << QStringLiteral("Cu Kα assumed (the file gives no wavelength)");
    if (scan.countsPerSecond) pt.notes << QStringLiteral("counts per second in the file: the counting noise is estimated");
    return pt;
}

QVector<Basal> basalSeries(const Pattern &pt, double dMin, int minOrders) {
    QVector<Basal> out;
    const auto &P = pt.peaks;
    const double lam = pt.l1;
    for (int i = 0; i < P.size(); ++i) {
        if (!(P[i].d >= dMin)) continue;
        for (int l0 = 1; l0 <= 2; ++l0) {   // the peak may be 001 or 002 of a longer spacing
            const double d0 = P[i].d * l0;
            Basal b;
            QHash<int, QPair<int, double>> claim;   // peak -> (order, distance): each peak belongs to its closest order only
            for (int l = 1; l <= 20; ++l) {
                const double t = twoTheta(d0 / l, lam);
                if (!std::isfinite(t)) break;
                int best = -1;
                for (int k = 0; k < P.size(); ++k) {   // 0.15° plus 3 % in d (a mixed-layer series drifts)
                    const double tol = 0.15 + 2 * std::tan(t / 2 * 3.14159265358979 / 180) * 0.03 * 180 / 3.14159265358979;
                    if (std::abs(P[k].tth - t) <= tol && (best < 0 || std::abs(P[k].tth - t) < std::abs(P[best].tth - t))) best = k;
                }
                if (best < 0) continue;
                const double dist = std::abs(P[best].tth - t);
                if (!claim.contains(best) || dist < claim[best].second) claim[best] = {l, dist};
            }
            for (int l = 1; l <= 20; ++l)
                for (auto it = claim.cbegin(); it != claim.cend(); ++it)
                    if (it->first == l) b.orders << l, b.peaks << it.key();
            if (b.orders.size() < minOrders || !b.orders.contains(l0)) continue;
            // weighted mean of l × d; σ(d) from σ(2θ): dd = d cot θ dθ
            double sw = 0, swx = 0;
            QVector<double> x, s;
            for (int k = 0; k < b.orders.size(); ++k) {
                const Peak &p = P[b.peaks[k]];
                const double th = p.tth / 2 * 3.14159265358979 / 180;
                const double st = std::max(std::isfinite(p.sigmaTth) ? p.sigmaTth : 0.01, 0.005) / 2 * 3.14159265358979 / 180;
                const double sd = b.orders[k] * p.d * st / std::tan(th);
                x << b.orders[k] * p.d, s << sd;
                sw += 1 / (sd * sd), swx += x.last() / (sd * sd);
            }
            b.d001 = swx / sw;
            double chi = 0, m = 0, v = 0;
            for (int k = 0; k < x.size(); ++k) chi += std::pow((x[k] - b.d001) / s[k], 2), m += x[k];
            m /= x.size();
            for (double y : x) v += (y - m) * (y - m);
            b.chi2 = chi / std::max(1, int(x.size()) - 1);
            b.cv = 100 * std::sqrt(v / std::max(1, int(x.size()) - 1)) / m;
            b.sigma = std::sqrt(1 / sw) * std::max(1.0, std::sqrt(b.chi2));
            // rational: the spread fits the errors (reduced χ² below 1 + 3.3 √(2/ν): about its 99 % point for ν = 2-5, where the exact 99.9 %
            // point is 6.9, 5.4, 4.6, 4.1), with a 0.002 Å floor per order
            const int nu = std::max(1, int(x.size()) - 1);
            bool small = true;
            for (int k = 0; k < x.size(); ++k) small = small && std::abs(x[k] - b.d001) < 3 * std::hypot(s[k], 0.002 * b.orders[k]);
            b.rational = small || b.chi2 < 1 + 3.3 * std::sqrt(2.0 / nu);
            b.ok = true;
            bool dup = false;   // the same series found from another of its peaks
            for (const Basal &o : out) dup |= std::abs(o.d001 - b.d001) < 0.02 * b.d001;
            if (!dup) out << b;
        }
    }
    std::sort(out.begin(), out.end(), [](const Basal &a, const Basal &b) { return a.orders.size() > b.orders.size(); });
    return out;
}

double sampleBreadth(const Peak &p, double instFwhm) {
    // integral breadth of the pseudo-Voigt (area / height), instrument part removed by the same rule as the shape
    if (!(p.fwhm > 0)) return NAN;
    const double eta = std::isfinite(p.eta) ? p.eta : 0.5;
    auto breadth = [&](double fwhm) { return fwhm / 2 * (eta * kPi + (1 - eta) * std::sqrt(kPi / std::log(2.0))); };
    const double beta = breadth(p.fwhm);
    if (!(std::isfinite(instFwhm) && instFwhm > 0)) return beta;
    const double bi = breadth(instFwhm);
    if (beta <= bi * 1.05) return NAN;
    // Lorentzian parts subtract linearly, Gaussian parts in quadrature: interpolate by η
    return eta * (beta - bi) + (1 - eta) * std::sqrt(beta * beta - bi * bi);
}

Size scherrer(const Peak &p, double lambda, double instFwhm, double K) {
    Size s;
    if (!(p.fwhm > 0) || !std::isfinite(p.tth)) {
        s.why = QStringLiteral("no width");
        return s;
    }
    const double beta = sampleBreadth(p, instFwhm);
    if (!std::isfinite(beta)) {
        s.why = QStringLiteral("the peak is no wider than the instrument's own width: size too large to measure");
        return s;
    }
    if (std::isfinite(instFwhm) && instFwhm > 0) s.lowerLimit = false;
    else s.why = QStringLiteral("instrument width unknown: the size is a lower limit");
    s.nm = K * lambda / (beta * kDeg * std::cos(p.tth / 2 * kDeg)) / 10;
    return s;
}

}  // namespace xrd
