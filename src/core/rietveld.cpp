// Rietveld refinement (docs/rietveld.md). Written for LibreXRD; no code taken from other programs.
#include "core/rietveld.h"

#include "core/amount.h"

#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <algorithm>
#include <atomic>
#include <exception>
#include <functional>
#include <mutex>
#include <system_error>
#include <numeric>
#include <tuple>
#include <cmath>
#include <cstdio>
#include <thread>
#include <vector>

namespace xrd {

void runParallel(int n, const std::function<void()> &work, int failAfter) {
    std::exception_ptr err;
    std::mutex m;
    auto guarded = [&] {
        try { work(); } catch (...) { std::lock_guard<std::mutex> l(m); if (!err) err = std::current_exception(); }
    };
    std::vector<std::thread> pool;
    try {
        pool.reserve(std::max(n - 1, 0));
        for (int t = 1; t < n; ++t) {
            if (failAfter >= 0 && int(pool.size()) >= failAfter) throw std::system_error(std::make_error_code(std::errc::resource_unavailable_try_again));
            pool.emplace_back(guarded);
        }
    } catch (const std::system_error &) {   // no more threads: those started and this one share the rest
    } catch (const std::bad_alloc &) {
    }
    guarded();
    for (auto &t : pool) t.join();
    if (err) std::rethrow_exception(err);
}

namespace {
constexpr double kPi = 3.14159265358979323846, kDeg = kPi / 180;

// area of the unit pseudo-Voigt (width 1) cut at ±r with the cosine taper over 0.7 r .. r (the asymmetry term is odd in dx and
// leaves it unchanged): the profile is divided by it, so that a Lorentzian line (long tails cut) keeps its whole intensity as
// a Gaussian one does. The Gaussian part is complete at r ≥ 6 (e^-48 beyond 0.7 r); the Lorentzian part: atan up to 0.7 r,
// Simpson over the taper.
double taperedArea(double eta, double r) {
    if (!(eta > 0)) return 1;
    auto lor = [](double u) { return 2 / (kPi * (1 + 4 * u * u)); };
    const double a = 0.7 * r, b = r;
    const int n = 16;
    double t = 0;
    for (int i = 0; i <= n; ++i) {
        const double u = a + (b - a) * i / n, ur = u / r;
        const double f = lor(u) * 0.5 * (1 + std::cos(kPi * (ur - 0.7) / 0.3));
        t += f * (i == 0 || i == n ? 1 : i % 2 ? 4 : 2);
    }
    t *= (b - a) / (3 * n);
    const double L = 2 / kPi * std::atan(2 * a) + 2 * t;
    return eta * L + (1 - eta);
}

using Vec = std::vector<double>;
using Mat = std::vector<Vec>;

// solve A x = b (Gaussian elimination, partial pivoting); false when singular
bool solveLinear(Mat a, Vec b, Vec *x) {
    const int n = int(b.size());
    for (int c = 0; c < n; ++c) {
        int p = c;
        for (int r = c + 1; r < n; ++r) if (std::abs(a[r][c]) > std::abs(a[p][c])) p = r;
        if (!(std::abs(a[p][c]) > 1e-300)) return false;
        std::swap(a[p], a[c]), std::swap(b[p], b[c]);
        for (int r = c + 1; r < n; ++r) {
            const double f = a[r][c] / a[c][c];
            if (f == 0) continue;
            for (int k = c; k < n; ++k) a[r][k] -= f * a[c][k];
            b[r] -= f * b[c];
        }
    }
    x->assign(n, 0);
    for (int r = n - 1; r >= 0; --r) {
        double s = b[r];
        for (int k = r + 1; k < n; ++k) s -= a[r][k] * (*x)[k];
        (*x)[r] = s / a[r][r];
    }
    return std::all_of(x->begin(), x->end(), [](double v) { return std::isfinite(v); });
}

bool invert(const Mat &a, Mat *inv) {
    const int n = int(a.size());
    inv->assign(n, Vec(n, 0));
    for (int j = 0; j < n; ++j) {
        Vec e(n, 0), x;
        e[j] = 1;
        if (!solveLinear(a, e, &x)) return false;
        for (int i = 0; i < n; ++i) (*inv)[i][j] = x[i];
    }
    return true;
}

// lengths positive, angles in (0, 180) and a positive-definite metric (a real cell)
bool validMetric(const double c[6]) {
    if (!(c[0] > 0 && c[1] > 0 && c[2] > 0)) return false;
    for (int j = 3; j < 6; ++j) if (!(c[j] > 0 && c[j] < 180)) return false;
    const double ca = std::cos(c[3] * kDeg), cb = std::cos(c[4] * kDeg), cg = std::cos(c[5] * kDeg);
    return 1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg > 1e-6;
}

double cellVolume(const double c[6]) {
    const double ca = std::cos(c[3] * kDeg), cb = std::cos(c[4] * kDeg), cg = std::cos(c[5] * kDeg);
    return c[0] * c[1] * c[2] * std::sqrt(std::max(1e-12, 1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg));
}

// reciprocal metric (G*) of a cell
std::array<double, 6> reciprocal(const double c[6]) {   // g11 g22 g33 g12 g13 g23
    const double ca = std::cos(c[3] * kDeg), cb = std::cos(c[4] * kDeg), cg = std::cos(c[5] * kDeg);
    const double g[3][3] = {{c[0] * c[0], c[0] * c[1] * cg, c[0] * c[2] * cb}, {c[0] * c[1] * cg, c[1] * c[1], c[1] * c[2] * ca}, {c[0] * c[2] * cb, c[1] * c[2] * ca, c[2] * c[2]}};
    const double det = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1]) - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0]) + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]);
    return {(g[1][1] * g[2][2] - g[1][2] * g[2][1]) / det, (g[0][0] * g[2][2] - g[0][2] * g[2][0]) / det, (g[0][0] * g[1][1] - g[0][1] * g[1][0]) / det,
            (g[0][2] * g[2][1] - g[0][1] * g[2][2]) / det, (g[0][1] * g[1][2] - g[0][2] * g[1][1]) / det, (g[0][2] * g[1][0] - g[0][0] * g[1][2]) / det};
}

enum Kind { Scale, Cell, SizeY, March, Zero, Disp, PU, PV, PW, PX, PAsym, Bg };
struct Par { Kind kind; int phase = -1, index = 0; QString name; double v = 0, lo = 0, hi = 0, typ = 1; bool on = false; };

struct PhaseModel {
    Phase ph;
    StructureTerms terms;                   // reflections by symmetry orbit; |F|² recalculated when the cell changes
    mutable double fCell[6] = {NAN, NAN, NAN, NAN, NAN, NAN};
    mutable std::vector<double> f2;         // m|F|² per group at fCell
    // m|F|² at cell c: the cached one, or recalculated into the cache; with scratch (evaluations running in parallel) the cache
    // is only read and a new cell's values go into *scratch
    const std::vector<double> &structureAt(const double c[6], const std::array<double, 6> &g, std::vector<double> *scratch = nullptr) const {
        if (std::equal(c, c + 6, fCell)) return f2;
        std::vector<double> &out = scratch ? *scratch : f2;
        out.resize(terms.groups.size());
        for (int i = 0; i < terms.groups.size(); ++i) {
            const auto &L = terms.groups[i];
            const double qq = g[0] * L.h * L.h + g[1] * L.k * L.k + g[2] * L.l * L.l + 2 * (g[3] * L.h * L.k + g[4] * L.h * L.l + g[5] * L.k * L.l);
            out[i] = terms.f2(i, std::sqrt(std::max(qq, 0.0)) / 2);
        }
        if (!scratch) std::copy(c, c + 6, fCell);
        return out;
    }
    int ci[6] = {-1, -1, -1, -1, -1, -1};   // parameter of each free cell value, -1: fixed or tied
    int tie[6] = {0, 1, 2, 3, 4, 5};        // the cell value each one copies
    int scale = -1, y = -1, march = -1;
    std::array<double, 3> axis{0, 0, 1};
    double mass = NAN;
    bool disp = false;
};

struct Model {
    std::vector<PhaseModel> ph;
    std::vector<Par> par;
    Vec x;   // 2θ
    double l1 = 1.540598, l2 = 1.544426, ratio = 0.5, c2m = 1, xlo = 0, xhi = 1;
    int zero = -1, disp = -1, U = -1, V = -1, W = -1, X = -1, P = -1, bg0 = -1, nbg = 0;
    Mat cheb;   // background basis per term

    void cellOf(int p, const Vec &v, double c[6]) const {
        const Phase &q = ph[p].ph;
        double base[6] = {q.a, q.b, q.c, q.alpha, q.beta, q.gamma};
        for (int j = 0; j < 6; ++j) if (ph[p].ci[j] >= 0) base[j] = v[ph[p].ci[j]];
        for (int j = 0; j < 6; ++j) c[j] = base[ph[p].tie[j]];
    }
    double lp(double th) const {
        const double c2 = std::cos(2 * th);
        return (1 + c2 * c2 * c2m) / (std::sin(th) * std::sin(th) * std::cos(th) * (1 + c2m));
    }
    // per phase the pattern for S = 1 (unit), and the total with background
    // false (and NaN everywhere) when a cell is not a real one
    // parallel: called from several threads at once (the structure cache is then only read)
    bool eval(const Vec &v, Vec *total, Mat *unit, bool parallel = false) const {
        const int n = int(x.size());
        Mat u(ph.size(), Vec(n, 0));
        for (size_t p = 0; p < ph.size(); ++p) {
            double c[6];
            cellOf(int(p), v, c);
            if (!validMetric(c)) {
                if (total) total->assign(n, NAN);
                if (unit) unit->assign(ph.size(), Vec(n, NAN));
                return false;
            }
        }
        for (size_t p = 0; p < ph.size(); ++p) {
            const PhaseModel &m = ph[p];
            double c[6];
            cellOf(int(p), v, c);
            const auto g = reciprocal(c);
            std::vector<double> scratch;
            const std::vector<double> &f2 = m.structureAt(c, g, parallel ? &scratch : nullptr);
            const double v2 = std::pow(cellVolume(c), 2);
            const double Y = m.y >= 0 ? v[m.y] : 0, r = m.march >= 0 ? v[m.march] : 1;
            Phase tex = m.ph;
            if (m.march >= 0) tex.a = c[0], tex.b = c[1], tex.c = c[2], tex.alpha = c[3], tex.beta = c[4], tex.gamma = c[5];
            for (int li = 0; li < m.terms.groups.size(); ++li) {
                const auto &L = m.terms.groups[li];
                const double qq = g[0] * L.h * L.h + g[1] * L.k * L.k + g[2] * L.l * L.l + 2 * (g[3] * L.h * L.k + g[4] * L.h * L.l + g[5] * L.k * L.l);
                const double d = 1 / std::sqrt(qq);
                const double T = m.march >= 0 && std::abs(r - 1) > 1e-9 ? marchDollase(tex, Reflection{L.h, L.k, L.l, 1, d, 0, 0}, m.axis, r) : 1;
                for (int a = 0; a < 2; ++a) {
                    const double lam = a ? l2 : l1, w = a ? ratio : 1;
                    if (!(w > 0) || !(lam > 0)) continue;
                    const double s = lam / (2 * d);
                    if (s >= 1) continue;
                    const double th = std::asin(s), t = std::tan(th);
                    const double pos = 2 * th / kDeg + v[zero] + v[disp] * std::cos(th);
                    const double hg2 = std::max(v[U] * t * t + v[V] * t + v[W], 1e-6), hg = std::sqrt(hg2);
                    const double hl = std::max(v[X] * t + Y / std::cos(th), 0.0);
                    const double H = std::pow(std::pow(hg, 5) + 2.69269 * std::pow(hg, 4) * hl + 2.42843 * std::pow(hg, 3) * hl * hl + 4.47163 * hg2 * std::pow(hl, 3) + 0.07842 * hg * std::pow(hl, 4) + std::pow(hl, 5), 0.2);
                    const double q = hl / H, eta = std::clamp(1.36603 * q - 0.47719 * q * q + 0.11116 * q * q * q, 0.0, 1.0);
                    const double reach = H * (6 + 40 * eta);
                    const double I = w * f2[li] / v2 * lp(th) * T / taperedArea(eta, 6 + 40 * eta);
                    if (pos + reach < xlo || pos - reach > xhi) continue;
                    const int i0 = int(std::lower_bound(x.begin(), x.end(), pos - reach) - x.begin());
                    const double cg = 2 * std::sqrt(std::log(2) / kPi) / H, kg = 4 * std::log(2) / (H * H), cl = 2 / (kPi * H), kl = 4 / (H * H);
                    const double pa = v[P] / t;
                    for (int i = i0; i < n && x[i] <= pos + reach; ++i) {
                        const double dx = x[i] - pos;
                        // exp(-z) is exactly 0 in double for z > 745.2: skipped there (most of a broad line's Lorentzian tail), same result
                        const double z = kg * dx * dx;
                        double f = eta * cl / (1 + kl * dx * dx) + (1 - eta) * cg * (z < 746 ? std::exp(-z) : 0.0);
                        if (pa != 0) f *= std::clamp(1 - pa * (dx > 0 ? 1 : dx < 0 ? -1 : 0) * dx * dx, 0.0, 2.0);
                        const double ur = std::abs(dx) / reach;   // tails taken smoothly to 0 at the reach: no step in χ² when H changes
                        if (ur > 0.7) f *= 0.5 * (1 + std::cos(kPi * (ur - 0.7) / 0.3));
                        u[p][i] += I * f;
                    }
                }
            }
        }
        if (total) {
            total->assign(n, 0);
            for (int i = 0; i < n; ++i) {
                double s = 0;
                for (int j = 0; j < nbg; ++j) s += v[bg0 + j] * cheb[j][i];
                for (size_t p = 0; p < ph.size(); ++p) s += v[ph[p].scale] * u[p][i];
                (*total)[i] = s;
            }
        }
        if (unit) *unit = std::move(u);
        return true;
    }
};

// converged: the Gauss-Newton step from the end would lower χ² by at most t = max(kSettle, 0.1 χ²/(N − P)). The weights are
// 1/σ², so χ² rises by χ²/(N − P) for a parameter one (scaled) ESD off: t means every parameter within about 0.3 of its
// scaled ESD of the minimum; kSettle (√0.05: 0.2 ESD) is the floor for a perfect fit. On a real scan with many points the
// fit then often crawls along a long valley (correlated widths, cells of minor phases), χ² falling by a hair each iteration
// while the undamped step predicts more but is never accepted: it counts as settled too when the last three iterations
// together lowered χ² by less than t (forty more would not gain one scaled ESD's worth), or when no step lowers χ² at all and
// the predicted drop is below 10 t (within about one scaled ESD). A floor of 1e-9 χ² allows for rounding in the
// finite-difference derivatives. The two relative tests apply only after three iterations, so that a fit far from its minimum
// (a large χ² with a small gradient, e.g. lines not yet overlapping) does not stop at once.
constexpr double kSettle = 0.05;
struct Fit {
    bool converged = false, singular = false;
    bool exhausted = false;         // the last iteration found no step that lowers χ² (14 tries)
    bool nothing = false;           // no parameter changes the calculated pattern: nothing was refined (not "converged")
    int solveFailures = 0;          // damped normal equations that could not be solved
    double chi2 = NAN, predicted = NAN;   // predicted: the χ² drop of the full step from the end
    std::vector<double> history;          // χ² at the start of each iteration
    int iterations = 0;
    std::vector<int> active, dependent;   // dependent: parameters (indices into par) in a linear dependence, when singular
    Mat cov;
};

// A = L D Lᵀ with symmetric pivoting on the normalised matrix; pivots below tol mark a column as dependent on the earlier ones.
// Returns the dependent columns, and for each the columns it depends on (|coefficient| > 0.05) in *with.
std::vector<int> dependentColumns(const Mat &an, std::vector<std::vector<int>> *with) {
    const int k = int(an.size());
    std::vector<int> indep, dep;
    for (int j = 0; j < k; ++j) {
        // residual of column j after projecting on the independent ones: an_jj − a_Sj ᵀ A_SS⁻¹ a_Sj
        const int s = int(indep.size());
        Mat ass(s, Vec(s));
        Vec asj(s), coef;
        for (int a = 0; a < s; ++a) { asj[a] = an[indep[a]][j]; for (int b = 0; b < s; ++b) ass[a][b] = an[indep[a]][indep[b]]; }
        double res = an[j][j];
        if (s && solveLinear(ass, asj, &coef)) for (int a = 0; a < s; ++a) res -= asj[a] * coef[a];
        if (res > 1e-10 * std::max(an[j][j], 1e-300)) { indep.push_back(j); continue; }
        dep.push_back(j);
        std::vector<int> w{j};
        for (int a = 0; a < int(coef.size()); ++a) if (std::abs(coef[a]) > 0.05) w.push_back(indep[a]);
        with->push_back(w);
    }
    return dep;
}

double chiSquare(const Vec &y, const Vec &w, const Vec &c) {
    double s = 0;
    for (size_t i = 0; i < y.size(); ++i) s += w[i] * (y[i] - c[i]) * (y[i] - c[i]);
    return s;
}

// normal matrix and gradient at v
void normal(const Model &m, const Vec &v, const Vec &y, const Vec &w, const std::vector<int> &act, Mat *A, Vec *g, Vec *calc) {
    Mat unit;
    const int n = int(y.size()), k = int(act.size());
    Mat J(k, Vec(n, 0));
    std::vector<int> numeric;
    for (int a = 0; a < k; ++a) {
        const Par &p = m.par[act[a]];
        if (p.kind != Scale && p.kind != Bg) numeric.push_back(a);
    }
    // the pattern at v and at v ± h for each finite difference, evaluated in parallel threads (task 0: at v, 2j+1 and 2j+2: the
    // j-th parameter + and −); every column comes out exactly as evaluated one after the other
    const int nTasks = 1 + 2 * int(numeric.size());
    std::vector<Vec> c(nTasks);
    std::vector<char> ok(nTasks, 0);
    std::vector<double> step(numeric.size());
    for (size_t j = 0; j < numeric.size(); ++j) step[j] = 1e-4 * std::max(std::abs(v[act[numeric[j]]]), m.par[act[numeric[j]]].typ);
    std::atomic<int> next{0};
    auto work = [&] {
        for (int t; (t = next++) < nTasks;) {
            if (t == 0) { ok[0] = m.eval(v, &c[0], &unit, true); continue; }
            const int j = (t - 1) / 2;
            Vec vt = v;
            vt[act[numeric[j]]] += t % 2 ? step[j] : -step[j];
            ok[t] = m.eval(vt, &c[t], nullptr, true);
        }
    };
    runParallel(std::clamp(int(std::thread::hardware_concurrency()), 1, nTasks), work);
    *calc = std::move(c[0]);
    for (int a = 0; a < k; ++a) {
        const Par &p = m.par[act[a]];
        if (p.kind == Scale) J[a] = unit[p.phase];
        else if (p.kind == Bg) J[a] = m.cheb[p.index];
    }
    for (size_t j = 0; j < numeric.size(); ++j) {   // one-sided at the edge of real cells
        const int a = numeric[j];
        const double h = step[j];
        const Vec &cp = c[2 * j + 1], &cm = c[2 * j + 2];
        const bool okp = ok[2 * j + 1], okm = ok[2 * j + 2];
        for (int i = 0; i < n; ++i) J[a][i] = okp && okm ? (cp[i] - cm[i]) / (2 * h) : okp ? (cp[i] - (*calc)[i]) / h : okm ? ((*calc)[i] - cm[i]) / h : 0;
    }
    A->assign(k, Vec(k, 0)), g->assign(k, 0);
    for (int i = 0; i < n; ++i) {
        const double r = w[i] * (y[i] - (*calc)[i]);
        for (int a = 0; a < k; ++a) {
            const double ja = J[a][i] * w[i];
            if (ja == 0) continue;
            (*g)[a] += J[a][i] * r;
            for (int b = a; b < k; ++b) (*A)[a][b] += ja * J[b][i];
        }
    }
    for (int a = 0; a < k; ++a) for (int b = 0; b < a; ++b) (*A)[a][b] = (*A)[b][a];
}

Fit marquardt(Model &m, Vec &v, const Vec &y, const Vec &w, int maxIt) {
    Fit f;
    for (int i = 0; i < int(m.par.size()); ++i) if (m.par[i].on) f.active.push_back(i);
    const int k = int(f.active.size());
    Vec calc;
    m.eval(v, &calc, nullptr);
    f.chi2 = chiSquare(y, w, calc);
    double lambda = 1e-3;
    int rejected = 0;
    Mat A;
    Vec g;
    // the convergence test: the undamped (Gauss-Newton) step from v, over the parameters free to move
    auto settled = [&] {
        std::vector<int> free;
        int informative = 0;
        for (int a = 0; a < k; ++a) {
            const Par &p = m.par[f.active[a]];
            const double val = v[f.active[a]], tol = 1e-9 * std::max(1.0, std::abs(val));
            const double size = std::abs(val) + p.typ;
            if (!(A[a][a] * size * size > 1e-12)) continue;   // the scan says nothing about it (a phase at scale 0)
            ++informative;
            if ((val - p.lo < tol && g[a] < 0) || (p.hi - val < tol && g[a] > 0)) continue;   // at a bound, pushed out
            free.push_back(a);
        }
        f.nothing = informative == 0;
        if (f.nothing) { f.predicted = NAN; return f.converged = false; }
        Mat Af(free.size(), Vec(free.size()));
        Vec gf(free.size()), d;
        for (size_t a = 0; a < free.size(); ++a) { gf[a] = g[free[a]]; for (size_t b = 0; b < free.size(); ++b) Af[a][b] = A[free[a]][free[b]] + (a == b ? 1e-12 * A[free[a]][free[a]] : 0); }
        f.predicted = free.empty() ? 0 : solveLinear(Af, gf, &d) ? std::inner_product(gf.begin(), gf.end(), d.begin(), 0.0) : NAN;
        const int dof = std::max(1, int(y.size()) - k);
        const double t = std::max({kSettle, 0.1 * f.chi2 / dof, 1e-9 * f.chi2});
        const size_t h = f.history.size();
        // stalled steps alone are no convergence: the undamped step must also promise little (heavy damping of correlated
        // parameters can stall a fit far from its minimum; that is reported as not settled)
        const bool crawl = ((h >= 3 && f.history[h - 3] - f.chi2 < t) || f.exhausted) && f.predicted <= 10 * t;
        return f.converged = f.chi2 == 0 || (std::isfinite(f.predicted) && (f.predicted <= std::max(kSettle, 1e-9 * f.chi2) || (h >= 3 && (f.predicted <= t || crawl))));
    };
    static const bool trace = qEnvironmentVariableIsSet("LIBREXRD_RIETVELD_TRACE");
    for (f.iterations = 0; f.iterations < maxIt; ++f.iterations) {
        normal(m, v, y, w, f.active, &A, &g, &calc);
        if (settled()) break;
        f.history.push_back(f.chi2);
        if (trace) std::fprintf(stderr, "iteration %d: chi2 %.8g, predicted drop %.4g, N %zu, P %d, lambda %g\n", f.iterations, f.chi2, f.predicted, y.size(), k, lambda);
        bool better = false;
        rejected = 0;
        // the tries (λ × 6 after each rejected one) a few at a time in parallel threads, then taken in order: the first that
        // lowers χ² is the one the tries one after the other would have taken
        const int batch = std::clamp(int(std::thread::hardware_concurrency()), 1, 4);
        while (rejected < 14 && !better) {
            const int nb = std::min(batch, 14 - rejected);
            std::vector<double> lam(nb), chi(nb, NAN);
            std::vector<Vec> nvs(nb, v);
            std::vector<char> solved(nb, 0);
            for (int b = 0; b < nb; ++b) lam[b] = b ? lam[b - 1] * 6 : lambda;
            std::atomic<int> next{0};
            auto work = [&] {
                for (int b; (b = next++) < nb;) {
                    Mat B = A;
                    for (int a = 0; a < k; ++a) B[a][a] = A[a][a] * (1 + lam[b]) + 1e-30;
                    Vec d;
                    if (!(solved[b] = solveLinear(B, g, &d))) continue;
                    for (int a = 0; a < k; ++a) {
                        const Par &p = m.par[f.active[a]];
                        nvs[b][f.active[a]] = std::clamp(v[f.active[a]] + d[a], p.lo, p.hi);
                    }
                    Vec c;
                    m.eval(nvs[b], &c, nullptr, true);
                    chi[b] = chiSquare(y, w, c);
                }
            };
            runParallel(nb, work);
            for (int b = 0; b < nb; ++b) {
                if (!solved[b]) { ++f.solveFailures, lambda *= 6, ++rejected; continue; }
                if (std::isfinite(chi[b]) && chi[b] < f.chi2) {
                    v = nvs[b], f.chi2 = chi[b], lambda = std::max(lambda / 5, 1e-7), better = true;
                    break;
                }
                lambda *= 6, ++rejected;
            }
        }
        if (!better) { f.exhausted = true; break; }   // no step lowers χ²: at the minimum, or stuck (decided below)
    }
    normal(m, v, y, w, f.active, &A, &g, &calc);
    settled();
    // covariance (unscaled) from the normal matrix at the end, normalised for conditioning; a rank-revealing pass names the
    // parameters that depend on each other when it is singular
    // A parameter the scan says nothing about (no curvature: the cell or width of a phase whose scale is 0) is left out: its
    // ESD is NaN, the others' are not affected
    std::vector<int> inf;   // informative: determined to better than 10⁶ × its size (unscaled conditional σ)
    for (int a = 0; a < k; ++a) {
        const double size = std::abs(v[f.active[a]]) + m.par[f.active[a]].typ;
        if (A[a][a] * size * size > 1e-12) inf.push_back(a);
    }
    const int ki = int(inf.size());
    Mat An(ki, Vec(ki, 0)), inv;
    for (int a = 0; a < ki; ++a) for (int b = 0; b < ki; ++b) An[a][b] = A[inf[a]][inf[b]] / std::sqrt(A[inf[a]][inf[a]] * A[inf[b]][inf[b]]);
    std::vector<std::vector<int>> with;
    const std::vector<int> dep = dependentColumns(An, &with);
    if (!dep.empty() || !invert(An, &inv)) {
        f.singular = true;
        for (const auto &w2 : with) for (int a : w2) if (std::find(f.dependent.begin(), f.dependent.end(), f.active[inf[a]]) == f.dependent.end()) f.dependent.push_back(f.active[inf[a]]);
        return f;
    }
    f.cov.assign(k, Vec(k, NAN));
    for (int a = 0; a < ki; ++a) for (int b = 0; b < ki; ++b) f.cov[inf[a]][inf[b]] = inv[a][b] / std::sqrt(A[inf[a]][inf[a]] * A[inf[b]][inf[b]]);
    return f;
}

Par makePar(Kind kind, int phase, int index, const QString &name, double v, double lo, double hi, double typ) {
    Par p;
    p.kind = kind, p.phase = phase, p.index = index, p.name = name, p.v = v, p.lo = lo, p.hi = hi, p.typ = typ;
    return p;
}

// cell values a crystal system leaves free (others copy one of them or stay)
void cellTies(PhaseModel &m) {
    const Phase &p = m.ph;
    auto ninety = [](double a) { return std::abs(a - 90) < 1e-3; };
    const QString s = p.system;
    std::vector<int> free;
    int tie[6] = {0, 1, 2, 3, 4, 5};
    if (s == QLatin1String("cubic")) free = {0}, tie[1] = tie[2] = 0;
    else if (s == QLatin1String("tetragonal") || s == QLatin1String("hexagonal")) free = {0, 2}, tie[1] = 0;
    else if (s == QLatin1String("rhombohedral")) free = {0, 3}, tie[1] = tie[2] = 0, tie[4] = tie[5] = 3;
    else if (s == QLatin1String("orthorhombic")) free = {0, 1, 2};
    else if (s == QLatin1String("monoclinic")) {
        free = {0, 1, 2};
        for (int j = 3; j < 6; ++j) if (!ninety(j == 3 ? p.alpha : j == 4 ? p.beta : p.gamma)) free.push_back(j);
    } else free = {0, 1, 2, 3, 4, 5};
    std::copy(tie, tie + 6, m.tie);
    for (int j : free) m.ci[j] = 1;   // marked; parameters assigned by the caller
}

struct Built { Model m; Vec v; QStringList skipped; };

// 1/d range of reflections that can reach lo..hi (° 2θ) with either wavelength, profile tails (kTail °) included, widened by
// slack for the cell's allowed change (lengths ±3 %, angles ±3°); refineRietveld checks the final cell against it
constexpr double kTail = 6, kCellSlack = 1.12;
std::pair<double, double> lineBounds(double lo, double hi, double l1, double l2, double slack) {
    const double lmin = std::isfinite(l2) && l2 > 0 ? std::min(l1, l2) : l1, lmax = std::isfinite(l2) && l2 > 0 ? std::max(l1, l2) : l1;
    const double qlo = 2 * std::sin(std::max(lo - kTail, 0.0) / 2 * kDeg) / lmax, qhi = 2 * std::sin(std::min(hi + kTail, 179.9) / 2 * kDeg) / lmin;
    return {qlo / slack, std::min(qhi * slack, 2 / lmin)};
}

// every h k l of phase p that can reach the range at cell c is among those enumerated
bool coversCell(const PhaseModel &pm, const double c[6], double lo, double hi, double l1, double l2) {
    const auto [qlo, qhi] = lineBounds(lo, hi, l1, l2, 1);
    const auto g = reciprocal(c);
    const int hm = int(c[0] * qhi) + 1, km = int(c[1] * qhi) + 1, lm = int(c[2] * qhi) + 1;
    if (double(2 * hm + 1) * (2 * km + 1) * (2 * lm + 1) > 4e6) return true;   // as structureTerms: too large to enumerate
    for (int h = -hm; h <= hm; ++h)
        for (int k = -km; k <= km; ++k)
            for (int l = -lm; l <= lm; ++l) {
                const double qq = g[0] * h * h + g[1] * k * k + g[2] * l * l + 2 * (g[3] * h * k + g[4] * h * l + g[5] * k * l);
                if ((h || k || l) && qq <= qhi * qhi && qq >= qlo * qlo && !pm.terms.all.contains(StructureTerms::hklKey(h, k, l))) return false;
            }
    return true;
}

Built build(const QVector<Phase> &phases, const Vec &x, double l1, double l2, double ratio, double mono, int nbg, double lo, double hi, double cellRange = 1.5,
            const QVector<Phase> &refs = {}) {
    Built b;
    Model &m = b.m;
    m.x = x, m.l1 = l1, m.l2 = l2, m.ratio = std::isfinite(l2) ? ratio : 0;
    m.c2m = std::isfinite(mono) && mono > 0 ? std::pow(std::cos(mono * kDeg), 2) : 1;
    m.xlo = lo, m.xhi = hi;
    auto add = [&](const Par &p) { m.par.push_back(p); return int(m.par.size()) - 1; };
    for (int i = 0; i < phases.size(); ++i) {
        const Phase &p = phases[i];
        if (p.atoms.isEmpty() || !validCell(p)) { b.skipped << p.name + QStringLiteral(": no crystal structure (a card or no atoms); not refined"); continue; }
        PhaseModel pm;
        pm.ph = p;
        const auto [qlo, qhi] = lineBounds(lo, hi, l1, l2, kCellSlack);
        pm.terms = structureTerms(p, l1, qlo, qhi);
        if (pm.terms.groups.isEmpty()) { b.skipped << p.name + QStringLiteral(": no reflections in the range"); continue; }
        pm.disp = pm.terms.dispersion;
        pm.mass = cellContent(p).mass;
        cellTies(pm);
        const int ip = int(m.ph.size());
        const double cell[6] = {p.a, p.b, p.c, p.alpha, p.beta, p.gamma};
        // the range around the structure file's cell (the search may already have moved the cell given)
        const Phase &rf = i < refs.size() && refs[i].name == p.name && refs[i].system == p.system && validCell(refs[i]) ? refs[i] : p;
        const double cell0[6] = {rf.a, rf.b, rf.c, rf.alpha, rf.beta, rf.gamma};
        static const char *names[6] = {"a", "b", "c", "alpha", "beta", "gamma"};
        pm.scale = add(makePar(Scale, ip, 0, p.name + QStringLiteral(" scale"), 1, 0, 1e30, 1));
        for (int j = 0; j < 6; ++j)
            if (pm.ci[j] > 0) {
                const double span = j < 3 ? cellRange / 100 * cell0[j] : cellRange;
                pm.ci[j] = add(makePar(Cell, ip, j, p.name + QLatin1Char(' ') + QLatin1String(names[j]), std::clamp(cell[j], cell0[j] - span, cell0[j] + span),
                                       cell0[j] - span, cell0[j] + span, j < 3 ? cell0[j] : 1));
            }
        pm.y = add(makePar(SizeY, ip, 0, p.name + QStringLiteral(" Y"), 0, 0, 2, 0.01));
        pm.march = add(makePar(March, ip, 0, p.name + QStringLiteral(" March-Dollase r"), 1, 0.4, 2.5, 0.1));
        m.ph.push_back(pm);
    }
    m.zero = add(makePar(Zero, -1, 0, QStringLiteral("zero"), 0, -1, 1, 0.01));
    m.disp = add(makePar(Disp, -1, 0, QStringLiteral("displacement"), 0, -1, 1, 0.01));
    m.U = add(makePar(PU, -1, 0, QStringLiteral("U"), 0, 0, 1, 1e-3));
    m.V = add(makePar(PV, -1, 0, QStringLiteral("V"), 0, -1, 1, 1e-3));
    m.W = add(makePar(PW, -1, 0, QStringLiteral("W"), 0.004, 1e-6, 1, 1e-3));
    m.X = add(makePar(PX, -1, 0, QStringLiteral("X"), 0, 0, 1, 0.01));
    m.P = add(makePar(PAsym, -1, 0, QStringLiteral("asymmetry"), 0, -5, 5, 0.1));
    m.nbg = nbg, m.bg0 = int(m.par.size());
    for (int j = 0; j < nbg; ++j) add(makePar(Bg, -1, j, QStringLiteral("background %1").arg(j), 0, -1e30, 1e30, 1));
    m.cheb.assign(nbg, Vec(x.size(), 0));
    for (size_t i = 0; i < x.size(); ++i) {
        const double u = hi > lo ? 2 * (x[i] - lo) / (hi - lo) - 1 : 0;
        double t0 = 1, t1 = u;
        for (int j = 0; j < nbg; ++j) {
            m.cheb[j][i] = j == 0 ? 1 : j == 1 ? u : 2 * u * t1 - t0;
            if (j >= 2) t0 = t1, t1 = m.cheb[j][i];
        }
    }
    for (const Par &p : m.par) b.v.push_back(p.v);
    return b;
}
}  // namespace

QVector<double> rietveldPattern(const QVector<Phase> &phases, const QVector<double> &scales, const RietveldProfile &prof,
                                const QVector<double> &tth, double l1, double l2, double ratio, double monochromator) {
    const Vec x(tth.begin(), tth.end());
    if (x.empty()) return {};
    Built b = build(phases, x, l1, l2, ratio, monochromator, 0, x.front(), x.back());
    Vec &v = b.v;
    v[b.m.zero] = prof.zero, v[b.m.disp] = prof.displacement, v[b.m.U] = prof.U, v[b.m.V] = prof.V, v[b.m.W] = prof.W, v[b.m.X] = prof.X, v[b.m.P] = prof.asymmetry;
    int k = 0;
    for (int i = 0; i < phases.size(); ++i) {
        if (k >= int(b.m.ph.size()) || b.m.ph[k].ph.name != phases[i].name) continue;   // skipped (no structure)
        PhaseModel &pm = b.m.ph[k++];
        v[pm.scale] = scales.value(i, 0);
        v[pm.y] = prof.Y.value(i, 0);
        v[pm.march] = prof.march.value(i, 1);
        if (i < prof.axis.size()) pm.axis = prof.axis[i];
    }
    Vec total;
    b.m.eval(v, &total, nullptr);
    return QVector<double>(total.begin(), total.end());
}

static Rietveld refineOnce(const Pattern &pt, const QVector<Phase> &phases, const RietveldOptions &o) {
    Rietveld res;
    res.monochromator = o.monochromatorNote;
    const Scan &sc = pt.scan;
    const double lo = std::isfinite(o.tthMin) ? o.tthMin : sc.tth.value(0), hi = std::isfinite(o.tthMax) ? o.tthMax : sc.tth.value(sc.tth.size() - 1);
    Vec x, y, w, bg0;
    for (int i = 0; i < sc.tth.size(); ++i) {
        if (sc.tth[i] < lo || sc.tth[i] > hi || !std::isfinite(sc.counts[i])) continue;
        x.push_back(sc.tth[i]), y.push_back(sc.counts[i]);
        const double f2 = pt.noise2(sc.tth[i]);
        w.push_back(1 / (f2 * std::max(sc.counts[i], f2)));
        bg0.push_back(i < pt.bg.size() ? pt.bg[i] : 0);
    }
    if (x.size() < 50) { res.error = QStringLiteral("Too few points in the range."); return res; }
    Built b = build(phases, x, pt.l1, pt.l2, pt.ratio, o.monochromator, std::clamp(o.background, 1, 20), x.front(), x.back(), std::clamp(o.cellRange, 0.01, 3.0), o.reference);
    Model &m = b.m;
    Vec &v = b.v;
    res.skipped = b.skipped;
    if (m.ph.empty()) { res.error = QStringLiteral("No phase with a crystal structure to refine."); return res; }
    for (size_t p = 0; p < m.ph.size(); ++p)
        if (int(p) < o.axis.size()) m.ph[p].axis = o.axis[int(p)];

    // start: background from the analysis' background, widths from the fitted peaks
    {
        const int n = m.nbg;
        Mat A(n, Vec(n, 0));
        Vec g(n, 0), c;
        for (size_t i = 0; i < x.size(); ++i)
            for (int a = 0; a < n; ++a) {
                g[a] += m.cheb[a][i] * bg0[i];
                for (int bb = 0; bb < n; ++bb) A[a][bb] += m.cheb[a][i] * m.cheb[bb][i];
            }
        if (solveLinear(A, g, &c)) for (int a = 0; a < n; ++a) v[m.bg0 + a] = c[a];
        std::vector<std::pair<double, double>> fw;
        for (const Peak &k : pt.peaks) if (k.fitted && k.snr > 8 && k.fwhm > 0 && k.tth >= lo && k.tth <= hi) fw.push_back({k.fwhm, k.tth});
        std::sort(fw.begin(), fw.end());
        const double f = fw.empty() ? 0.1 : fw[fw.size() / 2].first, th = fw.empty() ? 20 * kDeg : fw[fw.size() / 2].second / 2 * kDeg;
        v[m.W] = std::pow(0.8 * f, 2);
        if (std::isfinite(o.zero)) v[m.zero] = std::clamp(o.zero, -0.9, 0.9);
        for (auto &pm : m.ph) v[pm.y] = 0.3 * f * std::cos(th);
        Vec total;
        Mat unit;
        m.eval(v, &total, &unit);
        double net = 0;
        for (size_t i = 0; i < x.size(); ++i) net += std::max(0.0, y[i] - bg0[i]);
        for (size_t p = 0; p < m.ph.size(); ++p) {
            double s = 0;
            for (double u : unit[p]) s += u;
            v[m.ph[p].scale] = s > 0 ? net / m.ph.size() / s : 1;
        }
    }

    auto setOn = [&](std::initializer_list<int> idx) { for (int i : idx) if (i >= 0) m.par[i].on = true; };
    struct Step { QString what; std::function<void()> on; };
    std::vector<Step> steps = {
        {QStringLiteral("scales, background, zero"), [&] { for (auto &pm : m.ph) setOn({pm.scale}); for (int j = 0; j < m.nbg; ++j) setOn({m.bg0 + j}); setOn({m.zero}); }},
        {QStringLiteral("+ cells, sample displacement"), [&] { for (auto &pm : m.ph) for (int j = 0; j < 6; ++j) setOn({pm.ci[j]}); setOn({m.disp}); }},
        {QStringLiteral("+ widths W, Y"), [&] { setOn({m.W}); for (auto &pm : m.ph) setOn({pm.y}); }},
        {QStringLiteral("+ widths U, V, X, asymmetry"), [&] { setOn({m.U, m.V, m.X, m.P}); }},
    };
    if (o.texture) steps.push_back({QStringLiteral("+ texture (March-Dollase)"), [&] { for (auto &pm : m.ph) setOn({pm.march}); }});
    Fit fit;
    res.converged = true;
    double swy = 0;
    for (size_t i = 0; i < y.size(); ++i) swy += w[i] * y[i] * y[i];
    auto runStep = [&](const QString &what) {
        fit = marquardt(m, v, y, w, o.maxIterations);
        QString how;
        if (fit.nothing) how = QStringLiteral(", nothing refined (no parameter changes the calculated pattern)");
        else if (!fit.converged) how = fit.exhausted ? QStringLiteral(", not settled (no step lowered the misfit, but the fit is not at its minimum)")
                                  : QStringLiteral(", not settled (all %1 iterations used)").arg(o.maxIterations);
        if (fit.solveFailures) how += QStringLiteral(", %1 step(s) could not be solved").arg(fit.solveFailures);
        if (fit.singular) how += QStringLiteral(", parameters depend on each other");
        res.steps << QStringLiteral("%1: Rwp %2 %, %3 iterations%4").arg(what).arg(100 * std::sqrt(fit.chi2 / swy), 0, 'f', 2).arg(fit.iterations).arg(how);
    };
    // a step that does not settle is said so in its line; the next one starts from where it ended. The result counts as
    // settled only when the last step settled.
    QString stopped;
    // zero and displacement (D cos θ) differ only by how they change with angle: over a short range, or with few lines, they
    // mirror each other and run to their limits; then the displacement is held at 0 and the step done again
    double zeroDispCorr = NAN;
    static const bool trace = qEnvironmentVariableIsSet("LIBREXRD_RIETVELD_TRACE");
    auto corrZeroDisp = [&]() -> double {
        const auto iz = std::find(fit.active.begin(), fit.active.end(), m.zero), id = std::find(fit.active.begin(), fit.active.end(), m.disp);
        if (iz == fit.active.end() || id == fit.active.end()) return NAN;
        if (fit.singular) {
            const bool both = std::find(fit.dependent.begin(), fit.dependent.end(), m.zero) != fit.dependent.end()
                              && std::find(fit.dependent.begin(), fit.dependent.end(), m.disp) != fit.dependent.end();
            return both ? 1.0 : NAN;
        }
        if (fit.cov.empty()) return NAN;
        const int a = int(iz - fit.active.begin()), b = int(id - fit.active.begin());
        return fit.cov[a][b] / std::sqrt(fit.cov[a][a] * fit.cov[b][b]);
    };
    for (size_t si = 0; si < steps.size(); ++si) {
        steps[si].on();
        const Vec before = v;
        runStep(steps[si].what);
        if (si == 1 && m.par[m.disp].on) {
            const double r = corrZeroDisp();
            // the two always correlate strongly (cos θ hardly changes over a scan; typically |r| > 0.99), and both are then still
            // determined; held only when they correlate and run away together: one at its limit, or both large and opposite
            const double z = v[m.zero], d = v[m.disp];
            const bool atLimit = std::abs(z) > 0.99 * m.par[m.zero].hi || std::abs(d) > 0.99 * m.par[m.disp].hi;
            const bool mirror = std::abs(z) > 0.3 && std::abs(d) > 0.3 && z * d < 0;
            if (trace) std::fprintf(stderr, "zero %.4f, displacement %.4f, correlation %.6f\n", z, d, r);
            if (std::isfinite(r) && std::abs(r) > 0.95 && (atLimit || mirror || fit.singular)) {
                zeroDispCorr = r;
                v = before;
                v[m.disp] = 0, m.par[m.disp].on = false;
                runStep(steps[si].what + QStringLiteral(" (again, displacement held at 0)"));
            }
        }
        // a main phase (a quarter or more of the weight) whose cell is held at the default range may really differ that much from
        // its structure file (another composition of the same structure): its range is widened to 3 % and the step done again.
        // Minor phases stay held (their cells drift into impossible values on lines of others) and are warned of.
        if (si == 1 && o.cellRange < 3) {
            double total = 0;
            std::vector<double> mass(m.ph.size(), 0);
            for (size_t p = 0; p < m.ph.size(); ++p) {
                double c[6];
                m.cellOf(int(p), v, c);
                mass[p] = std::max(0.0, v[m.ph[p].scale]) * m.ph[p].mass * cellVolume(c);
                if (std::isfinite(mass[p])) total += mass[p];
            }
            bool widened = false;
            for (size_t p = 0; p < m.ph.size(); ++p) {
                if (!(total > 0 && mass[p] >= 0.25 * total)) continue;
                bool held = false;
                for (int j = 0; j < 6; ++j) {
                    const int ip = m.ph[p].ci[j];
                    if (ip < 0) continue;
                    const Par &q = m.par[ip];
                    held |= std::abs(v[ip] - q.lo) < 1e-9 * std::abs(q.lo) + 1e-12 || std::abs(v[ip] - q.hi) < 1e-9 * std::abs(q.hi) + 1e-12;
                }
                if (!held) continue;
                for (int j = 0; j < 6; ++j) {
                    const int ip = m.ph[p].ci[j];
                    if (ip < 0) continue;
                    const double c0 = 0.5 * (m.par[ip].lo + m.par[ip].hi), span = j < 3 ? 0.03 * c0 : 3;
                    m.par[ip].lo = c0 - span, m.par[ip].hi = c0 + span;
                }
                widened = true;
            }
            if (widened) runStep(steps[si].what + QStringLiteral(" (again, a main phase's cell allowed 3 %)"));
        }
        if (fit.singular) { stopped = steps[si].what; break; }
    }
    if (stopped.isEmpty() && !fit.converged) stopped = steps.back().what;
    // the reflections enumerated must still cover the range at the refined cells; if not, again from the refined cells
    {
        bool again = false;
        for (auto &pm : m.ph) {
            double c[6];
            m.cellOf(int(&pm - m.ph.data()), v, c);
            if (!validMetric(c) || coversCell(pm, c, x.front(), x.back(), m.l1, m.l2)) continue;
            Phase q = pm.ph;
            q.a = c[0], q.b = c[1], q.c = c[2], q.alpha = c[3], q.beta = c[4], q.gamma = c[5];
            const auto [qlo, qhi] = lineBounds(x.front(), x.back(), m.l1, m.l2, kCellSlack);
            pm.terms = structureTerms(q, m.l1, qlo, qhi);
            pm.ph = q;
            std::fill(pm.fCell, pm.fCell + 6, NAN);
            again = true;
        }
        if (again) {
            runStep(QStringLiteral("again with the reflections of the refined cells"));
            stopped = !fit.converged || fit.singular ? QStringLiteral("again with the reflections of the refined cells") : QString();
        }
    }
    if (std::isfinite(zeroDispCorr))
        res.warnings.push_back({QString(), QStringLiteral("Zero error and sample displacement could not be told apart (correlation %1): the displacement was held at 0 and the zero error takes both.").arg(zeroDispCorr, 0, 'f', 2),
                                QStringLiteral("Cell lengths may carry a small common shift; an internal standard (e.g. Si) separates the two."), QStringLiteral("zero-displacement")});
    if (!stopped.isEmpty()) {
        res.converged = false;
        if (!fit.singular || !fit.converged)
            res.warnings.push_back({QString(), QStringLiteral("The refinement did not settle at the step \"%1\"; the values are those reached there.").arg(stopped),
                                    QStringLiteral("Check that every phase present is included and that the scan's wavelength is right."), QStringLiteral("not-settled")});
    }
    if (fit.singular) {   // amounts not determined: name the phases whose parameters depend on each other
        QStringList who, pars;
        for (int i : fit.dependent) {
            pars << m.par[i].name;
            if (m.par[i].phase >= 0 && !who.contains(m.ph[m.par[i].phase].ph.name)) who << m.ph[m.par[i].phase].ph.name;
        }
        if (pars.isEmpty())   // the normal equations could not be inverted, but no parameter was found dependent
            res.warnings.push_back({QString(), QStringLiteral("The covariance of the fit could not be calculated: no uncertainties, and no amount is given with ±."),
                                    QStringLiteral("Refine with fewer parameters."), QStringLiteral("singular")});
        else
        res.warnings.push_back({who.value(0), QStringLiteral("The fit cannot tell %1 apart (parameters %2 depend on each other): no uncertainties, and the amounts of these phases are not determined.")
                                                  .arg(who.isEmpty() ? QStringLiteral("some parameters") : who.join(QStringLiteral(" and ")), pars.join(QStringLiteral(", "))),
                                QStringLiteral("Refine without one of them, or with fewer parameters."), QStringLiteral("singular")});
        res.singular = true;
        res.dependent = who;
    }

    // results
    Vec calc;
    Mat unit;
    m.eval(v, &calc, &unit);
    const int N = int(y.size()), P = int(fit.active.size());
    double sw = 0, sr = 0, sy = 0, rho1 = 0, rr = 0;
    for (int i = 0; i < N; ++i) {
        sw += w[i] * y[i] * y[i], sr += std::abs(y[i] - calc[i]), sy += std::abs(y[i]);
        const double r = std::sqrt(w[i]) * (y[i] - calc[i]);
        rr += r * r;
        if (i) rho1 += r * std::sqrt(w[i - 1]) * (y[i - 1] - calc[i - 1]);
    }
    res.points = N, res.parameters = P;
    res.rwp = 100 * std::sqrt(fit.chi2 / sw), res.rexp = 100 * std::sqrt(std::max(1, N - P) / sw), res.gof = res.rwp / res.rexp, res.rp = 100 * sr / sy;
    const double rho = rr > 0 ? rho1 / rr : 0;
    res.esdFactor = rho > 0 ? std::sqrt((1 + rho) / (1 - std::min(rho, 0.999))) : 1;
    const double s2 = fit.chi2 / std::max(1, N - P) * res.esdFactor * res.esdFactor;
    std::vector<int> pos(m.par.size(), -1);
    for (int a = 0; a < P; ++a) pos[fit.active[a]] = a;
    auto esd = [&](int i) { return i >= 0 && pos[i] >= 0 && !fit.cov.empty() && std::isfinite(fit.cov[pos[i]][pos[i]]) ? std::sqrt(std::max(0.0, fit.cov[pos[i]][pos[i]] * s2)) : NAN; };
    // covariance for propagation: fixed parameters 0; a parameter the scan says nothing about: NaN (not available; a
    // derivative of exactly 0 is skipped by the caller); singular fit: NaN, nothing can be propagated
    auto cov = [&](int i, int j) {
        if (i < 0 || j < 0 || pos[i] < 0 || pos[j] < 0) return 0.0;
        if (fit.cov.empty()) return double(NAN);
        return fit.cov[pos[i]][pos[j]] * s2;   // NaN (a parameter the scan says nothing about) stays NaN: not available
    };
    for (int i = 0; i < int(m.par.size()); ++i) {
        const Par &p = m.par[i];
        const bool atB = p.on && (std::abs(v[i] - p.lo) < 1e-9 * std::max(1.0, std::abs(p.lo)) || std::abs(v[i] - p.hi) < 1e-9 * std::max(1.0, std::abs(p.hi)));
        res.params.push_back({p.name, v[i], esd(i), p.on, atB});
    }
    res.weight = QVector<double>(w.begin(), w.end());
    res.tth = QVector<double>(x.begin(), x.end()), res.obs = QVector<double>(y.begin(), y.end()), res.calc = QVector<double>(calc.begin(), calc.end());
    res.bg.resize(N);
    for (int i = 0; i < N; ++i) {
        double s = 0;
        for (int j = 0; j < m.nbg; ++j) s += v[m.bg0 + j] * m.cheb[j][i];
        res.bg[i] = s;
    }
    RietveldProfile &pr = res.profile;
    pr.zero = v[m.zero], pr.displacement = v[m.disp], pr.U = v[m.U], pr.V = v[m.V], pr.W = v[m.W], pr.X = v[m.X], pr.asymmetry = v[m.P];
    res.sZero = esd(m.zero), res.sDisplacement = esd(m.disp);

    // phases
    for (size_t p = 0; p < m.ph.size(); ++p) {
        const PhaseModel &pm = m.ph[p];
        RietveldPhase r;
        r.name = pm.ph.name, r.formula = pm.ph.formula, r.source = pm.ph.source, r.dispersion = pm.disp, r.cellMass = pm.mass;
        {   // formula unit from the atoms: counts per cell (multiplicity × occupancy), whole numbers, divided by their gcd
            const CellContent cc = cellContent(pm.ph);
            long g = 0;
            bool whole = !cc.atoms.isEmpty() && std::isfinite(cc.mass);
            for (auto it = cc.atoms.cbegin(); it != cc.atoms.cend() && whole; ++it) {
                const long n = std::lround(it.value());
                whole = n > 0 && std::abs(it.value() - double(n)) < 0.02 * std::max(1.0, it.value());
                g = std::gcd(g, n);
            }
            if (whole && g > 0) r.unitMass = cc.mass / double(g);
        }
        double c[6];
        m.cellOf(int(p), v, c);
        r.a = c[0], r.b = c[1], r.c = c[2], r.alpha = c[3], r.beta = c[4], r.gamma = c[5];
        double *sc6[6] = {&r.sa, &r.sb, &r.sc, &r.salpha, &r.sbeta, &r.sgamma};
        for (int j = 0; j < 6; ++j) *sc6[j] = pm.ci[pm.tie[j]] >= 0 ? esd(pm.ci[pm.tie[j]]) : 0;
        pr.Y << v[pm.y], pr.march << v[pm.march], pr.axis << pm.axis;
        r.volume = cellVolume(c);
        double var = 0;   // volume: gradient over the free cell values
        for (int j = 0; j < 6; ++j)
            for (int k = 0; k < 6; ++k) {
                if (pm.ci[j] < 0 || pm.ci[k] < 0) continue;
                auto dv = [&](int jj) { Vec vp = v; const double h = 1e-6 * std::max(1.0, std::abs(v[pm.ci[jj]])); vp[pm.ci[jj]] += h; double cc[6]; m.cellOf(int(p), vp, cc); return (cellVolume(cc) - r.volume) / h; };
                var += dv(j) * dv(k) * cov(pm.ci[j], pm.ci[k]);
            }
        r.sVolume = std::isfinite(var) ? std::sqrt(std::max(0.0, var)) : NAN;
        r.scale = v[pm.scale], r.sScale = esd(pm.scale);
        r.Y = v[pm.y], r.sY = esd(pm.y);
        r.march = v[pm.march], r.sMarch = esd(pm.march);
        res.phases << r;
    }
    // amounts (Hill & Howard, w ∝ S·ZM/V, divided by the Brindley factor of the mixture) as a function of the parameters
    auto amountsAt = [&](const Vec &vv, QVector<double> *tauOut) {
        std::vector<double> qv(m.ph.size(), NAN), out(m.ph.size(), NAN);
        QVector<double> mu, rho, am;
        for (size_t p = 0; p < m.ph.size(); ++p) {
            double c[6];
            m.cellOf(int(p), vv, c);
            const double vol = cellVolume(c);
            qv[p] = std::isfinite(m.ph[p].mass) ? vv[m.ph[p].scale] * m.ph[p].mass / vol : NAN;
            mu << linearAbsorption(m.ph[p].ph, pt.l1), rho << m.ph[p].mass / vol * 1.66053907, am << qv[p];
        }
        const QVector<double> t = brindleyFactors(mu, rho, am);
        double sum = 0;
        for (size_t p = 0; p < m.ph.size(); ++p) qv[p] /= t.value(int(p), 1), sum += qv[p];
        if (std::isfinite(sum) && sum > 0) for (size_t p = 0; p < m.ph.size(); ++p) out[p] = 100 * qv[p] / sum;
        if (tauOut) *tauOut = t;
        return out;
    };
    {
        QVector<double> tau;
        const std::vector<double> wt0 = amountsAt(v, &tau);
        // ESDs: the Jacobian of the whole calculation over every free scale and cell value, with the full covariance
        std::vector<int> js;
        std::vector<std::vector<double>> J;
        // a scale's step: relative to its own value or, at 0 (a phase not there), to the scale that would give this phase the
        // whole mixture, so that the step always changes the sum (a step of 1e-306 vanished in it)
        double sumS = 0;
        for (size_t p = 0; p < m.ph.size(); ++p) {
            double c[6];
            m.cellOf(int(p), v, c);
            const double q = std::abs(v[m.ph[p].scale]) * m.ph[p].mass / cellVolume(c);
            if (std::isfinite(q)) sumS += q;
        }
        for (int a = 0; a < P; ++a) {
            const int i = fit.active[a];
            if (m.par[i].kind != Scale && m.par[i].kind != Cell) continue;
            double ref = 1.0;
            if (m.par[i].kind == Scale) {
                double c[6];
                m.cellOf(m.par[i].phase, v, c);
                ref = sumS * cellVolume(c) / m.ph[m.par[i].phase].mass;
                if (!(std::isfinite(ref) && ref > 0)) ref = std::max(m.par[i].typ, 1e-300);
            }
            const double h = 1e-6 * std::max(std::abs(v[i]), ref);
            Vec vp = v;
            vp[i] += h;
            const std::vector<double> wp = amountsAt(vp, nullptr);
            std::vector<double> col(m.ph.size());
            for (size_t p = 0; p < m.ph.size(); ++p) col[p] = (wp[p] - wt0[p]) / h;
            js.push_back(i), J.push_back(col);
        }
        for (size_t p = 0; p < m.ph.size(); ++p) {
            RietveldPhase &r = res.phases[int(p)];
            r.wt = wt0[p], r.tau = tau.value(int(p), 1);
            double var = 0;
            for (size_t a = 0; a < js.size(); ++a)
                for (size_t b = 0; b < js.size(); ++b) if (J[a][p] != 0 && J[b][p] != 0) var += J[a][p] * J[b][p] * cov(js[a], js[b]);
            r.sWt = std::isfinite(var) && !fit.singular ? std::sqrt(std::max(0.0, var)) : NAN;   // singular: no ± for any amount
            r.uWt = m.ph.size() > 1 ? std::hypot(r.sWt, kAmountFloor) : r.sWt;   // NaN stays NaN: no ± claimed
            // the split between phases the fit cannot tell apart is arbitrary, and so is every amount that depends on their
            // scales or cells (all of them, through the sum, unless the phase stands alone)
            bool dep = res.dependent.contains(r.name);
            for (size_t a = 0; a < js.size() && !dep; ++a) {
                const int ph = m.par[js[a]].phase;
                dep = ph >= 0 && res.dependent.contains(m.ph[ph].ph.name) && J[a][p] != 0;
            }
            if (dep) r.wt = NAN;
        }
    }

    // lines of each phase, and those clear of the others' lines
    {
        struct L { size_t p; double t, I, H; };
        std::vector<L> all;
        for (size_t p = 0; p < m.ph.size(); ++p) {
            double c[6];
            m.cellOf(int(p), v, c);
            const auto g = reciprocal(c);
            std::vector<L> mine;
            double top = 0;
            for (const auto &Ln : m.ph[p].terms.groups) {
                const double qq = g[0] * Ln.h * Ln.h + g[1] * Ln.k * Ln.k + g[2] * Ln.l * Ln.l + 2 * (g[3] * Ln.h * Ln.k + g[4] * Ln.h * Ln.l + g[5] * Ln.k * Ln.l);
                const double s = m.l1 * std::sqrt(qq) / 2;
                if (s >= 1) continue;
                const double th = std::asin(s), t = 2 * th / kDeg;
                if (t < x.front() || t > x.back()) continue;
                const double tn = std::tan(th), H = std::sqrt(std::max(v[m.U] * tn * tn + v[m.V] * tn + v[m.W], 1e-6)) + v[m.X] * tn + v[m.ph[p].y] / std::cos(th);
                const double I = m.ph[p].terms.f2(int(&Ln - m.ph[p].terms.groups.data()), s / m.l1) * m.lp(th);
                mine.push_back({p, t, I, H}), top = std::max(top, I);
            }
            for (const L &l : mine) if (l.I >= 0.01 * top) all.push_back(l);
        }
        // a line is clear when no other phase's line lies within the wider of their widths: a sweep over the lines by 2θ
        std::sort(all.begin(), all.end(), [](const L &a, const L &b) { return a.t < b.t; });
        double hmax = 0;
        for (const L &l : all) hmax = std::max(hmax, l.H);
        for (size_t i = 0; i < all.size(); ++i) {
            const L &l = all[i];
            ++res.phases[int(l.p)].lines;
            bool clear = true;
            if (m.ph.size() > 1) {
                const double reach = std::max(l.H, hmax);
                const size_t j0 = size_t(std::lower_bound(all.begin(), all.end(), l.t - reach, [](const L &a, double t) { return a.t < t; }) - all.begin());
                for (size_t j = j0; j < all.size() && all[j].t <= l.t + reach && clear; ++j)
                    if (all[j].p != l.p && std::abs(all[j].t - l.t) < std::max(l.H, all[j].H)) clear = false;
            }
            res.phases[int(l.p)].own += clear;
        }
    }

    // amounts the texture makes arbitrary: a foil recognised by its line positions alone, or a texture parameter held at its
    // limit. Every share depends on them through the sum, so none is given (one phase alone stays 100 %)
    if (res.phases.size() > 1) {
        QStringList why;
        for (const RietveldPhase &r : res.phases)
            if (o.foil.contains(r.name)) why << QStringLiteral("%1 is a foil, recognised by its line positions; its line intensities are no powder's").arg(r.name);
        for (int i = 0; i < res.params.size(); ++i)
            if (res.params[i].atBound && m.par[i].kind == March)
                why << QStringLiteral("the texture of %1 is at the limit of the model (March-Dollase %2)").arg(m.ph[m.par[i].phase].ph.name).arg(res.params[i].value, 0, 'f', 2);
        if (!why.isEmpty()) {
            for (RietveldPhase &r : res.phases) r.wt = r.sWt = r.uWt = NAN;
            res.warnings.push_back({QString(), QStringLiteral("No amounts: %1.").arg(why.join(QStringLiteral("; "))),
                                    QStringLiteral("Grind (or scrape a coating off its foil), load as a loose powder, measure again."), QStringLiteral("texture-limit")});
        }
    }

    // warnings
    for (int i = 0; i < res.phases.size(); ++i) {
        const RietveldPhase &r = res.phases[i];
        // detection: the amount against 3 statistical σ (is the phase there at all?); the amount: against 2 × the ± shown
        if (res.phases.size() > 1 && std::isfinite(r.wt) && std::isfinite(r.sWt)) {
            const double limit = std::max(r.wt, 0.0) + 2 * r.uWt;
            if (!(r.wt > 3 * r.sWt))
                res.warnings.push_back({r.name, QStringLiteral("%1 is not detected by the refinement: %2 wt%, within 3 statistical σ (%3) of none.").arg(r.name).arg(r.wt, 0, 'f', 2).arg(r.sWt, 0, 'f', 2),
                                        QStringLiteral("Take it as less than %1 wt%, or refine without it.").arg(limit, 0, 'f', 1), QStringLiteral("not-detected"), limit});
            else if (!(r.wt > 2 * r.uWt))
                res.warnings.push_back({r.name, QStringLiteral("%1 is detected; its amount is uncertain (%2 ± %3 wt%).").arg(r.name).arg(r.wt, 0, 'f', 2).arg(r.uWt, 0, 'f', 2),
                                        QStringLiteral("Report it as detected, amount %1 ± %2 wt%.").arg(r.wt, 0, 'f', 1).arg(r.uWt, 0, 'f', 1), QStringLiteral("uncertain-amount"), limit});
        }
        if (r.own < 3)
            res.warnings.push_back({r.name, QStringLiteral("%1 has %2 line(s) clear of the other phases' lines.").arg(r.name).arg(r.own),
                                    QStringLiteral("Its amount rests on overlapped lines: check it against a scan over a wider range or a second method."), QStringLiteral("few-own-lines")});
        if (r.march != 1 && (r.march < 0.7 || r.march > 1.4))
            res.warnings.push_back({r.name, QStringLiteral("Strong texture in %1 (March-Dollase %2).").arg(r.name).arg(r.march, 0, 'f', 2),
                                    QStringLiteral("The amount depends on the texture model: prepare the sample again (side loading, finer grinding)."), QStringLiteral("texture")});
        if (std::any_of(m.ph[i].ph.atoms.cbegin(), m.ph[i].ph.atoms.cend(), [](const Atom &a) { return !a.adp; }))
            res.warnings.push_back({r.name, QStringLiteral("The structure of %1 gives no isotropic thermal parameters; B = 0.5 Å² was assumed.").arg(r.name),
                                    QStringLiteral("Its amount may be off by a few % of its value: use a CIF with B or U values."), QStringLiteral("no-adp")});
        if (!m.ph[i].disp)
            res.warnings.push_back({r.name, QStringLiteral("No dispersion corrections for %1 at this wavelength.").arg(r.name),
                                    QStringLiteral("Amounts are a little less accurate."), QStringLiteral("no-dispersion")});
        for (int a = i + 1; a < res.phases.size(); ++a) {
            const int si = m.ph[i].scale, sa = m.ph[a].scale;
            const double cr = cov(si, sa) / std::sqrt(std::max(1e-300, cov(si, si) * cov(sa, sa)));
            if (std::isfinite(cr) && std::abs(cr) > 0.9)
                res.warnings.push_back({r.name, QStringLiteral("The amounts of %1 and %2 depend on each other (correlation %3).").arg(r.name, res.phases[a].name).arg(cr, 0, 'f', 2),
                                        QStringLiteral("Their lines overlap: give their sum, or check with another method."), QStringLiteral("correlated")});
        }
    }
    for (int i = 0; i < res.params.size(); ++i) {   // widths may rest at 0; a cell, zero, displacement or texture at its limit is suspect
        const RietveldParam &p = res.params[i];
        const Kind k = m.par[i].kind;
        if (p.atBound && k == Cell) {
            res.warnings.push_back({m.ph[m.par[i].phase].ph.name, QStringLiteral("%1 was held at the limit of the range allowed (%2, ± %3 %4 of the structure file).")
                                    .arg(p.name).arg(p.value, 0, 'g', 6).arg(m.par[i].index < 3 ? 50 * (m.par[i].hi - m.par[i].lo) / (0.5 * (m.par[i].hi + m.par[i].lo)) : 0.5 * (m.par[i].hi - m.par[i].lo), 0, 'g', 2).arg(m.par[i].index < 3 ? QStringLiteral("%") : QStringLiteral("°")),
                                    QStringLiteral("The phase may be absent or of another composition; check its lines, or allow a wider range (--cell-range) only if the shift is expected."),
                                    QStringLiteral("cell-limit")});
            continue;
        }
        if (p.atBound && (k == Zero || k == Disp || k == March)) res.warnings.push_back({QString(), QStringLiteral("%1 reached its limit (%2).").arg(p.name).arg(p.value, 0, 'g', 6),
                                               QStringLiteral("The structure or the start values may not fit this sample."), QStringLiteral("at-limit")});
    }
    if (res.gof > 2) {   // where the fit misses most: windows of 2°
        double worst = 0, at = NAN;
        for (double t0 = x.front(); t0 < x.back(); t0 += 1) {
            double s = 0;
            int n = 0;
            for (int i = 0; i < N; ++i) if (x[i] >= t0 && x[i] < t0 + 2) s += w[i] * std::pow(y[i] - calc[i], 2), ++n;
            if (n > 5 && s / n > worst) worst = s / n, at = t0 + 1;
        }
        res.warnings.push_back({QString(), QStringLiteral("The fit does not describe the scan fully (GOF %1); worst near %2° 2θ.").arg(res.gof, 0, 'f', 2).arg(at, 0, 'f', 1),
                                QStringLiteral("A phase not included, texture or an amorphous hump: look at the difference curve there."), QStringLiteral("misfit")});
    }
    res.ok = true;
    return res;
}

QStringList rietveldMissing(Rietveld *r, const Pattern &pt, const QVector<Phase> &candidates, double monochromator) {
    QStringList out;
    if (!r->ok || r->tth.size() < 50 || r->obs.size() != r->tth.size() || r->calc.size() != r->tth.size()) return out;
    double chi2 = 0;
    QVector<double> w(r->tth.size()), d(r->tth.size());
    const bool own = r->weight.size() == r->tth.size();   // the refinement's weights (noise model, slit conversion)
    for (int i = 0; i < r->tth.size(); ++i) w[i] = own ? r->weight[i] : 1 / std::max(1.0, r->obs[i]), d[i] = r->obs[i] - r->calc[i], chi2 += w[i] * d[i] * d[i];
    double meanY = 0;
    for (double v : r->profile.Y) meanY += v / std::max<qsizetype>(1, r->profile.Y.size());
    const double gof2 = std::isfinite(r->gof) && r->gof > 1 ? r->gof * r->gof : 1;
    QVector<QVector<double>> pat;   // each candidate's pattern at scale 1
    QStringList names;
    for (const Phase &c : candidates) {
        if (c.atoms.isEmpty() || names.contains(c.name)) continue;
        bool refined = false;
        for (const RietveldPhase &p : r->phases) refined |= p.name == c.name;
        if (refined) continue;
        RietveldProfile prof = r->profile;
        prof.Y = {meanY}, prof.march = {1}, prof.axis = {};
        const QVector<double> p = rietveldPattern({c}, {1}, prof, r->tth, pt.l1, pt.l2, pt.ratio, monochromator);
        if (p.size() == d.size()) pat << p, names << c.name;
    }
    for (;;) {   // the best first, then the difference without it: a phase whose lines the first one explains drops out
        int best = -1;
        double bestGain = 0, bestS = 0;
        for (int k = 0; k < pat.size(); ++k) {
            if (out.contains(names[k])) continue;
            double pp = 0, pd = 0;
            for (int i = 0; i < d.size(); ++i) pp += w[i] * pat[k][i] * pat[k][i], pd += w[i] * pat[k][i] * d[i];
            if (!(pp > 0)) continue;
            const double s = pd / pp, gain = s * s * pp;
            if (s > 5 * std::sqrt(gof2 / pp) && gain > 0.01 * chi2 && gain > bestGain) best = k, bestGain = gain, bestS = s;
        }
        if (best < 0) break;
        out << names[best];
        for (int i = 0; i < d.size(); ++i) d[i] -= bestS * pat[best][i];
        r->warnings.push_back({names[best], QStringLiteral("Not refined, but its lines stand in the difference curve."), QStringLiteral("Tick it in Phases found and refine again."), QStringLiteral("not-refined")});
    }
    return out;
}

QString rietveldText(const Rietveld &r) {
    if (!r.ok) return QStringLiteral("Rietveld refinement: no result. %1\n").arg(r.error);
    QString s = QStringLiteral("Rietveld refinement%1\n").arg(r.converged ? QString() : QStringLiteral(" (did not settle)"));
    s += QStringLiteral("Amounts (wt%, Hill & Howard, of the phases refined; ± 1 σ, realistic; in brackets: counting statistics alone):\n");
    const auto f2 = [](double v) { return std::isfinite(v) ? QString::number(v, 'f', 2) : QStringLiteral("n/a"); };
    for (const RietveldPhase &p : r.phases) s += QStringLiteral("  %1  %2 ± %3  (± %4)\n").arg(p.name, -24).arg(f2(p.wt), f2(p.uWt), f2(p.sWt));
    if (r.singular) s += QStringLiteral("  (n/a: parameters depend on each other; no uncertainties can be given)\n");
    s += QStringLiteral("  (± = √(statistical² + %1²): %1 wt% for grain size, microabsorption, structure files and weighing, from weighed mixtures;\n"
                        "   a phase not refined, texture or an amorphous part are not in it. Statistical ESDs × %2 for correlated residuals)\n").arg(kAmountFloor, 0, 'f', 1).arg(r.esdFactor, 0, 'f', 2);
    if (!r.monochromator.isEmpty()) s += QStringLiteral("  %1\n").arg(r.monochromator);
    s += QStringLiteral("Cells (Å, °):\n");
    for (const RietveldPhase &p : r.phases) {
        s += QStringLiteral("  %1  a %2(%3)").arg(p.name, -24).arg(p.a, 0, 'f', 5).arg(p.sa, 0, 'f', 5);
        if (std::abs(p.b - p.a) > 1e-9) s += QStringLiteral(" b %1(%2)").arg(p.b, 0, 'f', 5).arg(p.sb, 0, 'f', 5);
        if (std::abs(p.c - p.a) > 1e-9) s += QStringLiteral(" c %1(%2)").arg(p.c, 0, 'f', 5).arg(p.sc, 0, 'f', 5);
        for (auto [n, val, e] : {std::tuple{"alpha", p.alpha, p.salpha}, std::tuple{"beta", p.beta, p.sbeta}, std::tuple{"gamma", p.gamma, p.sgamma}})
            if (e > 0) s += QStringLiteral(" %1 %2(%3)").arg(QLatin1String(n)).arg(val, 0, 'f', 4).arg(e, 0, 'f', 4);
        s += QStringLiteral("  V %1(%2)\n").arg(p.volume, 0, 'f', 3).arg(p.sVolume, 0, 'f', 3);
    }
    s += QStringLiteral("Zero %1(%2)°, displacement %3(%4)° (× cos θ)\n").arg(r.profile.zero, 0, 'f', 4).arg(r.sZero, 0, 'f', 4).arg(r.profile.displacement, 0, 'f', 4).arg(r.sDisplacement, 0, 'f', 4);
    s += QStringLiteral("Fit: Rwp %1 %, Rexp %2 %, GOF %3, Rp %4 % (%5 points, %6 parameters; ESDs × %7 for correlated residuals)\n")
             .arg(r.rwp, 0, 'f', 2).arg(r.rexp, 0, 'f', 2).arg(r.gof, 0, 'f', 2).arg(r.rp, 0, 'f', 2).arg(r.points).arg(r.parameters).arg(r.esdFactor, 0, 'f', 2);
    for (const QString &st : r.steps) s += QStringLiteral("  step %1\n").arg(st);
    for (const QString &k : r.skipped) s += QStringLiteral("Not refined: %1\n").arg(k);
    if (r.warnings.isEmpty()) s += QStringLiteral("No warnings.\n");
    for (const auto &w : r.warnings) s += QStringLiteral("Warning: %1 %2\n").arg(w.what, w.todo);
    return s;
}

namespace {
QJsonObject rietveldObject(const Rietveld &r) {
    QJsonObject o;
    o[QStringLiteral("ok")] = r.ok;
    if (!r.ok) o[QStringLiteral("error")] = r.error;
    o[QStringLiteral("converged")] = r.converged;
    if (!r.monochromator.isEmpty()) o[QStringLiteral("monochromator")] = r.monochromator;
    QJsonArray ph;
    for (const RietveldPhase &p : r.phases)
        ph.append(QJsonObject{{QStringLiteral("name"), p.name}, {QStringLiteral("formula"), p.formula}, {QStringLiteral("source"), p.source},
                              {QStringLiteral("wt"), p.wt}, {QStringLiteral("sWt"), p.sWt}, {QStringLiteral("uWt"), p.uWt}, {QStringLiteral("brindleyTau"), p.tau}, {QStringLiteral("a"), p.a}, {QStringLiteral("sa"), p.sa},
                              {QStringLiteral("b"), p.b}, {QStringLiteral("sb"), p.sb}, {QStringLiteral("c"), p.c}, {QStringLiteral("sc"), p.sc},
                              {QStringLiteral("alpha"), p.alpha}, {QStringLiteral("beta"), p.beta}, {QStringLiteral("gamma"), p.gamma},
                              {QStringLiteral("volume"), p.volume}, {QStringLiteral("sVolume"), p.sVolume}, {QStringLiteral("Y"), p.Y},
                              {QStringLiteral("march"), p.march}, {QStringLiteral("lines"), p.lines}, {QStringLiteral("ownLines"), p.own}});
    o[QStringLiteral("phases")] = ph;
    o[QStringLiteral("rwp")] = r.rwp, o[QStringLiteral("rexp")] = r.rexp, o[QStringLiteral("gof")] = r.gof, o[QStringLiteral("rp")] = r.rp;
    o[QStringLiteral("zero")] = r.profile.zero, o[QStringLiteral("sZero")] = r.sZero;
    o[QStringLiteral("displacement")] = r.profile.displacement, o[QStringLiteral("sDisplacement")] = r.sDisplacement;
    o[QStringLiteral("esdFactor")] = r.esdFactor;
    o[QStringLiteral("amountFloor")] = kAmountFloor;   // uWt = √(sWt² + amountFloor²); sWt: counting statistics alone
    QJsonArray st, wa, sk;
    for (const QString &s : r.steps) st.append(s);
    for (const auto &w : r.warnings) {
        QJsonObject wo{{QStringLiteral("id"), w.id}, {QStringLiteral("phase"), w.phase}, {QStringLiteral("what"), w.what}, {QStringLiteral("todo"), w.todo}};
        if (std::isfinite(w.limit)) wo[QStringLiteral("limitWt")] = w.limit;
        wa.append(wo);
    }
    for (const QString &s : r.skipped) sk.append(s);
    o[QStringLiteral("steps")] = st, o[QStringLiteral("warnings")] = wa, o[QStringLiteral("skipped")] = sk;
    o[QStringLiteral("singular")] = r.singular;
    return o;
}
}  // namespace

QString rietveldJson(const Rietveld &r) { return QString::fromUtf8(QJsonDocument(rietveldObject(r)).toJson(QJsonDocument::Indented)); }

QString rietveldJson(const QVector<Rietveld> &rs, const QStringList &scans) {
    QJsonArray a;
    for (int i = 0; i < rs.size(); ++i) {
        QJsonObject o = rietveldObject(rs[i]);
        o[QStringLiteral("scan")] = scans.value(i);
        a.append(o);
    }
    return QString::fromUtf8(QJsonDocument(QJsonObject{{QStringLiteral("program"), QStringLiteral("LibreXRD " LIBREXRD_VERSION)}, {QStringLiteral("content"), QStringLiteral("Rietveld refinement")},
                                                       {QStringLiteral("format"), 1}, {QStringLiteral("scans"), a}}).toJson(QJsonDocument::Indented));
}

// A poor fit without texture: refined again with preferred orientation, kept when it describes the scan clearly better.
// Foils and plates lying flat (graphite) have line intensities far from a powder's; without texture the amounts follow
// whichever lines happen to be strong, and disagree with the phase search, which corrects for texture.
Rietveld refineRietveld(const Pattern &pt, const QVector<Phase> &phases, const RietveldOptions &o) {
    Rietveld r = refineOnce(pt, phases, o);
    if (o.texture || !r.ok || !(r.gof > 3)) return r;
    RietveldOptions t = o;
    t.texture = true;
    Rietveld rt = refineOnce(pt, phases, t);
    if (!rt.ok || !(rt.rwp < 0.85 * r.rwp)) return r;
    if (!rt.converged || rt.singular || !rt.dependent.isEmpty()) {   // a better residual, but no usable result: the first fit stays
        r.warnings.push_back({QString(), QStringLiteral("A refinement with preferred orientation fitted better (Rwp %1 % → %2 %) but %3; the fit without it is kept.")
                                             .arg(r.rwp, 0, 'f', 1).arg(rt.rwp, 0, 'f', 1)
                                             .arg(rt.converged ? QStringLiteral("its parameters depend on each other") : QStringLiteral("did not settle")),
                              QStringLiteral("Grind finer, load without pressing, measure again."), QStringLiteral("texture")});
        bool limit = false;   // the retry found the texture beyond the model: the amounts without texture are not reliable either
        for (const auto &w : rt.warnings) limit = limit || w.id == QLatin1String("texture-limit");
        if (limit && r.phases.size() > 1) {
            for (RietveldPhase &ph : r.phases) ph.wt = ph.sWt = ph.uWt = NAN;
            r.warnings.push_back({QString(), QStringLiteral("No amounts: with preferred orientation the texture reaches the limit of the model, so the amounts without it are not reliable."),
                                  QStringLiteral("Grind finer, load without pressing, measure again."), QStringLiteral("texture-limit")});
        }
        return r;
    }
    rt.warnings.prepend({QString(), QStringLiteral("Refined with preferred orientation (March–Dollase), because without it the fit was poor (Rwp %1 % → %2 %). "
                                                   "The amounts depend on the texture model more than their ± says.").arg(r.rwp, 0, 'f', 1).arg(rt.rwp, 0, 'f', 1),
                         QStringLiteral("Grind finer, load without pressing, measure again."), QStringLiteral("texture")});
    return rt;
}

}  // namespace xrd
