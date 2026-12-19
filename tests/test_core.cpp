// Synthetic tests: patterns generated with known reflections, widths, background and Poisson noise.
#include "core/peaks.h"
#include "core/scan.h"

#include <QCoreApplication>
#include <QFile>
#include <QTemporaryDir>
#include <cstdio>
#include <random>

namespace {
int failures = 0;
void check(bool ok, const char *what, double a = NAN, double b = NAN) {
    if (!ok) {
        std::printf("FAIL %s (%g vs %g)\n", what, a, b);
        ++failures;
    }
}
constexpr double kPi = 3.14159265358979323846, kDeg = kPi / 180;

struct Refl { double d, height; };

// a cubic cell's reflections (allowed hkl given), Kα1 + Kα2, pseudo-Voigt with the width a crystallite size gives
xrd::Scan synthetic(const QVector<Refl> &refl, double sizeNm, double eta, unsigned seed, double bg = 200) {
    const double l1 = 1.540598, l2 = 1.544426;
    xrd::Scan s;
    s.lambda1 = l1, s.lambda2 = l2, s.ratio = 0.5;
    std::mt19937 rng(seed);
    for (double t = 10; t <= 90.0001; t += 0.02) {
        double y = bg + 300 * std::exp(-(t - 10) / 30);
        for (const Refl &r : refl) {
            const double t1 = xrd::twoTheta(r.d, l1);
            if (!std::isfinite(t1)) continue;
            // integral breadth from Scherrer, converted to FWHM for the pseudo-Voigt shape
            const double beta = 0.9 * l1 / (sizeNm * 10 * std::cos(t1 / 2 * kDeg)) / kDeg;
            const double fwhm = beta / (0.5 * (eta * kPi + (1 - eta) * std::sqrt(kPi / std::log(2.0))));
            y += r.height * xrd::pseudoVoigt(t, t1, fwhm, eta);
            y += 0.5 * r.height * xrd::pseudoVoigt(t, xrd::kAlpha2Position(t1, l1, l2), fwhm, eta);
        }
        s.tth << t;
        s.counts << double(std::poisson_distribution<int>(y)(rng));
    }
    return s;
}

void testSilicon() {
    const double a = 5.431020;   // Si, NIST SRM 640 value at 22.5 °C
    const QVector<QVector<int>> hkl{{1, 1, 1}, {2, 2, 0}, {3, 1, 1}, {4, 0, 0}, {3, 3, 1}, {4, 2, 2}};
    const QVector<double> h{10000, 6000, 3500, 900, 1300, 1700};
    QVector<Refl> refl;
    for (int k = 0; k < hkl.size(); ++k)
        refl << Refl{a / std::sqrt(double(hkl[k][0] * hkl[k][0] + hkl[k][1] * hkl[k][1] + hkl[k][2] * hkl[k][2])), h[k]};
    for (unsigned seed = 1; seed <= 10; ++seed) {
        const xrd::Pattern pt = xrd::analyse(synthetic(refl, 50, 0.6, seed));
        check(pt.peaks.size() == refl.size(), "Si: one peak per reflection, no Kα2 peaks", pt.peaks.size(), refl.size());
        for (const Refl &r : refl) {
            const double t = xrd::twoTheta(r.d, 1.540598);
            const xrd::Peak *best = nullptr;
            for (const auto &p : pt.peaks) if (!best || std::abs(p.tth - t) < std::abs(best->tth - t)) best = &p;
            check(best && std::abs(best->tth - t) < 0.01, "Si: position within 0.01°", best ? best->tth : NAN, t);
            if (!best) continue;
            check(std::abs(best->d - r.d) < 5e-4, "Si: d within 0.0005 Å", best->d, r.d);
            const auto sz = xrd::scherrer(*best, 1.540598);
            check(sz.lowerLimit && std::abs(sz.nm - 50) < 7.5, "Si: Scherrer size 50 nm within 15 % (no instrument width)", sz.nm, 50);
            if (std::abs(sz.nm - 50) >= 7.5) std::printf("  at %.2f: fwhm %.4f eta %.2f h %.0f snr %.0f\n", best->tth, best->fwhm, best->eta, best->height, best->snr);
        }
    }
}

void testWeakAndBroad() {
    // a weak reflection below the detection threshold is not reported; an amorphous hump is reported as broad
    xrd::Scan s = synthetic({{3.0, 15}, {2.0, 4000}}, 40, 0.5, 7);
    for (int i = 0; i < s.tth.size(); ++i) s.counts[i] += std::round(800 * std::exp(-0.5 * std::pow((s.tth[i] - 22) / 3, 2)));
    const xrd::Pattern pt = xrd::analyse(s);
    bool weak = false, strong = false;
    for (const auto &p : pt.peaks) weak |= std::abs(p.d - 3.0) < 0.01, strong |= std::abs(p.d - 2.0) < 0.005;
    check(!weak, "weak reflection (15 counts on ~700) not reported");
    check(strong, "strong reflection found next to a hump");
    bool hump = false;
    for (const auto &p : pt.broad) hump |= std::abs(p.tth - 22) < 1.5;
    check(hump, "amorphous hump at 22° reported as broad");
}

void testScherrerInstrument() {
    xrd::Peak p;
    p.tth = 40, p.fwhm = 0.30, p.eta = 1;   // Lorentzian: widths subtract
    const auto s = xrd::scherrer(p, 1.540598, 0.10);
    const double beta = (0.30 - 0.10) / 2 * kPi;   // integral breadth of a Lorentzian = π/2 × FWHM
    const double want = 0.9 * 1.540598 / (beta * kDeg * std::cos(20 * kDeg)) / 10;
    check(!s.lowerLimit && std::abs(s.nm - want) < 1e-6, "Scherrer with instrument width (Lorentzian)", s.nm, want);
    const auto none = xrd::scherrer(p, 1.540598, 0.30);
    check(std::isnan(none.nm), "no size when the peak is no wider than the instrument");
}

void testColumnsReader() {
    QTemporaryDir d;
    const QString f = d.filePath("s.xy");
    QFile o(f);
    o.open(QIODevice::WriteOnly);
    o.write("# 2theta intensity\n2Theta, Counts\n10.00 5\n10.02 7\n10.04 6\n");
    o.close();
    xrd::Scan s;
    QString e;
    check(xrd::readScan(f, &s, &e) && s.tth.size() == 3 && s.counts[1] == 7, "two-column file with comment and header");
    QFile z(d.filePath("empty.raw"));
    z.open(QIODevice::WriteOnly);
    z.close();
    check(!xrd::readScan(z.fileName(), &s, &e) && e.contains("empty"), "empty file refused with a reason");
    QFile r(d.filePath("cut.raw"));
    r.open(QIODevice::WriteOnly);
    r.write("RAW4.00\0\0\0\0", 11);
    r.close();
    check(!xrd::readScan(r.fileName(), &s, &e), "truncated RAW4 refused");
}
}  // namespace

int main(int argc, char **argv) {
    QCoreApplication app(argc, argv);
    testSilicon();
    testWeakAndBroad();
    testScherrerInstrument();
    testColumnsReader();
    std::printf("%s (%d failures)\n", failures ? "FAILED" : "OK", failures);
    return failures ? 1 : 0;
}
