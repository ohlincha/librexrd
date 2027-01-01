#pragma once
// Background, Kα2, peak search and fits for one powder scan.
#include "core/scan.h"
#include <cmath>

namespace xrd {

struct Peak {
    double tth = NAN;        // Kα1 position (°2θ)
    double height = NAN;     // Kα1 height above background (counts)
    double fwhm = NAN;       // Kα1 full width at half maximum (°2θ)
    double eta = NAN;        // pseudo-Voigt Lorentz fraction (0 Gauss … 1 Lorentz)
    double area = NAN;       // Kα1 integrated intensity (counts × °)
    double sigmaTth = NAN;   // standard error of the position (°)
    double snr = NAN;        // height / counting noise at the peak
    double d = NAN;          // Å (Bragg, Kα1)
    bool fitted = false;     // false: position from the search only (fit failed or not converged)
};

struct Pattern {
    Scan scan;
    double l1 = NAN, l2 = NAN, ratio = NAN;   // the wavelengths in use (file, or Cu Kα)
    QVector<double> bg;                       // background per point
    double minSnr = 5;                        // the threshold the peaks were searched with
    double noise = 1;                         // counting noise / √value: 1 for raw counts, else from the scatter (scaled data, cps)
    double noise2(double tth) const { return noise * noise / (scan.converted() ? Scan::slitFactor(tth) : 1); }   // variance / value there
    QVector<Peak> peaks;                      // reflections, in 2θ order
    QVector<Peak> broad;                      // features wider than the background window (amorphous humps)
    QStringList notes;
};

struct PeakOptions {
    double minSnr = 5;         // a peak must stand this many counting-noise σ above the background
    double bgWindow = 2.0;     // °2θ: wider features than this count as background (SNIP clipping window)
    double fitWindow = 6.0;    // fit range around a peak in FWHMs
};

Pattern analyse(const Scan &scan, const PeakOptions &o = PeakOptions());

// helpers (also used by the tests)
QVector<double> snipBackground(const QVector<double> &y, int halfWidth);
double kAlpha2Position(double tth1, double l1, double l2);   // °2θ of the Kα2 line of a Kα1 reflection
double dSpacing(double tth, double lambda);                   // Å
double twoTheta(double d, double lambda);                     // °, NaN when the reflection is out of reach
double pseudoVoigt(double x, double x0, double fwhm, double eta);   // unit height

// a series of basal reflections 00l (layered materials: clays, graphite):
// d001 from l × d(00l) over the orders found. Rational when the spread of l × d is what the position errors
// allow (χ² test); otherwise mixed layers (interstratification) or a line that does not belong.
struct Basal {
    bool ok = false;
    double d001 = NAN, sigma = NAN;   // Å, weighted mean of l × d and its error
    QVector<int> orders, peaks;       // l, and the index into Pattern::peaks of each order
    double cv = NAN;                  // % (standard deviation of l × d over its mean)
    double chi2 = NAN;                // reduced χ² of l × d about d001, from the position errors
    bool rational = false;
};
QVector<Basal> basalSeries(const Pattern &pt, double dMin = 5.0, int minOrders = 3);   // candidates from peaks with d ≥ dMin Å

// crystallite size from the integral breadth, Scherrer: τ = K λ / (β cos θ). instFwhm (°): the instrument's own
// width at that angle (NaN: unknown, then the size is a lower limit). Returns nm.
// K = 1.0 with the integral breadth (Langford & Wilson 1978: 1.0 to 1.1 for compact shapes; 0.9 belongs to the FWHM).
// Versions up to 0.3.4 used 0.9 with the integral breadth: their sizes are 10 % smaller.
inline constexpr double kScherrerK = 1.0;
// what every size is shown with: "K = 1.0, integral breadth"
inline QString scherrerBasis(double K = kScherrerK) {
    const bool oneDecimal = std::abs(K * 10 - std::round(K * 10)) < 1e-9;
    return QStringLiteral("K = %1, integral breadth").arg(K, 0, 'f', oneDecimal ? 1 : 3);
}
struct Size { double nm = NAN; bool lowerLimit = true; QString why; };
Size scherrer(const Peak &p, double lambda, double instFwhm = NAN, double K = kScherrerK);
// the sample's integral breadth (°): the instrument's removed as in scherrer(); NaN when the peak is no wider than it
double sampleBreadth(const Peak &p, double instFwhm);

}  // namespace xrd
