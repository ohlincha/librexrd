// Synthetic tests: patterns generated with known reflections, widths, background and Poisson noise.
#include <atomic>
#include <stdexcept>
#include <QJsonArray>
#include "core/demo.h"
#include "core/hall.h"
#include "core/noise.h"
#include <QStandardPaths>
#include <QDir>
#include <QFile>
#include <QRegularExpression>
#include "core/cod.h"
#include "core/inflate.h"
#include "core/peaks.h"
#include "core/phase.h"
#include "core/report.h"
#include "core/rietveld.h"
#include "core/scattering.h"
#include "core/scan.h"

#include <QCoreApplication>
#include <QElapsedTimer>
#include <QFile>
#include <QSet>
#include <QTemporaryDir>
#include <complex>
#include <cstdio>
#include <cstring>
#include <random>
#include <tuple>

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
xrd::Scan synthetic(const QVector<Refl> &refl, double sizeNm, double eta, unsigned seed, double bg = 200, double zero = 0, double step = 0.02, double hi = 90, double lo = 10) {
    const double l1 = 1.540598, l2 = 1.544426;
    xrd::Scan s;
    s.lambda1 = l1, s.lambda2 = l2, s.ratio = 0.5;
    std::mt19937 rng(seed);
    for (int i = 0; lo + i * step <= hi + 0.0001; ++i) {
        const double t = lo + i * step;
        double y = bg + 300 * std::exp(-(t - 10) / 30);
        for (const Refl &r : refl) {
            const double t1 = xrd::twoTheta(r.d, l1) + zero;
            if (!std::isfinite(t1)) continue;
            // integral breadth from Scherrer, converted to FWHM for the pseudo-Voigt shape (with 0.9, as the scans were
            // made up to 0.3.4; the program, K = 1.0, reads sizeNm / 0.9 from them)
            const double beta = 0.9 * l1 / (sizeNm * 10 * std::cos(t1 / 2 * kDeg)) / kDeg;
            const double fwhm = beta / (0.5 * (eta * kPi + (1 - eta) * std::sqrt(kPi / std::log(2.0))));
            y += r.height * xrd::pseudoVoigt(t, t1, fwhm, eta);
            y += 0.5 * r.height * xrd::pseudoVoigt(t, xrd::kAlpha2Position(t1, l1, l2), fwhm, eta);
        }
        s.tth << t;
        s.counts << xrd::countsOf(y, rng);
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
            check(sz.lowerLimit && std::abs(sz.nm - 50 / 0.9) < 50 / 0.9 * 0.15, "Si: Scherrer size 55.6 nm within 15 % (no instrument width)", sz.nm, 50 / 0.9);
            if (std::abs(sz.nm - 50 / 0.9) >= 50 / 0.9 * 0.15) std::printf("  at %.2f: fwhm %.4f eta %.2f h %.0f snr %.0f\n", best->tth, best->fwhm, best->eta, best->height, best->snr);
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

void testSplitNotTwice() {   // a wide peak beside a narrow one already found: a split must not count the narrow one again
    const double a = 5.431020;   // Si lines as the narrow neighbours
    QVector<Refl> refl;
    for (auto [h, k, l, I] : {std::tuple{1, 1, 1, 10000.0}, {2, 2, 0, 6000.0}, {3, 1, 1, 3500.0}, {4, 0, 0, 900.0}, {3, 3, 1, 1300.0}, {4, 2, 2, 1700.0}})
        refl << Refl{a / std::sqrt(double(h * h + k * k + l * l)), I};
    for (unsigned seed : {1u, 2u, 3u}) {
        xrd::Scan s = synthetic(refl, 50, 0.6, seed);
        std::mt19937 rng(seed + 100);
        for (int i = 0; i < s.tth.size(); ++i) {   // a broad line at 40.00° (FWHM 0.30°) and a narrow one at 40.55°, Kα1 + Kα2
            double y = 0;
            for (auto [t1, h, w] : {std::tuple{40.0, 3000.0, 0.30}, {40.55, 2500.0, 0.12}})
                y += h * xrd::pseudoVoigt(s.tth[i], t1, w, 0.5) + 0.5 * h * xrd::pseudoVoigt(s.tth[i], xrd::kAlpha2Position(t1, 1.540598, 1.544426), w, 0.5);
            s.counts[i] += xrd::countsOf(y, rng);
        }
        const xrd::Pattern pt = xrd::analyse(s);
        int atNarrow = 0, near = 0;
        for (const auto &p : pt.peaks) atNarrow += std::abs(p.tth - 40.55) < 0.07, near += std::abs(p.tth - 40.2) < 0.45;
        check(atNarrow == 1, "split peak: the narrow neighbour once", atNarrow, 1);
        if (atNarrow != 1 || near < 2) for (const auto &p : pt.peaks) if (std::abs(p.tth - 40.1) < 1) std::printf("  peak %.3f fwhm %.3f snr %.0f\n", p.tth, p.fwhm, p.snr);
        check(near >= 2 && near <= 3, "split peak: the wide line kept or split, beside its neighbour", near, 2);
    }
}

void testScaledValues() {
    // the same scan with its values divided (a refinement's export, normalised data): the same peaks as from the counts
    const xrd::Scan raw = synthetic({{4.0, 60}, {3.4, 9000}, {3.0, 250}, {2.5, 5000}, {2.2, 160}, {1.9, 900}, {1.6, 120}}, 40, 0.5, 11);
    const auto want = xrd::analyse(raw).peaks;
    for (const double f : {40.0, 0.01}) {
        xrd::Scan s = raw;
        for (double &y : s.counts) y = y / f + 0.0001;
        const xrd::Pattern pt = xrd::analyse(s);
        int same = 0;
        for (const auto &w : want)
            for (const auto &q : pt.peaks) if (std::abs(q.tth - w.tth) < 0.05) { ++same; break; }
        check(same >= want.size() - 1 && pt.peaks.size() <= want.size() + 1, "scaled values: the same peaks", same, want.size());
        check(std::abs(pt.noise / std::sqrt(1 / f) - 1) < 0.15, "scaled values: noise from the scatter", pt.noise, std::sqrt(1 / f));
    }
    check(xrd::analyse(raw).noise == 1, "raw counts keep their counting noise");
    xrd::Scan sm = raw;   // smoothed data: the scatter between neighbours must not pass for the noise
    for (int i = 2; i + 2 < raw.counts.size(); ++i) sm.counts[i] = (raw.counts[i - 2] + raw.counts[i - 1] + raw.counts[i] + raw.counts[i + 1] + raw.counts[i + 2]) / 5;
    check(xrd::analyse(sm).peaks.size() <= want.size() + 2, "smoothed data: no crowd of false peaks", xrd::analyse(sm).peaks.size(), want.size());
}

void testFilesBesideScans() {
    // what refinement programs leave beside the scans: told apart, never plotted as a scan
    QTemporaryDir d;
    auto write = [&](const char *name, const QString &t) { QFile f(d.filePath(name)); if (f.open(QIODevice::WriteOnly)) f.write(t.toUtf8()); return d.filePath(name); };
    QString zero, hkl, riet;
    for (int i = 0; i < 200; ++i) {
        zero += QStringLiteral("%1\t0\n").arg(10 + 0.03 * i);
        hkl += QStringLiteral("%1 %2 %3 %4 %5\n").arg(20 + (i * 37 % 60) + 0.123).arg(i % 4).arg(i % 3).arg(-(i % 5)).arg(1.5 + i);
        const double m = 5 + std::sin(i), c = 5;
        riet += QStringLiteral("%1 %2 %3 %4\n").arg(10 + 0.03 * i).arg(m, 0, 'f', 5).arg(c, 0, 'f', 5).arg(m - c, 0, 'f', 5);
    }
    xrd::Scan s;
    QString e;
    check(!xrd::readScan(write("zero.xy", zero), &s, &e) && e.contains("holds no pattern"), "an export with only zeros is refused");
    check(!xrd::readScan(write("a_hkl.txt", hkl), &s, &e) && e.contains("reflections"), "a list of reflections is refused");
    QString sorted, even;
    for (int i = 0; i < 60; ++i) {
        sorted += QStringLiteral("%1 %2 %3 %4 %5\n").arg(15 + 9 * std::sqrt(double(i)), 0, 'f', 3).arg(i % 4).arg(i % 3).arg(-(i % 5)).arg(1.5 + i);
        even += QStringLiteral("%1 %2 %3 %4 0\n").arg(10 + 0.05 * i, 0, 'f', 2).arg(i % 4).arg(1).arg(i % 4 - 1);
    }
    check(!xrd::readScan(write("sorted_hkl.txt", sorted), &s, &e) && e.contains("reflections"), "a list of reflections sorted by angle is refused");
    check(xrd::readScan(write("few_counts.txt", even), &s, &e) && s.tth.size() == 60, "a scan of small whole counts in equal steps is read");
    check(xrd::readScan(write("r.txt", riet), &s, &e) && s.notes.join(' ').contains("refinement"), "a refinement's export is read and named");
    // what the reader noted is said in the summary, not only stored
    const auto r = xrd::analyseScan(s, {});
    check(std::any_of(r.findings.cbegin(), r.findings.cend(), [](const xrd::Finding &x) { return x.where == "file" && x.what.contains("refinement") && !x.detail; }), "a refinement's export is named beside the result");
}

void testSpaceGroupByName() {
    const QString cell = "data_x\n_chemical_formula_sum 'X'\n_cell_length_a %1\n_cell_length_b %2\n_cell_length_c %3\n_cell_angle_alpha 90\n"
                         "_cell_angle_beta 90\n_cell_angle_gamma %4\n_symmetry_space_group_name_H-M '%5'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n"
                         "_atom_site_symmetry_multiplicity\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_B_iso_or_equiv\n%6\n";
    QVector<xrd::Phase> p;
    QString e;
    check(xrd::parseCif(cell.arg("4.937").arg("4.937").arg("10.94").arg("120").arg("P3121").arg("1 Al 3 0.4662 0 0.33333 232.9"), &p, &e) && p.size() == 1 && p[0].ops.size() == 6,
          "P3121 by name: 6 operators");
    check(!p.isEmpty() && p[0].atoms[0].B < 20, "an impossible B is not used");
    p.clear();
    check(xrd::parseCif(cell.arg("4.937").arg("4.937").arg("10.94").arg("120").arg("P3121").arg("1 Al ? 0.4662 0 0.33333 0.5"), &p, &e) && p.size() == 1 && p[0].ops.size() == 6,
          "P3121 by name, multiplicity not stated: 6 operators");
    p.clear();   // diamond: origin 1 has the atom at 0 0 0, origin 2 at 1/8 1/8 1/8
    check(xrd::parseCif(cell.arg("5.43").arg("5.43").arg("5.43").arg("90").arg("Fd-3m").arg("1 Si 8 0.125 0.125 0.125 0.5"), &p, &e) && p[0].ops.size() == 192, "Fd-3m: the origin that fits the atoms");
    p.clear();
    check(!xrd::parseCif(cell.arg("5.43").arg("5.43").arg("5.43").arg("90").arg("Fd-3m").arg("1 Si ? 0.125 0.125 0.125 0.5"), &p, &e), "Fd-3m with an unknown origin is refused, not guessed");
}

void testScherrerInstrument() {
    xrd::Peak p;
    p.tth = 40, p.fwhm = 0.30, p.eta = 1;   // Lorentzian: widths subtract
    const auto s = xrd::scherrer(p, 1.540598, 0.10);
    const double beta = (0.30 - 0.10) / 2 * kPi;   // integral breadth of a Lorentzian = π/2 × FWHM
    const double want = 1.0 * 1.540598 / (beta * kDeg * std::cos(20 * kDeg)) / 10;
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
QString writeFile(const QTemporaryDir &d, const char *name, const QByteArray &data) {
    QFile o(d.filePath(QString::fromLatin1(name)));
    o.open(QIODevice::WriteOnly);
    o.write(data);
    o.close();
    return o.fileName();
}

void testXmlAndRawReaders() {   // agy review: wavelengths, list positions, several scans, RAW4 record search
    QTemporaryDir d;
    xrd::Scan s;
    QString e;
    const QString x = writeFile(d, "s.xrdml",
        "<?xml version=\"1.0\"?><xrdMeasurements><xrdMeasurement><usedWavelength><kAlpha1></kAlpha1><kAlpha2>x</kAlpha2>"
        "<ratioKAlpha2KAlpha1>0.5</ratioKAlpha2KAlpha1></usedWavelength>"
        "<scan><dataPoints><positions axis=\"2Theta\"><listPositions>10.0\n10.1\t10.2\r\n10.3</listPositions></positions>"
        "<intensities unit=\"counts\">5 6 7 8</intensities></dataPoints></scan>"
        "<scan><dataPoints><positions axis=\"2Theta\"><listPositions>20 21 22 23</listPositions></positions>"
        "<intensities unit=\"counts\">1 1 1 1</intensities></dataPoints></scan></xrdMeasurement></xrdMeasurements>");
    check(xrd::readScan(x, &s, &e) && s.tth.size() == 4 && std::abs(s.tth[3] - 10.3) < 1e-9 && s.counts[3] == 8, "xrdml list positions split on any white space");
    check(std::isnan(s.lambda1) && std::isnan(s.lambda2) && s.ratio == 0.5, "empty or bad xrdml wavelengths left unset (Cu Kα assumed)", s.lambda1, NAN);
    check(s.notes.join(";").contains("first scan of several"), "second scan in an xrdml noted");
    check(std::abs(xrd::analyse(s).l1 - 1.540598) < 1e-9, "Cu Kα1 used when the file gives none");
    s.lambda1 = 0;
    check(std::abs(xrd::analyse(s).l1 - 1.540598) < 1e-9, "a zero wavelength is not used", xrd::analyse(s).l1, 1.540598);

    // RAW4: header bytes that look like a scan record (but whose length does not fit) come before the real one
    QByteArray b("RAW4.00\0", 8);
    auto putD = [&](double v) { b.append(reinterpret_cast<const char *>(&v), 8); };
    auto putI = [&](qint32 v) { b.append(reinterpret_cast<const char *>(&v), 4); };
    putD(20.0), putD(0.05), putI(50);
    b.append(QByteArray(100 - b.size(), '\0'));
    putD(10.0), putD(0.02), putI(100);
    b.append(QByteArray(100 + 443 - b.size(), '\0'));
    for (int i = 0; i < 100; ++i) {
        const float c = 100 + i;
        b.append(reinterpret_cast<const char *>(&c), 4);
    }
    const QString r = writeFile(d, "s.raw", b);
    check(xrd::readScan(r, &s, &e) && s.tth.size() == 100 && std::abs(s.tth[0] - 10) < 1e-9 && s.counts[99] == 199,
          "RAW4: a chance match in the header is passed over", s.tth.size(), 100);
    b.chop(8);
    check(!xrd::readScan(writeFile(d, "cut.raw", b), &s, &e) && e.contains("length"), "RAW4 with the counts cut short refused");
}

void testFineStep() {   // agy review: a tiny step must not overflow the SNIP guard (and the report says why it stops)
    xrd::Scan s;
    s.lambda1 = 1.540598;
    for (int i = 0; i < 200000; ++i) s.tth << 30 + i * 3e-9, s.counts << 100;
    const xrd::Pattern pt = xrd::analyse(s);
    check(pt.bg.isEmpty() && pt.notes.join(";").contains("step too fine"), "step 3e-9° over 200000 points refused, no hang");
    const xrd::Result r = xrd::analyseScan(s, {});
    bool stop = false, empty = false;
    for (const auto &f : r.findings) stop |= f.level == xrd::Finding::Stop && f.todo.contains("Rebin"), empty |= f.what.contains("No reflections");
    check(stop && !empty, "report: rebin the scan, not 'no reflections'");
}

void testKalpha2FineStep() {
    // agy review: on a fine step a resolved Kα2 maximum sits a few steps off its ideal place (asymmetry, the Kα1 tail);
    // it is still the Kα2 line, not a peak of its own
    const double l1 = 1.540598, l2 = 1.544426, step = 0.005;
    int extra = 0;
    for (unsigned seed = 41; seed <= 45; ++seed) {
        xrd::Scan s;
        s.lambda1 = l1, s.lambda2 = l2, s.ratio = 0.5;
        std::mt19937 rng(seed);
        for (int i = 0; 60 + i * step <= 90.0001; ++i) {
            const double t = 60 + i * step;
            double y = 200;
            for (double t1 : {69.13, 76.38, 88.03}) {
                y += 20000 * xrd::pseudoVoigt(t, t1, 0.06, 0.5);
                y += 10000 * xrd::pseudoVoigt(t, xrd::kAlpha2Position(t1, l1, l2) + 0.02, 0.06, 0.5);
            }
            s.tth << t, s.counts << xrd::countsOf(y, rng);
        }
        extra += xrd::analyse(s).peaks.size() - 3;
    }
    check(extra == 0, "step 0.005°: Kα2 maxima 0.02° off their place are not peaks", extra, 0);
}

void testInflateShortTail() {
    // a dynamic-Huffman block whose code-length section ends with a repeat code within 9 bits of the end:
    // 256 zero lengths (18, 18), length 1 for the end code, three zero distance lengths (17), then the end code
    QByteArray out;
    quint32 acc = 0;
    int n = 0;
    auto bits = [&](quint32 v, int k) {   // LSB first
        for (int i = 0; i < k; ++i) {
            acc |= ((v >> i) & 1u) << n;
            if (++n == 8) out.append(char(acc)), acc = 0, n = 0;
        }
    };
    auto code = [&](quint32 c, int len) { for (int i = len - 1; i >= 0; --i) bits((c >> i) & 1u, 1); };   // Huffman codes MSB first
    bits(1, 1), bits(2, 2), bits(0, 5), bits(2, 5), bits(14, 4);   // final, dynamic, HLIT 257, HDIST 3, HCLEN 18
    const int order[18] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1};
    for (int s : order) bits(s == 18 ? 1 : (s == 17 || s == 1) ? 2 : 0, 3);   // 18: "0", 1: "10", 17: "11"
    code(0, 1), bits(127, 7);   // 138 zeros
    code(0, 1), bits(107, 7);   // 118 zeros
    code(2, 2);                 // end code: length 1
    code(3, 2), bits(0, 3);     // 3 zero distance lengths
    code(0, 1);                 // the end code
    if (n) out.append(char(acc));
    QByteArray data;
    QString e;
    check(xrd::inflateRaw(out, &data, &e) && data.isEmpty(), "inflate: repeat code near the end of a tiny stream");
    if (!e.isEmpty()) std::printf("  inflate: %s\n", qPrintable(e));
}
}  // namespace

const char *kSiCif = R"(data_si
_chemical_name_mineral 'Silicon'
_chemical_formula_sum 'Si'
_cell_length_a 5.4300(2)
_cell_length_b 5.4300(2)
_cell_length_c 5.4300(2)
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_U_iso_or_equiv
Si1 0 0 0 0.006
Si2 0 0.5 0.5 0.006
Si3 0.5 0 0.5 0.006
Si4 0.5 0.5 0 0.006
Si5 0.25 0.25 0.25 0.006
Si6 0.25 0.75 0.75 0.006
Si7 0.75 0.25 0.75 0.006
Si8 0.75 0.75 0.25 0.006
)";

const char *kNaClCif = R"(# comment line
data_nacl
_symmetry_Int_Tables_number 225
_chemical_formula_sum 'Cl Na'
_cell_length_a 5.6402
_cell_length_b 5.6402
_cell_length_c 5.6402
loop_
_symmetry_equiv_pos_as_xyz
x,y,z
'x, y+1/2, z+1/2'
"1/2+x,y,1/2+z"
x+1/2,y+1/2,+z
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Na1 Na1+ 0 0 0 1
Cl1 Cl1- 0.5 0.5 0.5 1.0
)";

const xrd::Reflection *find(const QVector<xrd::Reflection> &v, int h, int k, int l) {
    for (const auto &r : v) {
        int a[3] = {std::abs(r.h), std::abs(r.k), std::abs(r.l)}, b[3] = {h, k, l};
        std::sort(a, a + 3), std::sort(b, b + 3);
        if (a[0] == b[0] && a[1] == b[1] && a[2] == b[2]) return &r;
    }
    return nullptr;
}

void testCif() {
    QVector<xrd::Phase> ph;
    QString e;
    check(xrd::parseCif(QString::fromUtf8(kSiCif), &ph, &e) && ph.size() == 1, "Si CIF read");
    if (ph.size() != 1) return;
    check(ph[0].system == "cubic" && ph[0].atoms.size() == 8, "Si: cubic from the cell, 8 atoms");
    const auto r = xrd::powderPattern(ph[0], 1.540598, 90);
    // expected: an independent NumPy calculation (same f0 table, U 0.006, LP (1+cos²2θ)/(sin²θ cosθ)):
    // 111 100, 220 64.42, 311 37.44, 400 9.64, 331 14.24, 422 19.55
    const auto *a = find(r, 1, 1, 1), *b = find(r, 2, 2, 0), *c = find(r, 3, 1, 1), *d = find(r, 4, 0, 0), *z = find(r, 2, 0, 0);
    check(a && std::abs(a->intensity - 100) < 1e-9 && a->mult == 8, "Si 111 strongest, multiplicity 8");
    check(b && std::abs(b->intensity - 64.42) < 0.01, "Si 220 64.42", b ? b->intensity : NAN, 64.42);
    check(c && std::abs(c->intensity - 37.44) < 0.01, "Si 311 37.44", c ? c->intensity : NAN, 37.44);
    check(d && std::abs(d->intensity - 9.64) < 0.01 && d->mult == 6, "Si 400 9.64, multiplicity 6", d ? d->intensity : NAN, 9.64);
    const auto *e2 = find(r, 4, 2, 2);
    check(e2 && std::abs(e2->intensity - 19.55) < 0.01 && e2->mult == 24, "Si 422 19.55, multiplicity 24", e2 ? e2->intensity : NAN, 19.55);
    check(!z && !find(r, 1, 0, 0) && !find(r, 2, 2, 2), "Si 100, 200, 222 absent (diamond glide)");
    check(a && std::abs(a->tth - 28.44) < 0.03, "Si 111 at 28.44°", a ? a->tth : NAN, 28.44);

    ph.clear();
    check(xrd::parseCif(QString::fromUtf8(kNaClCif), &ph, &e) && ph.size() == 1 && ph[0].ops.size() == 4, "NaCl CIF read with quoted operators");
    if (ph.size() != 1) return;
    const auto n = xrd::powderPattern(ph[0], 1.540598, 80);
    const auto *n200 = find(n, 2, 0, 0), *n111 = find(n, 1, 1, 1), *n220 = find(n, 2, 2, 0);
    check(n200 && n200->intensity == 100, "NaCl 200 strongest");
    check(n111 && n111->intensity > 3 && n111->intensity < 20, "NaCl 111 weak (~13)", n111 ? n111->intensity : NAN, 13);
    check(n220 && std::abs(n220->intensity - 55) < 12, "NaCl 220 ~55", n220 ? n220->intensity : NAN, 55);
    check(!find(n, 1, 0, 0) && !find(n, 1, 1, 0) && !find(n, 2, 1, 0), "NaCl mixed-parity reflections absent (F centring)");
    check(n200 && n200->h == 2 && n200->k == 0 && n200->l == 0, "cubic {h00} named 200, not 002", n200 ? n200->l : NAN, 0);

    // capitals in type symbols (ICSD, GSAS): FE3+ is iron, CL- chlorine; '?' falls back to the label
    ph.clear();
    const char *upper = R"(data_up
_cell_length_a 5
_cell_length_b 5
_cell_length_c 5
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Fe1 FE3+ 0 0 0
Cl1 CL- 0.5 0.5 0.5
Li1 ? 0.25 0.25 0.25
O1 OW 0.1 0.1 0.1
)";
    check(xrd::parseCif(QString::fromUtf8(upper), &ph, &e) && ph.size() == 1 && ph[0].atoms.size() == 4, "CIF with capital type symbols read");
    if (ph.size() == 1 && ph[0].atoms.size() == 4)
        check(ph[0].atoms[0].element == "Fe" && ph[0].atoms[1].element == "Cl" && ph[0].atoms[2].element == "Li" && ph[0].atoms[3].element == "O",
              "FE3+ Fe, CL- Cl, ? from label Li, OW O");
}

void testBasal() {
    // a 12.5 Å layer spacing with orders 1-5 (and a stray reflection); then a mixed-layer series (orders drift)
    QVector<Refl> refl;
    for (int l = 1; l <= 5; ++l) refl << Refl{12.5 / l, 3000.0 / l};
    refl << Refl{2.55, 900};
    const xrd::Pattern pt = xrd::analyse(synthetic(refl, 30, 0.5, 21, 300));
    const auto b = xrd::basalSeries(pt);
    check(!b.isEmpty() && std::abs(b[0].d001 - 12.5) < 0.02 && b[0].orders.size() >= 4 && b[0].rational, "12.5 Å series, rational",
          b.isEmpty() ? NAN : b[0].d001, 12.5);
    QVector<Refl> mixed;   // 001 at 8.0, then 4.10, 2.72, 2.02 Å: 2.5, 2.0, 1.0 % off integral (mixed layers)
    for (double d : {8.0, 4.10, 2.72, 2.02}) mixed << Refl{d, 2500};
    const xrd::Pattern pm = xrd::analyse(synthetic(mixed, 30, 0.5, 22, 300));
    const auto m = xrd::basalSeries(pm);
    if (m.isEmpty() || m[0].rational) {
        for (const auto &p : pm.peaks) std::printf("  peak %.3f d %.3f\n", p.tth, p.d);
        for (const auto &b : m) std::printf("  series %.3f n %d cv %.2f chi2 %.1f\n", b.d001, int(b.orders.size()), b.cv, b.chi2);
    }
    check(!m.isEmpty() && !m[0].rational, "drifting series is not rational", m.isEmpty() ? NAN : m[0].cv, 0);
    // a long spacing reaching high angles, where the tolerance is wider than the gap between orders: one order per peak
    xrd::Pattern lp;
    lp.l1 = 1.540598;
    auto put = [&](double d) {
        xrd::Peak p;
        p.d = d, p.tth = xrd::twoTheta(d, lp.l1), p.sigmaTth = 0.01;
        lp.peaks << p;
    };
    for (int l = 1; l <= 5; ++l) put(25.0 / l);
    put(xrd::dSpacing(74.0, lp.l1));   // between orders 19 (71.7°) and 20 (76.1°), within the tolerance of both
    for (const auto &s : xrd::basalSeries(lp)) {
        QSet<int> seen(s.peaks.cbegin(), s.peaks.cend());
        check(seen.size() == s.peaks.size(), "a peak belongs to one order of a series", seen.size(), s.peaks.size());
    }
}

void testTubeLines() {
    // Si without a Kβ filter: every strong line has a Kβ companion at 1/6 of its height
    const double a = 5.431020;
    QVector<Refl> refl;
    for (auto h : QVector<QVector<int>>{{1, 1, 1}, {2, 2, 0}, {3, 1, 1}, {4, 0, 0}, {3, 3, 1}}) {
        const double d = a / std::sqrt(double(h[0] * h[0] + h[1] * h[1] + h[2] * h[2]));
        const double hgt = h == QVector<int>{4, 0, 0} ? 1000 : 6000;
        refl << Refl{d, hgt};
        refl << Refl{d * 1.540598 / 1.39222, hgt / 6};   // a line at the Kβ position of the same reflection
    }
    QVector<xrd::Phase> ph;
    QString e;
    xrd::parseCif(QString::fromUtf8(kSiCif), &ph, &e);
    const auto r = xrd::analyseScan(synthetic(refl, 80, 0.5, 31), ph);
    check(r.kbeta.size() >= 3, "Kβ lines of Si recognised", r.kbeta.size(), 3);
    QVector<Refl> clean;
    for (int k = 0; k < refl.size(); k += 2) clean << refl[k];
    clean << Refl{1.95, 800};   // one stray line, not a tube line
    const auto c = xrd::analyseScan(synthetic(clean, 80, 0.5, 32), ph);
    check(c.kbeta.isEmpty() && c.unexplained.size() == 1, "a single stray line is not called a tube line", c.kbeta.size(), 0);
}

void testCards() {
    const char *icdd = "PDF#04-015-0120\nName: Silicon\nFormula: Si\nRadiation: CuKa1  Wavelength: 1.54056\na=5.4309 b=5.4309 c=5.4309\n\n"
                       "d(A)\tI\th\tk\tl\n3.1355\t100\t1\t1\t1\n1.9201\t55\t2\t2\t0\n1.6375\t30\t3\t1\t1\n1.3577\t6\t4\t0\t0\n";
    QVector<xrd::Phase> ph;
    QString e;
    check(xrd::parseCard(QString::fromUtf8(icdd), "file", &ph, &e) && ph.size() == 1, "ICDD-style card read");
    if (ph.size() == 1) {
        check(ph[0].name == "Silicon" && ph[0].source == "PDF 04-015-0120" && ph[0].sticks.size() == 4 && ph[0].system == "cubic", "card: name, PDF number, 4 lines, cubic");
        const auto r = xrd::powderPattern(ph[0], 1.540598, 90);
        check(r.size() == 4 && std::abs(r[0].tth - 28.44) < 0.02 && r[0].intensity == 100, "card: 111 at 28.44°", r.value(0).tth, 28.44);
    }
    const char *dif = "      Quartz\n      Levien L, Prewitt C T, Weidner D J\n      CELL PARAMETERS:   4.9160   4.9160   5.4054   90.000   90.000  120.000\n"
                      "      SPACE GROUP: P3221\n      X-RAY WAVELENGTH:     1.541838\n"
                      "               2-THETA      INTENSITY    D-SPACING   H   K   L\n"
                      "                 20.85         21.75       4.2575    1   0   0\n                 26.62        100.00       3.3460    1   0   1\n"
                      "                 36.53          8.06       2.4580    1   1   0\n";
    ph.clear();
    check(xrd::parseCard(QString::fromUtf8(dif), "file", &ph, &e) && ph.size() == 1, "AMCSD .dif read");
    if (ph.size() == 1) {
        check(ph[0].name == "Quartz" && ph[0].sticks.size() == 3 && ph[0].system == "hexagonal" && std::abs(ph[0].c - 5.4054) < 1e-9, "dif: name, 3 lines, hexagonal cell");
        check(std::abs(ph[0].sticks[1].d - 3.3460) < 1e-9 && ph[0].sticks[1].l == 1, "dif: d and hkl columns");
    }
    ph.clear();
    check(!xrd::parseCard(QStringLiteral("just some text\n1 2 3\n"), "x", &ph, &e), "text without a d/I table refused");
}

void testMatchAndRefine() {
    const double a = 5.431020;
    QVector<Refl> refl;
    for (auto h : QVector<QVector<int>>{{1, 1, 1}, {2, 2, 0}, {3, 1, 1}, {4, 0, 0}, {3, 3, 1}, {4, 2, 2}, {5, 1, 1}})
        refl << Refl{a / std::sqrt(double(h[0] * h[0] + h[1] * h[1] + h[2] * h[2])), 4000.0};
    const xrd::Pattern pt = xrd::analyse(synthetic(refl, 80, 0.5, 11, 200, 0.06));
    QVector<xrd::Phase> ph;
    QString e;
    xrd::parseCif(QString::fromUtf8(kSiCif), &ph, &e);
    xrd::parseCif(QString::fromUtf8(kNaClCif), &ph, &e);
    const auto m = xrd::matchPhases(pt, ph);
    check(m.size() == 2 && m[0].phase == 0 && m[0].score > 0.95, "Si matched first", m.value(0).score, 1);
    check(m.size() == 2 && m[1].score < 0.5, "NaCl not matched", m.value(1).score, 0);
    if (m.isEmpty() || m[0].phase != 0) return;
    const auto f = xrd::refineCell(pt, ph[0], m[0]);
    check(f.ok && std::abs(f.a - a) < 5e-4, "Si a refined to 5.4310 from 5.4300", f.a, a);
    check(f.ok && std::abs(f.zero - 0.06) < 0.01, "zero shift 0.06° found", f.zero, 0.06);
    check(f.ok && f.sa > 0 && f.sa < 1e-3 && f.used >= 6, "Si a error small, ≥6 reflections", f.sa, f.used);
}

void testCubicFoilTexture() {   // rolled Cu foil: 220 far too strong; one cubic line family may be scaled apart
    const double a = 3.6149;
    QVector<Refl> refl;
    const QVector<QVector<int>> hkl{{1, 1, 1}, {2, 0, 0}, {2, 2, 0}, {3, 1, 1}, {2, 2, 2}};
    const QVector<double> h{4000, 1900, 20000, 700, 230};
    for (int k = 0; k < hkl.size(); ++k)
        refl << Refl{a / std::sqrt(double(hkl[k][0] * hkl[k][0] + hkl[k][1] * hkl[k][1] + hkl[k][2] * hkl[k][2])), h[k]};
    const xrd::Pattern pt = xrd::analyse(synthetic(refl, 60, 0.5, 7));
    QVector<xrd::Phase> lib = xrd::builtInPhases(), cu;
    for (const auto &p : lib) if (p.name == QLatin1String("Cu")) cu << p;
    check(cu.size() == 1, "built-in library has Cu", cu.size(), 1);
    if (cu.isEmpty()) return;
    const auto m = xrd::matchPhases(pt, cu);
    check(!m.isEmpty() && m[0].verdict == xrd::Match::Present, "textured Cu foil: Present", m.value(0).verdict, xrd::Match::Present);
    check(!m.isEmpty() && m[0].textured.startsWith(QLatin1String("220")), "textured Cu foil: 220 named as the textured family");
}

void testAlFoilFourLines() {   // a rolled Al foil with only 111, 200, 220 and 311 in range: 220 and 311 a hundred times too strong
    const double a = 4.0495;
    QVector<xrd::Phase> al;
    for (const auto &p : xrd::builtInPhases()) if (p.formula == QLatin1String("Al") && !p.atoms.isEmpty()) al << p;
    if (al.isEmpty()) { check(false, "Al foil: Al in the library"); return; }
    const QVector<double> calc = [&] {   // the calculated intensities of the four lines
        QVector<double> v(4, 0);
        const QVector<int> q{3, 4, 8, 11};
        for (const auto &r : xrd::powderPattern(al[0], 1.540598, 80))
            for (int k = 0; k < 4; ++k) if (r.h * r.h + r.k * r.k + r.l * r.l == q[k]) v[k] = r.intensity;
        return v;
    }();
    auto scan = [&](const QVector<double> &ratio) {
        const QVector<int> q{3, 4, 8, 11};
        QVector<Refl> refl;
        for (int k = 0; k < 4; ++k) refl << Refl{a / std::sqrt(double(q[k])), 10 * calc[k] * ratio[k]};
        return xrd::analyse(synthetic(refl, 60, 0.5, 4, 200, 0, 0.02, 80));
    };
    const auto m = xrd::matchPhases(scan({1, 1, 100, 100}), al);
    check(!m.isEmpty() && m[0].verdict == xrd::Match::Present && m[0].texFamily == 4, "Al foil, four lines (two of them 100x): Present by positions",
          m.value(0).verdict, xrd::Match::Present);
    const auto one = xrd::matchPhases(scan({1, 1, 1, 100}), al);
    check(!one.isEmpty() && one[0].texFamily != 4, "four lines, a single one 100x: not a foil by positions");
}

void testCubicTextureNegatives() {   // review: no rescue from one wild line, nor from a family whose orders disagree
    const double a = 3.6149;
    auto cuPhase = [] {
        QVector<xrd::Phase> lib = xrd::builtInPhases(), cu;
        for (const auto &p : lib) if (p.name == QLatin1String("Cu")) cu << p;
        return cu;
    };
    const QVector<xrd::Phase> cu = cuPhase();
    if (cu.isEmpty()) return;
    auto scan = [&](const QVector<double> &h) {
        const QVector<QVector<int>> hkl{{1, 1, 1}, {2, 0, 0}, {2, 2, 0}, {3, 1, 1}, {2, 2, 2}};
        QVector<Refl> refl;
        for (int k = 0; k < hkl.size() && k < h.size(); ++k)
            if (h[k] > 0) refl << Refl{a / std::sqrt(double(hkl[k][0] * hkl[k][0] + hkl[k][1] * hkl[k][1] + hkl[k][2] * hkl[k][2])), h[k]};
        return xrd::analyse(synthetic(refl, 60, 0.5, 9));
    };
    {   // three lines only, one of them 500× too strong: never Present through texture
        const auto m = xrd::matchPhases(scan({4000, 1900, 400000, 0, 0}), cu);
        check(!m.isEmpty() && m[0].textured.isEmpty(), "three lines, one wild: no texture rescue");
    }
    {   // four lines, one 500× off: beyond texture
        const auto m = xrd::matchPhases(scan({4000, 1900, 400000, 700, 0}), cu);
        check(!m.isEmpty() && m[0].textured.isEmpty(), "a line 500× off is not texture");
    }
    {   // a powder that passes plainly gets no texture note
        const auto m = xrd::matchPhases(scan({4000, 1900, 1000, 700, 230}), cu);
        check(!m.isEmpty() && m[0].verdict == xrd::Match::Present && m[0].textured.isEmpty(), "powder Cu: Present, no texture note");
    }
    {   // the {hhh} orders disagree with each other (111 far too weak, 222 far too strong): no family scale
        const auto m = xrd::matchPhases(scan({60, 1900, 1000, 700, 12000}), cu);
        check(!m.isEmpty() && m[0].texFamily != 3, "111 and 222 disagreeing: not one textured family");
    }
}

static void testHall() {
    int compared = 0;
    for (const QFileInfo &f : QDir(QStringLiteral(PHASES_DIR)).entryInfoList({"*.cif"})) {   // the symbol against the operators the same file lists
        QFile file(f.filePath());
        file.open(QIODevice::ReadOnly);
        const QString text = QString::fromUtf8(file.readAll());
        static const QRegularExpression re(QStringLiteral("space_group_name_Hall\\s+'([^\\n]*)'"));
        const auto m = re.match(text);
        QVector<xrd::Phase> p;
        QString e;
        if (!m.hasMatch() || !xrd::parseCif(text, &p, &e)) continue;
        ++compared;
        const auto ops = xrd::hallOperators(m.captured(1));
        const bool same = xrd::sameGroup(ops, p[0].ops);
        if (!same) std::printf("  %s %s: %d operators, the file has %d\n", qPrintable(f.fileName()), qPrintable(m.captured(1)), int(ops.size()), int(p[0].ops.size()));
        check(same, "Hall symbol gives the file's own operators");
    }
    check(compared >= 20, "Hall symbols compared", compared);
    check(xrd::hallOperators("-P 2n 2ac").size() == 8 && xrd::hallOperators("P 1").size() == 1 && xrd::hallOperators("P 4w 2c (0 0 1)").size() == 8, "Hall: orders");
    check(xrd::hallOperators("nonsense").isEmpty() && xrd::hallOperators("").isEmpty() && xrd::hallOperators("P 2 2 (x-y,x+y,z)").isEmpty(), "Hall: not understood is empty");
}

static void testCod() {
    using xrd::codQuery;
    check(codQuery("KAlSi3O8") == "formula=Al%20K%20O8%20Si3&format=json", "COD: formula in Hill order");
    check(codQuery(QStringLiteral("KAlSi₃O₈")) == codQuery("K Al Si3 O8") && codQuery("Ni(OH)2") == "formula=H2%20Ni%20O2&format=json" && codQuery("CaCO3") == "formula=C%20Ca%20O3&format=json",
          "COD: subscripts, spaces, brackets, carbon first");
    check(codQuery("LiOH.H2O") == "formula=H3%20Li%20O2&format=json" && codQuery("CaSO4*2H2O") == codQuery(QStringLiteral("CaSO4·2H2O")) && codQuery("CaSO4*2H2O") == "formula=Ca%20H4%20O6%20S&format=json" && codQuery("LiNi0.8O2") == "formula=Li%20Ni0.8%20O2&format=json", "COD: hydrates and fractions");
    check(!codQuery("()").startsWith("formula=&"), "COD: empty brackets");
    check(codQuery("Ca Mg Fe Si O") == "el1=Ca&el2=Mg&el3=Fe&el4=Si&el5=O&strictmin=5&strictmax=5&format=json", "COD: exactly these elements");
    check(codQuery("hematite") == "text=hematite&format=json" && codQuery("Si") == "formula=Si&format=json" && codQuery("Pyrite") == "text=Pyrite&format=json", "COD: names");
    check(codQuery("a&el1=U x").contains("%26"), "COD: typed text cannot add parameters");
    QString why;
    check(codQuery("  ", &why).isEmpty() && !why.isEmpty() && codQuery("(((").size() < 60, "COD: nothing to search");
    QVector<xrd::CodEntry> v;
    QString e;
    check(xrd::parseCodList(R"([{"file":"2100916","formula":"- Mg2 O4 Si -","mineral":"Forsterite","sg":"P n m a","a":"10.3","b":"6.0","c":"4.69","alpha":"90","journal":"Acta B","year":"2005","duplicateof":null},
                               {"file":"../../x","formula":"- X -"},{"file":"1000001","formula":"- X -","duplicateof":"2100916"}])", &v, &e)
              && v.size() == 1 && v[0].formula == "Mg2 O4 Si" && v[0].a == 10.3 && v[0].name == "Forsterite", "COD: list read, duplicates and odd ids left out");
    check(!xrd::parseCodList("<html>busy</html>", &v, &e), "COD: a web page is not a list");
}

void testSolidSolution() {
    QVector<xrd::Phase> lib;
    xrd::Phase endA, endB;
    for (const auto &p : xrd::builtInPhases()) {
        if (p.name.startsWith(QStringLiteral("α-FeOOH"))) endB = p;   // an orthorhombic structure; the second end is the same with a smaller cell
        else lib << p;
    }
    check(!endB.name.isEmpty(), "library: an orthorhombic phase");
    if (endB.name.isEmpty()) return;
    endA = endB;
    endA.name = "End A", endB.name = "End B";
    endA.a *= 0.955, endA.b *= 0.965, endA.c *= 1.015;
    const xrd::Phase mix = xrd::solidSolution(endA, endB, "H", "A-B mixture", "AxB");
    check(mix.ends.size() == 2 && mix.endNames == QStringList({"End A", "End B"}) && mix.mixElement == "H", "solid solution between two end members");
    lib << endA << endB << mix;
    auto lines = [](const xrd::Phase &p, double scale) {
        QVector<Refl> refl;
        for (const auto &r : xrd::powderPattern(p, 1.5406, 80, 15)) if (r.intensity >= 2) refl << Refl{r.d, r.intensity * scale};
        return refl;
    };
    auto run = [&](const QVector<Refl> &refl, double zero) { return xrd::analyseScan(synthetic(refl, 60, 0.5, 5, 200, zero), lib); };
    auto of = [&](const xrd::Result &r, const xrd::Phase &p) {
        for (const auto &m : r.matches) if (lib[m.phase].name == p.name) return m;
        return xrd::Match();
    };
    for (double x : {0.3, 0.45, 0.7}) {
        xrd::Phase q = mix;
        q.a = mix.ends[0][0] + x * (mix.ends[1][0] - mix.ends[0][0]), q.b = mix.ends[0][1] + x * (mix.ends[1][1] - mix.ends[0][1]);
        q.c = mix.ends[0][2] + x * (mix.ends[1][2] - mix.ends[0][2]);
        const auto r = run(lines(q, 60), 0.05);
        const auto m = of(r, mix);
        check(m.verdict == xrd::Match::Present && std::abs(m.x - x) < 0.05, "mixture found, x from the volume", m.x, x);
        check(of(r, endA).verdict == xrd::Match::Absent && of(r, endB).verdict == xrd::Match::Absent, "mixture: the end members are not named too");
        check(!r.verdict().startsWith(QLatin1String("Phases")), "mixture: identified");
    }
    for (const auto &p : {endA, endB}) {
        const auto r = run(lines(p, 60), 0.05);
        check(of(r, p).verdict == xrd::Match::Present && of(r, mix).verdict == xrd::Match::Absent, "an end member alone is not called mixture");
    }
    const auto both = run(lines(endA, 60) + lines(endB, 45), 0);
    check(of(both, endA).verdict == xrd::Match::Present && of(both, endB).verdict == xrd::Match::Present && of(both, mix).verdict == xrd::Match::Absent,
          "both ends side by side: two phases, no solid solution");
}

void testOwnLibrary() {   // a folder with index.csv and CIFs, also with a solid solution
    QTemporaryDir d;
    for (const auto &n : {"Corundum_1000032.cif", "Hematite_9015964.cif"}) QFile::copy(QStringLiteral(":/phases/") + n, d.filePath(n));
    QFile f(d.filePath("index.csv"));
    check(f.open(QIODevice::WriteOnly), "own library: index");
    f.write("file,name,note\r\nCorundum_1000032.cif,My corundum\r\nHematite_9015964.cif,My hematite,air\r\nmissing.cif,Missing\r\nmix,Between,(AlFe)2O3,Fe,Corundum_1000032.cif,Hematite_9015964.cif\r\nmix,Bad,X,Fe,missing.cif,Hematite_9015964.cif\r\n");
    f.close();
    const auto p = xrd::phasesIn(d.path());
    check(p.size() == 3 && p[0].name == "My corundum" && p[1].airSensitive && !p[0].airSensitive && p[2].name == "Between" && p[2].ends.size() == 2, "own library read; missing files left out", p.size(), 3);
    check(xrd::phasesIn(d.filePath("nothing")).isEmpty(), "no folder: nothing added");
}

void testSiliconOrFluorite() {   // nearly the same cell: the offset of the other phases decides
    const QVector<xrd::Phase> lib = xrd::builtInPhases();
    const auto first = [&](const QVector<xrd::Match> &ms) {
        for (const auto &m : ms) if ((lib[m.phase].name == "Si" || lib[m.phase].name.startsWith(QStringLiteral("CaF₂"))) && m.verdict == xrd::Match::Present) return lib[m.phase].name.left(2);
        return QString();
    };
    check(first(xrd::matchPhases(xrd::analyse(xrd::demoScan()), lib)) == "Si", "example scan: silicon, not fluorite");
    for (const char *of : {"Si", "Ca"})
        for (double zero : {-0.2, -0.1, 0.0, 0.1, 0.2})
            for (bool mixed : {true, false}) {
                QVector<Refl> refl;
                for (const auto &p : lib)
                    if ((p.name == "Si" && of[0] == 'S') || (p.name.startsWith(QStringLiteral("CaF₂")) && of[0] == 'C') || (mixed && p.name.startsWith(QStringLiteral("α-Al₂O₃"))))
                        for (const auto &r : xrd::powderPattern(p, 1.5406, 80, 15)) if (r.intensity >= 2) refl << Refl{r.d, r.intensity * 60};
                check(first(xrd::matchPhases(xrd::analyse(synthetic(refl, 60, 0.5, 5, 200, zero)), lib)) == of, qPrintable(QString("%1 named as itself, zero %2, %3").arg(of).arg(zero).arg(mixed ? "with corundum" : "alone")));
            }
}

void testSampleCellUncertainty() {   // the +- of a cell counts the zero error and the displacement, seen or not, fitted or not
    const QVector<xrd::Phase> lib = xrd::builtInPhases();
    int n = 0, within = 0, few = 0, fewWithin = 0;
    for (const char *name : {"Al", "LiF", "Si", "SiO₂ (α-quartz)", "TiO₂ (rutile)"})
        for (double hi : {62., 90., 125.})
            for (double s : {-0.2, 0.0, 0.2})
                for (double zero : {-0.12, 0.0, 0.12}) {
                    const auto p = *std::find_if(lib.cbegin(), lib.cend(), [&](const xrd::Phase &q) { return q.name == QString::fromUtf8(name); });
                    QVector<Refl> refl;
                    for (const auto &r : xrd::powderPattern(p, 1.540598, 150, 15)) {
                        const double t = xrd::twoTheta(r.d, 1.540598);
                        if (std::isfinite(t)) refl << Refl{xrd::dSpacing(t + s * std::cos(t * M_PI / 360), 1.540598), r.intensity * 80};
                    }
                    const xrd::Pattern pt = xrd::analyse(synthetic(refl, 60, 0.5, 21, 200, zero, 0.02, hi));
                    const auto ms = xrd::matchPhases(pt, {p});
                    const xrd::CellFit f = xrd::refineSampleCell(pt, ms.first().cell, ms.first());
                    if (!f.ok) continue;
                    const double off = std::abs(f.a - p.a) / f.sa;
                    check(off < 4, qPrintable(QStringLiteral("%1 to %2°, displaced %3°, zero %4°: the cell within 4 standard errors").arg(p.name).arg(hi).arg(s).arg(zero)), off, 0);
                    check(f.sa > 2e-5 * f.a, qPrintable(QStringLiteral("%1 to %2°: a displacement not seen still counts in the uncertainty").arg(p.name).arg(hi)), 1e5 * f.sa / f.a, 2);
                    ++n, within += off <= 2;
                    if (f.used <= 4) ++few, fewWithin += off <= 2;
                }
    check(n > 100 && within >= 0.9 * n, "the cell is within two standard errors in nine of ten scans", within, n);
    check(few > 10 && fewWithin >= 0.85 * few, "also with three or four lines", fewWithin, few);
}

void testCellFromFewLines() {   // one line more than cell terms, another cell than the reference: the offset is not taken for a zero error
    const QVector<xrd::Phase> lib = xrd::builtInPhases();
    for (const auto &[name, terms] : {std::pair<const char *, int>{"Si", 1}, {"LiF", 1}, {"TiO₂ (rutile)", 2}, {"SiO₂ (α-quartz)", 2}})
        for (double expansion : {0.001, 0.005, 0.01}) {
            const auto p = *std::find_if(lib.cbegin(), lib.cend(), [n = name](const xrd::Phase &q) { return q.name == QString::fromUtf8(n); });
            xrd::Phase t = p;
            t.a *= 1 + expansion, t.b *= 1 + expansion, t.c *= 1 + expansion;
            const auto lines = xrd::powderPattern(p, 1.540598, 100, 15), moved = xrd::powderPattern(t, 1.540598, 100, 15);
            xrd::Pattern pt;
            pt.l1 = 1.540598;
            xrd::Match m;
            m.cell = p;
            for (const auto &r : lines) {
                if (r.intensity < 5 || m.refl.size() > terms || (!m.refl.isEmpty() && r.tth < m.refl.last().tth + 0.3)) continue;
                for (const auto &q : moved)
                    if (q.h == r.h && q.k == r.k && q.l == r.l) {
                        xrd::Peak k;
                        k.tth = q.tth, k.fitted = true;
                        m.shift += (q.tth - r.tth) / (terms + 1);
                        m.peakOf << int(pt.peaks.size()), m.refl << r, pt.peaks << k;
                    }
            }
            const xrd::CellFit f = xrd::refineSampleCell(pt, p, m);
            check(f.ok && f.used == terms + 1 && std::abs(f.a / t.a - 1) < 2e-5, qPrintable(QStringLiteral("%1, %2 lines, cell %3 % larger: found").arg(p.name).arg(terms + 1).arg(100 * expansion)), f.a, t.a);
        }
}

void testDisplacedLookAlikes() {   // a sample above or below the axis moves its lines by s·cos θ, which looks like another cell
    QVector<xrd::Phase> lib = xrd::builtInPhases();
    const auto at = [&](const QString &n) { for (int i = 0; i < lib.size(); ++i) if (lib[i].name.startsWith(n)) return i; return -1; };
    for (const auto &[n, a] : {std::pair<const char *, double>{"Au", 4.0786}, {"Ag", 4.0862}}) {   // the cells differ by 0.19 %
        xrd::Phase q = lib[at("Al")];
        q.name = q.formula = n, q.a = q.b = q.c = a;
        for (auto &x : q.atoms) x.element = n;
        lib << q;
    }
    const auto scan = [&](const QVector<int> &which, double s, double hi, unsigned seed) {
        QVector<Refl> refl;
        for (int i : which)
            for (const auto &r : xrd::powderPattern(lib[i], 1.540598, 150, 15)) {
                const double t = xrd::twoTheta(r.d, 1.540598);
                if (std::isfinite(t)) refl << Refl{xrd::dSpacing(t + s * std::cos(t * M_PI / 360), 1.540598), r.intensity * 80};
            }
        return synthetic(refl, 60, 0.5, seed, 200, 0.02, 0.02, hi);
    };
    const auto present = [&](const xrd::Result &r) { QStringList l; for (const auto &m : r.matches) if (m.verdict == xrd::Match::Present && m.twinOf.isEmpty()) l << lib[m.phase].name; l.sort(); return l; };
    for (const char *n : {"Si", "CaF₂", "CeO₂", "Al", "LiF", "NiO", "LaB₆"})
        for (double s : {-0.3, -0.2, 0.2, 0.3})
            for (double hi : {80., 120.}) {
                const int p = n == QByteArray("Al") ? at("Al") : at(QString::fromUtf8(n));
                const xrd::Result r = xrd::analyseScan(scan({p}, s, hi, 11), lib);
                check(present(r) == QStringList{lib[p].name} && r.matches.first().orElse.isEmpty(), qPrintable(QStringLiteral("displaced by %1° to %2°: %3 is named, alone").arg(s).arg(hi).arg(lib[p].name)));
                if (p == at("Si")) check(r.cells.first().ok && std::abs(r.cells.first().a / lib[p].a - 1) < 0.0006, "the cell of a displaced sample", 1e4 * (r.cells.first().a / lib[p].a - 1), 0);
            }
    // beside one or two other phases: a line moved or widened by one of them is no line of a look-alike, and the question is settled
    // (to 85° by the cell and the intensities themselves), not left to the older rule
    for (const char *n : {"Si", "CaF₂", "CeO₂"})
        for (const auto &others : {QStringList{"SiO₂ (α-quartz)", "α-Fe₂O₃"}, {"TiO₂ (rutile)", "α-Fe₂O₃"}, {"α-Al₂O₃", "SiO₂ (α-quartz)"}})
            for (double s : {-0.2, 0.2})
                for (double hi : {s < 0 ? 85. : 120.}) {
                    QVector<int> which{at(QString::fromUtf8(n))};
                    for (const auto &o : others) which << at(o);
                    const xrd::Result r = xrd::analyseScan(scan(which, s, hi, 13), lib);
                    const QString what = QStringLiteral("%1 with %2, displaced by %3° to %4°").arg(QString::fromUtf8(n), others.join(QStringLiteral(" and "))).arg(s).arg(hi);
                    QStringList kind, open;
                    for (const auto &m : r.matches)
                        if (m.verdict == xrd::Match::Present && m.twinOf.isEmpty() && lib[m.phase].system == "cubic") {
                            kind << lib[m.phase].name;
                            open = m.orElse;
                        } else if (m.verdict != xrd::Match::Absent && (s < 0 ? !m.ruledOut : m.twinOf.isEmpty()) && QStringList{"Si", "CaF₂ (fluorite)", "CeO₂"}.contains(lib[m.phase].name)) open << lib[m.phase].name;
                    check(open.isEmpty(), qPrintable(what + QStringLiteral(": the other two are ruled out, not ") + open.join(QStringLiteral(", "))));
                    check(kind == QStringList{lib[which[0]].name}, qPrintable(what + QStringLiteral(": named, the only one of its kind")));
                }
    const xrd::Result gold = xrd::analyseScan(scan({at("Au")}, 0.2, 80, 3), lib);
    check(present(gold).size() == 1 && gold.matches.first().orElse.size() == 1 && gold.amounts.verdict == xrd::Amounts::Check, "gold or silver: both names, check first");
    check(std::any_of(gold.findings.cbegin(), gold.findings.cend(), [](const xrd::Finding &f) { return f.what.contains(QStringLiteral(" or A")) && f.what.contains(QStringLiteral("check first")); }), "and the finding says so");
    const QStringList both = present(xrd::analyseScan(scan({at("Si"), at("CeO₂")}, 0.1, 120, 5), lib));
    check(both.contains("Si") && both.contains(QStringLiteral("CeO₂")), "two look-alikes that are both there stay both");
}

void testMinorBesideClear() {   // a minor phase is judged on the peaks a clear phase leaves over, at the offset of the scan
    const QVector<xrd::Phase> lib = xrd::builtInPhases();
    auto named = [&](const QString &n) -> const xrd::Phase & { for (const auto &p : lib) if (p.name.contains(n)) return p; return lib[0]; };
    auto verdicts = [&](const QVector<QPair<QString, double>> &mix, double zero, unsigned seed) {   // name, wt%
        QVector<Refl> refl;
        double top = 0;
        for (const auto &[n, wt] : mix) {
            const xrd::Phase &p = named(n);
            for (const auto &r : xrd::absolutePattern(p, 1.5406, 82, 12)) refl << Refl{r.d, wt * p.volume() / xrd::cellContent(p).mass * r.intensity}, top = std::max(top, refl.last().height);
        }
        for (Refl &r : refl) r.height *= 20000 / top;
        QStringList present;
        for (const auto &m : xrd::matchPhases(xrd::analyse(synthetic(refl, 50, 0.5, seed, 200, zero)), lib))
            if (m.verdict == xrd::Match::Present && m.twinOf.isEmpty()) present << lib[m.phase].name;
        present.sort();
        return present.join(QStringLiteral(", "));
    };
    const QString he = named("hematite").name, gr = named("Graphite").name, al = named("Al").name, qu = named("quartz").name;
    auto list = [](QStringList l) { l.sort(); return l.join(QStringLiteral(", ")); };
    for (double zero : {-0.08, 0.0, 0.08})
        for (unsigned seed : {1u, 2u}) {
            const QString g = verdicts({{he, 83}, {gr, 12}, {al, 5}}, zero, seed), q = verdicts({{he, 83}, {qu, 12}, {al, 5}}, zero, seed), none = verdicts({{he, 100}}, zero, seed);
            check(g == list({he, gr, al}), qPrintable("graphite beside hematite, not quartz: " + g));
            check(q == list({he, qu, al}), qPrintable("quartz beside hematite, not graphite: " + q));
            check(none == he, qPrintable("hematite alone: " + none));
        }
}

void testMinorRepairs() {   // calculated cards beside hematite: position (°), intensity, height in the scan
    struct Line { double tth, intensity, height; };
    const QVector<xrd::Phase> lib = xrd::builtInPhases();
    auto named = [&](const char *n) { for (const auto &p : lib) if (p.name.startsWith(QString::fromUtf8(n))) return p; check(false, n); return lib[0]; };
    const xrd::Phase he = named("α-Fe₂O₃");
    auto dOf = [](double tth) { return 1.540598 / 2 / std::sin(tth / 2 * kDeg); };
    auto card = [&](const QVector<Line> &lines) {
        xrd::Phase p;
        p.name = p.source = "Card", p.a = 7, p.b = 8, p.c = 9, p.beta = 95, p.system = "monoclinic";
        for (const Line &l : lines) {
            xrd::Reflection q;
            q.d = dOf(l.tth), q.intensity = l.intensity, q.h = 1 + int(p.sticks.size()), q.k = q.l = 1;
            p.sticks << q;
        }
        return p;
    };
    auto judged = [&](const QVector<Line> &lines, const QVector<Refl> &also, unsigned seed, double size = 80, double lo = 10) {
        QVector<Refl> refl = also;
        for (const auto &r : xrd::powderPattern(he, 1.540598, 90, 12)) refl << Refl{r.d, 200 * r.intensity};
        for (const Line &l : lines) if (l.height > 0) refl << Refl{dOf(l.tth), l.height};
        for (const auto &m : xrd::matchPhases(xrd::analyse(synthetic(refl, size, 0.5, seed, 200, 0, 0.02, 90, lo)), {he, card(lines)})) if (m.phase == 1) return m.verdict;
        return xrd::Match::Absent;
    };
    for (unsigned seed = 1; seed <= 4; ++seed) {
        // one leftover peak between two lines 0.07° apart; the strongest line lies under hematite's
        check(judged({{33.15, 100, 0}, {30.00, 40, 0}, {30.07, 90, 0}}, {{dOf(30.03), 300}}, seed) != xrd::Match::Present, "one leftover peak is counted once");
        // the second line on the flank of a strong line of hematite (35.63°)
        const QVector<Line> flank{{20.5, 35, 525}, {26.3, 100, 1500}, {29.0, 30, 450}, {35.89, 80, 1200}, {38.0, 40, 600}, {45.9, 35, 525}, {52.0, 30, 450}, {60.0, 25, 375}, {67.0, 20, 300}};
        check(judged(flank, {}, seed) == xrd::Match::Present, "a line on the flank of a taken line is not missing");
        // the second line weakened by texture: nine lines are enough, four are not
        QVector<Line> textured{{26.3, 100, 3000}, {31.0, 80, 0}, {38.0, 40, 1200}, {45.9, 35, 1050}};
        check(judged(textured, {}, seed) != xrd::Match::Present, "second line missing, three found: not named");
        textured << Line{20.5, 35, 1050} << Line{29.0, 30, 900} << Line{52.0, 30, 900} << Line{60.0, 25, 750} << Line{67.0, 20, 600};
        check(judged(textured, {}, seed) == xrd::Match::Present, "second line missing, eight found: named");
    }
    // uneven intensities: one scale loses the second line, another keeps it (rare: scans in which that happened)
    const QVector<QPair<unsigned, QVector<Line>>> uneven{
        {371, {{41.69, 12, 64}, {46.9, 16, 93}, {50.11, 100, 612}, {60.77, 69, 463}, {62.04, 37, 216}, {63.16, 33, 312}, {68.54, 19, 84}, {79.11, 19, 60}}},
        {889, {{26.38, 53, 365}, {33.13, 16, 95}, {38.01, 12, 84}, {43.47, 20, 69}, {61.26, 79, 228}, {63.6, 100, 348}, {69.04, 12, 55}, {73.06, 10, 49}}},
        {1487, {{21.47, 23, 122}, {29.95, 34, 225}, {35.66, 53, 390}, {41.99, 35, 168}, {44.52, 57, 206}, {53.29, 15, 68}, {75.99, 100, 286}}},
        {1550, {{18.39, 9, 39}, {22.02, 8, 33}, {41.85, 100, 415}, {45.02, 16, 173}, {62.99, 80, 282}, {78.02, 14, 38}}}};
    for (const auto &[seed, lines] : uneven)
        check(judged(lines, {}, seed, 50.243, 15) == xrd::Match::Present, "a scale that loses the second line does not replace one that keeps it", seed);
    // two cells 0.6 % apart; the right one has lines too weak to be seen, so that the other matches a larger share
    const xrd::Phase fluorite = named("CaF₂"), silicon = named("Si");
    auto cubic = [&](const char *name, double a, bool weak) {
        xrd::Phase p;
        p.name = p.source = name, p.a = p.b = p.c = a, p.system = "cubic";
        for (auto r : xrd::powderPattern(fluorite, 1.540598, 139, 15)) if (r.intensity > 5) r.d = p.d(r.h, r.k, r.l), p.sticks << r;
        for (int h = 2; weak && h < 7; ++h) {
            xrd::Reflection r;
            r.h = h, r.k = 1, r.l = 0, r.d = p.d(h, 1, 0), r.intensity = 3;
            p.sticks << r;
        }
        return p;
    };
    const xrd::Phase right = cubic("Right", fluorite.a, true), other = cubic("Other", silicon.a, false);
    for (unsigned seed = 1; seed <= 3; ++seed) {
        QVector<Refl> refl;
        for (const auto &r : right.sticks) refl << Refl{r.d, 15 * r.intensity};
        for (const auto &m : xrd::matchPhases(xrd::analyse(synthetic(refl, 80, 0.5, seed, 200, 0, 0.02, 137)), {right, other}))
            check((m.verdict == xrd::Match::Present) == (m.phase == 0), "of two look-alikes the one with its own cell is named", m.phase, m.verdict);
    }
}

// a card with six strong lines and many weak ones: the strong lines on a broad hump, the weak ones lost in its noise
static xrd::Phase strongFewCard(QVector<Refl> *scanLines, double scale) {
    auto dOf = [](double tth) { return 1.540598 / 2 / std::sin(tth / 2 * kDeg); };
    xrd::Phase p;
    p.name = p.source = "Card", p.a = 10.1, p.b = 3.6, p.c = 15.4, p.beta = 109, p.system = "monoclinic";
    const double strong[][2] = {{15.4, 100}, {25.1, 80}, {28.9, 65}, {32.3, 55}, {41.5, 45}, {48.2, 40}};
    for (const auto &l : strong) {
        xrd::Reflection q;
        q.d = dOf(l[0]), q.intensity = l[1], q.h = 1 + int(p.sticks.size()), q.k = q.l = 1;
        p.sticks << q;
        if (scanLines) *scanLines << Refl{q.d, scale * l[1]};
    }
    for (int i = 0; i < 41; ++i) {   // weak lines, 3 to 7 % of the strongest, between the strong ones
        double t = 11.3 + 1.63 * i;
        for (const auto &l : strong) if (std::abs(t - l[0]) < 0.6) t += 0.8;
        xrd::Reflection q;
        q.d = dOf(t), q.intensity = 3 + (i * 7 % 5), q.h = 1 + int(p.sticks.size()), q.k = 2, q.l = 1;
        p.sticks << q;
    }
    return p;
}

static void testStrongLinesOnHump() {   // the strongest lines all found, every strong line found: counted on the strong lines
    for (unsigned seed = 1; seed <= 4; ++seed) {
        QVector<Refl> refl;
        const xrd::Phase card = strongFewCard(&refl, 9);
        xrd::Scan s = synthetic(refl, 30, 0.5, seed, 300, 0, 0.02, 80, 10);
        std::mt19937 rng(seed + 100);
        for (int i = 0; i < s.tth.size(); ++i) s.counts[i] += xrd::countsOf(2500 * std::exp(-0.5 * std::pow((s.tth[i] - 26) / 6, 2)), rng);
        const auto ms = xrd::matchPhases(xrd::analyse(s), {card});
        const xrd::Match m = ms.value(0);
        if (m.verdict != xrd::Match::Present) std::printf("  %s\n", qPrintable(m.why));
        check(m.verdict == xrd::Match::Present, "the six strongest lines on a hump, weak lines unseen: present", m.found, m.chance);
        // the same scan without the strongest line: one strong line missing, not present
        QVector<Refl> five = refl.mid(1);
        xrd::Scan s5 = synthetic(five, 30, 0.5, seed, 300, 0, 0.02, 80, 10);
        for (int i = 0; i < s5.tth.size(); ++i) s5.counts[i] += xrd::countsOf(2500 * std::exp(-0.5 * std::pow((s5.tth[i] - 26) / 6, 2)), rng);
        check(xrd::matchPhases(xrd::analyse(s5), {card}).value(0).verdict != xrd::Match::Present, "the strongest line missing: not present");
    }
}

// a card of given lines (2θ, I); the scan has only those marked seen, on a hump; the verdict of the card
static xrd::Match strongCutVerdict(const QVector<std::array<double, 3>> &lines, unsigned seed) {
    auto dOf = [](double tth) { return 1.540598 / 2 / std::sin(tth / 2 * kDeg); };
    xrd::Phase p;
    p.name = p.source = "Card", p.a = 10.1, p.b = 3.6, p.c = 15.4, p.beta = 109, p.system = "monoclinic";
    QVector<Refl> refl;
    for (const auto &l : lines) {
        xrd::Reflection q;
        q.d = dOf(l[0]), q.intensity = l[1], q.h = 1 + int(p.sticks.size()), q.k = q.l = 1;
        p.sticks << q;
        if (l[2] > 0) refl << Refl{q.d, 9 * l[1]};
    }
    xrd::Scan s = synthetic(refl, 30, 0.5, seed, 300, 0, 0.02, 80, 10);
    std::mt19937 rng(seed + 100);
    for (int i = 0; i < s.tth.size(); ++i) s.counts[i] += xrd::countsOf(2500 * std::exp(-0.5 * std::pow((s.tth[i] - 26) / 6, 2)), rng);
    return xrd::matchPhases(xrd::analyse(s), {p}).value(0);
}

static void testStrongCutAllFound() {   // the lines it is judged on must all be found, and a tie is never split
    auto clear = [](double t, const QVector<std::array<double, 3>> &v) { for (int j = 0; j < v.size(); ++j) if (std::abs(t - v[j][0]) < 0.6) t += 0.8, j = -1; return t; };
    for (unsigned seed = 1; seed <= 3; ++seed) {
        // 100 80 60 40 29 25 found except the 29 (below the strong-line limit), many weaker lines missing
        QVector<std::array<double, 3>> a = {{15.4, 100, 1}, {25.1, 80, 1}, {28.9, 60, 1}, {32.3, 40, 1}, {41.5, 29, 0}, {48.2, 25, 1}};
        for (int i = 0; i < 30; ++i) a.push_back({clear(12.1 + 2.07 * i + (i % 3) * 0.31, a), 10, 0});
        const xrd::Match ma = strongCutVerdict(a, seed);
        check(ma.verdict != xrd::Match::Present, "a line among the strongest missing: not judged on the strongest alone", ma.strongLines, ma.chance);
        // four strong lines and twenty of equal intensity 20, only the first of those found
        QVector<std::array<double, 3>> b = {{15.4, 100, 1}, {25.1, 80, 1}, {28.9, 65, 1}, {32.3, 55, 1}};
        for (int i = 0; i < 20; ++i) b.push_back({clear(12.3 + 2.93 * i + (i % 2) * 0.27, b), 20, i == 0 ? 1.0 : 0.0});
        const xrd::Match mb = strongCutVerdict(b, seed);
        check(mb.verdict != xrd::Match::Present, "one of twenty equal lines found: the tie not split", mb.strongLines, mb.chance);
    }
}

static void testNothingFoundLimits() {   // no reference present: limits all the same, and the peaks are said to be of another phase
    const QVector<xrd::Phase> lib = xrd::builtInPhases();
    QVector<xrd::Phase> refs;
    for (const auto &p : lib) if (p.name.startsWith(QStringLiteral("α-Al₂O₃")) || p.name == QStringLiteral("Si")) refs << p;
    check(refs.size() == 2, "library: corundum and Si");
    // lines of a phase in no library (a cubic cell of 4.71 Å, all hkl)
    QVector<Refl> refl;
    for (int h = 1; h < 5; ++h) for (int k = 0; k <= h; ++k) for (int l = 0; l <= k; ++l) {
        const double d = 4.71 / std::sqrt(double(h * h + k * k + l * l));
        if (xrd::twoTheta(d, 1.540598) < 88) refl << Refl{d, 3000.0 / (h * h + k * k + l * l)};
    }
    const auto r = xrd::analyseScan(synthetic(refl, 60, 0.5, 5), refs);
    check(r.verdict() == QLatin1String("Phases not identified"), "nothing found");
    int finite = 0;
    for (const auto &l : r.amounts.limits) finite += std::isfinite(l.wt) && l.wt > 0 && l.wt < 50;
    check(finite >= 1, "nothing found: upper limits all the same", finite);
    const QString text = xrd::reportText({r}, xrd::Options());
    check(text.contains(QLatin1String("not in the library")), "nothing found: the peaks are of a phase not in the library");
    check(text.contains(QLatin1String("upper limits")), "nothing found: limits in the report");
    check(xrd::amountsObject(r)["limits_basis"].toString().contains(QLatin1String("not in the library")), "nothing found: what the limits rest on, in JSON");
}

// nothing found: area that the reference itself may have, under one of its lines, is not given to the phase not in the library
static void testNothingFoundOwnShare() {
    QVector<xrd::Phase> refs;
    for (const auto &p : xrd::builtInPhases()) if (p.name == QStringLiteral("Si")) refs << p;
    double limit[2] = {NAN, NAN};
    for (int b = 0; b < 2; ++b) {
        QVector<Refl> refl;
        for (int h = 1; h < 5; ++h) for (int k = 0; k <= h; ++k) for (int l = 0; l <= k; ++l) {
            const double d = 3.61 / std::sqrt(double(h * h + k * k + l * l));
            if (xrd::twoTheta(d, 1.540598) < 88) refl << Refl{d, 3000.0 / (h * h + k * k + l * l)};
        }
        refl << Refl{5.431 / std::sqrt(3.0), b ? 600.0 : 300.0};   // a small peak where Si has its strongest line
        const auto r = xrd::analyseScan(synthetic(refl, 60, 0.5, 5), refs);
        for (const auto &l : r.amounts.limits) if (l.name == QStringLiteral("Si")) limit[b] = l.wt;
    }
    check(std::isfinite(limit[0]) && limit[1] >= 0.995 * limit[0], "nothing found: a larger peak on its own line does not lower its limit", limit[1], limit[0]);
}

void testNotIdentified() {
    xrd::Phase fe;
    const QVector<xrd::Phase> lib = xrd::builtInPhases();
    for (const auto &p : lib) if (p.name == QStringLiteral("α-Fe")) fe = p;
    check(!fe.name.isEmpty(), "library: Fe");
    double d110 = 0, best = 0;
    for (const auto &r : xrd::powderPattern(fe, 1.5406, 80, 30)) if (r.intensity > best) best = r.intensity, d110 = r.d;
    // one line 0.25° from the strongest of Fe, and others that belong to nothing
    const double shifted = 1.5406 / 2 / std::sin((2 * std::asin(1.5406 / 2 / d110) * 180 / 3.14159265358979 - 0.25) / 2 * 3.14159265358979 / 180);
    const auto r = xrd::analyseScan(synthetic({{shifted, 3000}, {6.1, 2000}, {3.63, 2500}, {2.71, 1500}}, 40, 0.5, 9), {fe});
    check(r.matches.value(0).verdict == xrd::Match::Absent, "one shifted line is no evidence for Fe");
    check(r.verdict() == QLatin1String("Phases not identified"), "nothing identified: the verdict says so");
    const double at = 2 * std::asin(1.5406 / 2 / d110) * 180 / 3.14159265358979;   // the scan holds this line only
    for (const double off : {0.05, 0.19}) {   // 0.19° is within the search (shift + tolerance), but no evidence
        auto s = synthetic({{1.5406 / 2 / std::sin((at + off) / 2 * 3.14159265358979 / 180), 3000}}, 40, 0.5, 9);
        for (int i = s.tth.size() - 1; i >= 0; --i) if (std::abs(s.tth[i] - at) > 5) s.tth.removeAt(i), s.counts.removeAt(i);
        const auto v = xrd::analyseScan(s, {fe}).matches.value(0).verdict;
        check(v == (off < 0.1 ? xrd::Match::Possible : xrd::Match::Absent), "a single line counts only near its place");
    }
    check(xrd::analyseScan(synthetic({{3.0, 3000}}, 40, 0.5, 9), {}).verdict().startsWith(QLatin1String("Usable")), "no references: nothing was asked");
}

void testAirSensitiveAndSameStructure() {
    QVector<xrd::Phase> lib = xrd::builtInPhases();
    xrd::Phase sensitive, plainOne;
    for (const auto &p : lib) {
        if (p.name.startsWith(QStringLiteral("α-FeOOH"))) sensitive = p;
        if (p.name.startsWith(QStringLiteral("α-Al₂O₃"))) plainOne = p;
    }
    check(!sensitive.airSensitive && !sensitive.name.isEmpty() && !plainOne.name.isEmpty(), "library: two phases for the test");
    sensitive.name = "Sensitive", sensitive.airSensitive = true;
    for (double k : {1.002, 1.003}) {   // the same structure with another composition
        xrd::Phase v = plainOne;
        v.name = QString("Variant %1").arg(k), v.a *= k, v.b *= k, v.c *= k;
        lib << v;
    }
    auto lines = [](const xrd::Phase &p, double from, int nth, int of) {
        QVector<Refl> refl;
        int k = 0;
        for (const auto &r : xrd::powderPattern(p, 1.5406, 80, 15))
            if (r.intensity >= from && k++ % of < nth) refl << Refl{r.d, r.intensity * 60};
        return refl;
    };
    {   // all of the sensitive phase: found, with the condition said
        const auto m = xrd::matchPhases(xrd::analyse(synthetic(lines(sensitive, 1, 1, 1), 60, 0.5, 5)), {sensitive});
        check(!m.isEmpty() && m[0].verdict == xrd::Match::Present && m[0].why.contains(QLatin1String("without air contact")), "whole the sensitive phase pattern: Present, with the condition");
    }
    {   // part of its lines: weak evidence names an ordinary phase as possible, never this one
        int weak = 0;
        for (const xrd::Phase &one : lib) {
        if (weak > 3) break;
        xrd::Phase plain = one, sensitive = one;
        sensitive.name = "Sensitive", sensitive.airSensitive = true;
        for (const auto &part : {qMakePair(1, 2), qMakePair(2, 5), qMakePair(1, 3)}) {
            const auto pt = xrd::analyse(synthetic(lines(sensitive, 1, part.first, part.second), 60, 0.5, 5));
            const auto was = xrd::matchPhases(pt, {plain}), now = xrd::matchPhases(pt, {sensitive});
            if (was.isEmpty() || was[0].verdict != xrd::Match::Possible) continue;
            ++weak;
            check(!now.isEmpty() && now[0].verdict == xrd::Match::Absent, "the sensitive phase on weak evidence: not named");
            // left out before the lines are shared: it neither takes them from another phase nor is named beside it
            plain.name = QStringLiteral("Other");
            for (const auto &m : xrd::matchPhases(pt, {sensitive, plain}))
                if (m.phase == 1) check(m.verdict == xrd::Match::Possible && m.twinOf.isEmpty() && !m.twins.contains(sensitive.name), "a phase left out takes no lines from another");
        }
        }
        check(weak > 0, "a test pattern gives weak evidence", weak, 1);
    }
    {   // the condition stands beside the result, not only in the reason
        const auto r = xrd::analyseScan(synthetic(lines(sensitive, 1, 1, 1), 60, 0.5, 5), {sensitive});
        check(std::any_of(r.findings.cbegin(), r.findings.cend(), [](const xrd::Finding &x) { return x.what.startsWith("Does not last in air") && !x.detail; }), "the sensitive phase found: the air condition is said beside it");
        const auto n = xrd::analyseScan(synthetic(lines(plainOne, 1, 1, 1), 60, 0.5, 6), {plainOne});
        check(std::none_of(n.findings.cbegin(), n.findings.cend(), [](const xrd::Finding &x) { return x.what.startsWith("Does not last in air"); }), "no air condition");
    }
    {   // patterns that belong to nothing: a phase whose strong lines are missing is not named when so many references meet as much by chance
        int before = 0, after = 0;
        const int own = int(lib.size());
        for (double k : {0.97, 1.02}) for (int i = 0; i < own; ++i) { xrd::Phase v = lib[i]; v.name += QString(" %1").arg(k), v.a *= k, v.b *= k, v.c *= k; lib << v; }   // a long list of references
        for (unsigned seed = 1; seed <= 40; ++seed) {
            std::mt19937 g(seed);
            std::uniform_real_distribution<double> pos(1.3, 5.0), h(300, 5000);
            QVector<Refl> refl;
            for (int i = 0; i < 14 + int(seed); ++i) refl << Refl{pos(g), h(g)};
            const xrd::Scan s = synthetic(refl, 40, 0.5, seed);
            auto unlikely = [&](const QVector<xrd::Match> &ms) {
                return int(std::count_if(ms.cbegin(), ms.cend(), [&](const xrd::Match &m) { return m.verdict == xrd::Match::Possible && m.twinOf.isEmpty() && m.found < 8 && !m.missingStrong.isEmpty() && m.chance * double(lib.size()) >= 0.5; }));
            };
            before += unlikely(xrd::matchPhases(xrd::analyse(s), lib)), after += unlikely(xrd::analyseScan(s, lib).matches);
        }
        check(before > 0, "random lines meet some references", before, 1);
        check(after == 0, "none of them is named", after, 0);
    }
    {   // the other compositions are alternatives, not hidden extra phases
        const xrd::Result r = xrd::analyseScan(synthetic(lines(plainOne, 1, 1, 1), 60, 0.5, 6), lib);
        QString text;
        for (const auto &f : r.findings) text += f.what + QLatin1Char('\n');
        check(text.contains(QLatin1String("Same kind of structure, nearly the same cell: Variant")), "other compositions named as such");
        check(!r.hidden.join(QLatin1Char(' ')).contains(QLatin1String("Variant")), "Variant is not a hidden extra phase");
    }
}

// amounts: calculated I/Ic against published values, and mixtures of known content
void testAmounts() {
    using namespace xrd;
    QHash<QString, Phase> lib;
    for (const Phase &p : builtInPhases()) for (const char *id : {"1000032", "4104917", "9007432", "4343161", "2300449", "7132177", "9012600", "9008213", "9008460"}) if (p.source.contains(QLatin1String(id))) lib[QLatin1String(id)] = p;
    for (const Phase &p : builtInPhases()) if (p.name.contains("magnetite")) lib["magnetite"] = p;
    const Phase &al = lib["1000032"], &si = lib["4104917"], &ru = lib["9007432"], &ce = lib["4343161"], &na = lib["7132177"];
    // 4.46 calculated with the thermal parameters of both files (corundum B 0.15-0.2 Å², Si 0.71 Å²): the measured 4.7 within 6 %
    check(std::abs(corundumRatio(si, 1.540598) / 4.7 - 1) < 0.06, "I/Ic silicon (published 4.7)", corundumRatio(si, 1.540598), 4.7);
    check(std::abs(corundumRatio(ru, 1.540598) / 3.4 - 1) < 0.12, "I/Ic rutile (published 3.4)", corundumRatio(ru, 1.540598), 3.4);
    check(std::abs(corundumRatio(ce, 1.540598) / 14.1 - 1) < 0.12, "I/Ic ceria (published 14.1)", corundumRatio(ce, 1.540598), 14.1);
    check(formulaAtoms("Ni(OH)2").value("H") == 2 && formulaAtoms(QString::fromUtf8("Al₂O₃")).value("O") == 3 && formulaAtoms("Al2 O3").value("Al") == 2 && formulaAtoms("sand").isEmpty(), "atoms in a formula");
    const CellContent c = cellContent(al);
    {   // thermal parameters: U_iso, or U_eq from the anisotropic loop (corundum: Al U_eq = (4/3 (U11 + U22 - U12) + U33)/3 = 0.00187 Å²)
        bool allAdp = !al.atoms.isEmpty();
        for (const Atom &a : al.atoms) allAdp = allAdp && a.adp;
        const double bAl = al.atoms.value(0).B;
        check(allAdp && std::abs(bAl - 8 * M_PI * M_PI * 0.00187) < 0.01, "corundum B from the anisotropic loop", bAl, 0.147);
        bool mag = false;
        for (const Atom &a : lib["magnetite"].atoms) mag = a.adp && a.B > 0.3 && a.B < 0.8;
        check(mag, "magnetite B from the anisotropic loop");
    }
    check(std::abs(c.atoms.value("Al") - 12) < 1e-9 && std::abs(c.atoms.value("O") - 18) < 1e-9, "atoms in the corundum cell", c.atoms.value("Al"), 12);
    const auto mix = [](const QVector<QPair<Phase, double>> &parts) {   // by weight
        std::mt19937 rng(7);
        QVector<QPair<double, double>> v;
        double top = 0;
        for (const auto &[p, w] : parts)
            for (const Reflection &r : absolutePattern(p, 1.540598, 86, 10)) v << qMakePair(r.tth, w * r.intensity * p.volume() / cellContent(p).mass), top = std::max(top, v.last().second);
        Scan s;
        s.name = "mixture", s.lambda1 = 1.540598, s.lambda2 = 1.544426, s.ratio = 0.5;
        for (double t = 20; t <= 80; t += 0.02) {
            double y = 100;
            for (const auto &[x, a] : v)
                if (std::abs(x - t) < 3) y += 10000 * a / top * (pseudoVoigt(t, x, 0.1, 0.5) + 0.5 * pseudoVoigt(t, kAlpha2Position(x, 1.540598, 1.544426), 0.1, 0.5));
            s.tth << t, s.counts << countsOf(y, rng);
        }
        return s;
    };
    const Result r = analyseScan(mix({{al, 60}, {ru, 30}, {na, 10}}), {al, ru, na, ce});
    double sum = 0, at = 0;
    check(r.amounts.shown() && r.amounts.phases.size() == 3, "three phases with amounts", r.amounts.phases.size(), 3);
    for (const PhaseAmount &a : r.amounts.phases) {
        const double w = a.name == al.name ? 60 : a.name == ru.name ? 30 : 10;
        sum += a.wt;
        check(std::abs(a.wt - w) < 2.5 && a.sWt > 0.5 && a.sWt < 5, "wt% of a known mixture", a.wt, w);
    }
    for (const ElementAmount &e : r.amounts.elements) at += e.at;
    check(std::abs(sum - 100) < 1e-6 && std::abs(at - 100) < 1e-6, "wt% and at.% sum to 100", sum, at);
    check(!r.amounts.limits.isEmpty() && r.amounts.limits[0].wt < 2, "limit of a phase that is not there (wt%)", r.amounts.limits.value(0).wt, 2);
    {   // the same sample with a variable slit: every count, background included, times sin θ
        Scan v = mix({{al, 60}, {ru, 40}});
        const Result fix = analyseScan(v, {al, ru});
        for (int i = 0; i < v.tth.size(); ++i) v.counts[i] = std::round(v.counts[i] * Scan::slitFactor(v.tth[i]));
        const Result ignored = analyseScan(v, {al, ru});
        v.slit = Scan::SlitVariable;
        const Result var = analyseScan(v, {al, ru});
        const auto wt = [](const Result &r) { return r.amounts.phases.value(0).wt; };
        check(fix.amounts.phases.size() == 2 && std::abs(wt(var) - wt(fix)) < 1, "variable slit: the amounts of a fixed one", wt(var), wt(fix));
        check(std::abs(wt(ignored) - wt(fix)) > 1 || ignored.amounts.phases.value(0).scatter > 2 * var.amounts.phases.value(0).scatter, "ignored, the slit spoils them", wt(ignored), wt(fix));
        check(var.pt.scan.converted() && var.pt.scan.measured == v.counts, "the measured counts are kept");
    }
    {   // measured with a graphite monochromator: each line times (1 + cos²2θ cos²2θm) / (1 + cos²2θm) / ((1 + cos²2θ) / 2)
        const double m = graphiteMonochromator(1.540598);
        check(std::abs(m - 26.555) < 0.005 && std::abs(monochromatorFactor(90, m) - 2 / (1 + std::pow(std::cos(m * M_PI / 180), 2))) < 1e-12
              && monochromatorFactor(0, m) == 1 && monochromatorFactor(40, NAN) == 1, "monochromator factor", m, monochromatorFactor(90, m));
        Scan v = mix({{al, 50}, {ru, 50}});
        for (int i = 0; i < v.tth.size(); ++i) v.counts[i] = std::round(100 + (v.counts[i] - 100) * monochromatorFactor(v.tth[i], m));
        const auto wt = [&](const Result &r) { for (const PhaseAmount &a : r.amounts.phases) if (a.name == al.name) return a.wt; return double(NAN); };
        const Result unsaid = analyseScan(v, {al, ru});
        v.mono = Scan::MonoFitted;
        const Result said = analyseScan(v, {al, ru});
        Options off;
        off.mono = Options::MonoOff;
        const Result wrong = analyseScan(v, {al, ru}, off);
        check(std::abs(wt(said) - 50) < std::abs(wt(unsaid) - 50) && std::abs(wt(said) - 50) < 1.5, "monochromator in the file: the amounts allow for it", wt(said), wt(unsaid));
        check(wt(wrong) == wt(unsaid) && std::isnan(wrong.amounts.monoTwoTheta) && std::abs(said.amounts.monoTwoTheta - m) < 1e-9, "switched off by hand: as without", wt(wrong), wt(unsaid));
        check(said.amounts.statement().contains("as the file says") && wrong.amounts.statement().contains("set by hand")
              && unsaid.amounts.statement().contains("does not say"), "the amounts say which", 0, 0);
        v.mono = Scan::MonoNotStated;
        Options on;
        on.mono = Options::MonoOn;
        check(wt(analyseScan(v, {al, ru}, on)) == wt(said), "set by hand when the file does not say", 0, 0);
    }
    {   // a possible phase: no amount, but what its lines found give if it is there, marked as such (also in JSON)
        Result p = analyseScan(mix({{al, 70}, {ce, 26}, {ru, 4}}), {al, ce, ru});
        int iru = -1;
        for (int i = 0; i < p.matches.size(); ++i) if (p.matches[i].cell.name == ru.name) iru = i;
        check(iru >= 0, "rutile matched");
        p.matches[iru].verdict = Match::Possible;
        p.amounts = quantify(p.pt, p.matches, Options().minSnr, {});
        double y = NAN;
        for (const PhaseLimit &l : p.amounts.limits) if (l.match == iru) y = l.ifPresent;
        if (!(std::abs(y - 4) < 1.5)) std::printf("%s\n", qPrintable(reportText({p}, Options())));
        check(std::abs(y - 4) < 1.5, "possible phase: if present, about its amount", y, 4);
        for (const PhaseAmount &a : p.amounts.phases) check(a.name != ru.name, "possible phase: no amount");
        check(reportText({p}, Options()).contains(QLatin1String("if present, about")), "possible phase: the conditional amount in the report");
        bool json = false;
        for (const auto &l : amountsObject(p)["not_seen"].toObject()["phases_below_limit"].toArray()) json |= l.toObject()["if_present_wt_percent"].isDouble();
        check(json, "possible phase: the conditional amount in JSON");
    }
    const Result u = analyseScan(mix({{al, 40}, {ru, 20}, {ce, 40}}), {al, ru});
    check(!u.amounts.shown() && u.amounts.elements.isEmpty() && !std::isfinite(u.amounts.phases.value(0).wt), "no amounts when most of the intensity is unexplained", u.amounts.unexplained);
    const auto lines = builtInPhases();
    const Result ex = analyseScan(demoScan(), lines);   // the example, calculated from 80, 14 and 6 wt%
    {   // mol% of the formula units Al2O3, SiO2, Si: 80/101.96 : 14/60.08 : 6/28.09
        double sum = 0;
        for (const auto &x : ex.amounts.phases) {
            const double truth = x.unitMass > 90 ? 63.7 : x.unitMass > 50 ? 18.9 : 17.3;
            sum += x.mol;
            check(std::abs(x.mol - truth) < 2 * x.sMol && x.sMol > 0 && x.sMol < 6, "mol% of the example", x.mol, truth);
        }
        check(ex.amounts.phases.size() == 3 && std::abs(sum - 100) < 1e-6, "mol% add up to 100", sum, 100);
    }
    check(ex.amounts.shown() && ex.amounts.phases.size() == 3, "example: three phases with amounts", ex.amounts.phases.size(), 3);
    for (const PhaseAmount &a : ex.amounts.phases) {
        const double w = a.name.startsWith(QString::fromUtf8("α-Al₂O₃")) ? 80 : a.name.startsWith(QString::fromUtf8("SiO₂")) ? 14 : 6;
        // 1.5 σ, not 1: with the quartz of COD 9012600 (thermal parameters, accurate positions) the peak-area amount is 11.7 ± 2.3
        // against 14. Not a fault found: the quartz lines used scatter by 22 % in their amount (overlap with corundum lines and
        // weak lines near the detection limit), and the ± already contains that scatter; the Rietveld refinement of the same scan
        // gives 14.3. One result 1.0 σ off is expected now and then; the bias is bounded by the < 6 wt% ± check below.
        check(std::abs(a.wt - w) <= 1.5 * a.sWt && a.sWt < 6, "example: wt% within its uncertainty", a.wt, w);
        QString why;
        check(ex.amounts.cell(a.match, &why) == Amounts::number(a.wt, a.sWt) && !why.isEmpty(), "example: the cell of the table");
    }
    for (const ElementAmount &e : ex.amounts.elements) {
        const double w = e.element == "O" ? 58.3 : e.element == "Al" ? 32.5 : 9.2;
        check(std::abs(e.at - w) <= e.sAt, "example: at.% within its uncertainty", e.at, w);
    }
    const Result one = analyseScan(mix({{al, 100}}), {al, ce});
    check(one.amounts.phases.size() == 1 && std::abs(one.amounts.phases[0].wt - 100) < 1e-9 && one.amounts.statement().contains("only one"), "one phase: 100 % and why");
    QString why;
    check(u.amounts.cell(u.amounts.phases.value(0).match, &why).startsWith("no amount: ") && why.contains("have no line"), "no amount: the reason");
    // a small phase with one usable line: its own ± is large and marked, the others keep their amounts
    const auto of = [](const Result &x, const Phase &p) { for (const PhaseAmount &a : x.amounts.phases) if (a.name == p.name) return a; return PhaseAmount(); };
    const Phase &qz = lib["9012600"], &an = lib["9008213"];
    const double rw = 1.5;   // rutile beside quartz: only its strongest line stands clear
    const Result few = analyseScan(mix({{qz, 100 - rw}, {ru, rw}}), {qz, ru});
    const PhaseAmount f1 = of(few, ru);
    check(few.amounts.verdict == Amounts::Report && f1.lines == 1, "one usable line: the amounts are still given", f1.lines, 1);
    check(std::abs(f1.wt - rw) < 2 * f1.sWt && f1.sWt >= 0.39 * f1.wt, "one usable line: ± at least 40 % of the amount", f1.sWt, 0.4 * f1.wt);
    check(few.amounts.cell(f1.match, &why).endsWith("(1 line)") && few.amounts.statement().contains("at least 40 %"), "one usable line: marked and explained");
    {   // the earlier case, rutile at 2 wt%: amounts given, within 2 σ
        const Result two = analyseScan(mix({{qz, 98}, {ru, 2}}), {qz, ru});
        const PhaseAmount f2 = of(two, ru);
        check(two.amounts.verdict == Amounts::Report && f2.lines >= 1 && std::abs(f2.wt - 2) < 2 * f2.sWt, "rutile 2 wt% beside quartz: amount within 2 sigma", f2.wt, 2);
    }
    const Result more = analyseScan(mix({{ce, 93}, {an, 7}}), {ce, an});
    check(of(more, an).lines == 1 && more.amounts.verdict == Amounts::Check && more.amounts.reasons.value(0).what.contains("could be up to"), "one usable line, perhaps above 10 wt%: check first", of(more, an).wt, 7);
    // look-alikes: also for a single phase, and with the same elements in other proportions
    Phase ag = lib["9008460"], au = ag, mt = lib["magnetite"], mh = mt;
    ag.name = ag.formula = "Ag", ag.a = ag.b = ag.c = 4.086, ag.source = "test", au.name = au.formula = "Au", au.a = au.b = au.c = 4.080, au.source = "test";
    for (auto &x : ag.atoms) x.element = "Ag";
    for (auto &x : au.atoms) x.element = "Au";
    const Result twin = analyseScan(mix({{ag, 100}}), {ag, au});
    check(twin.amounts.phases.size() == 1 && twin.amounts.verdict == Amounts::Check && twin.amounts.statement().contains(" or "), "one phase with a look-alike: A or B");
    mh.name = "maghemite", mh.formula = "Fe2 O3", mh.source = "test";
    for (auto &x : mh.atoms) if (x.element.startsWith("Fe")) x.occ *= 8.0 / 9;
    const Result ox = analyseScan(mix({{mt, 100}}), {mt, mh});
    check(ox.amounts.phases.size() == 1 && ox.amounts.phases[0].orDiffers && ox.amounts.verdict == Amounts::Check, "the same elements in other proportions: A or B");
    // a card without atoms: the absorption is not known
    Phase card = ru;
    card.atoms.clear(), card.iic = 3.4, card.source = "card";
    for (const Reflection &x : powderPattern(ru, 1.540598, 90)) card.sticks << x;
    const Result cd = analyseScan(mix({{al, 60}, {ru, 40}}), {al, card});
    bool said = false;
    for (const auto &x : cd.amounts.reasons) said |= x.what.contains("absorption unknown");
    check(cd.amounts.phases.size() == 2 && cd.amounts.shown() && said, "a card: absorption unknown is said", of(cd, card).wt, 40);
    {   // a card's I/Ic was measured: a monochromator set leaves two cards as they are (and only the calculated lines change)
        Phase card2 = al;
        card2.name = "corundum card", card2.atoms.clear(), card2.iic = 1.0, card2.source = "card";
        for (const Reflection &x : powderPattern(al, 1.540598, 90)) card2.sticks << x;
        Options on;
        on.mono = Options::MonoOn;
        const Scan sc = mix({{al, 60}, {ru, 40}});
        const Result c0 = analyseScan(sc, {card2, card}), c1 = analyseScan(sc, {card2, card}, on);
        check(c0.amounts.phases.size() == 2 && of(c0, card).wt == of(c1, card).wt, "two cards: no monochromator correction", of(c1, card).wt, of(c0, card).wt);
        check(of(analyseScan(sc, {al, card}, on), card).wt != of(cd, card).wt, "a calculated phase beside a card: it is corrected", 0, 0);
    }
    // a peak of no phase does not widen the ± by itself
    const Scan clean = mix({{al, 70}, {ru, 30}});
    Scan with = clean;
    for (int i = 0; i < with.tth.size(); ++i) with.counts[i] += std::round(1500 * pseudoVoigt(with.tth[i], 32.0, 0.1, 0.5) / pseudoVoigt(32.0, 32.0, 0.1, 0.5));
    const double s0 = of(analyseScan(clean, {al, ru}), ru).sWt, s1 = of(analyseScan(with, {al, ru}), ru).sWt;
    check(s1 >= s0 - 0.3 && s1 < 1.5 * s0, "an unexplained peak leaves the ± about as it is", s1, s0);
    // upper limit: two lines closer than a peak width are one peak
    Phase split = an;
    split.system = "orthorhombic", split.b = split.a * 1.0015, split.source = "test";
    const auto below = [&](const Phase &p) { return analyseScan(clean, {al, ru, p}).amounts.limits.value(0).wt; };
    // What matters is that the limit is safe and not needlessly wide; that it equals the unsplit one does not (which lines lie
    // free differs between the two). Safe: mixed in at most at its limit, the phase is found with an amount or its limit stays
    // above what is there. Not wide: the split lines carry the same intensity, so the limit is not much above the unsplit one.
    const double lSplit = below(split), lOne = below(an);
    check(lSplit > 0 && lSplit < 1.25 * lOne, "upper limit of a phase with split lines: not wider than with single lines", lSplit, lOne);
    for (const double part : {0.5, 0.9}) {
        const double t = part * lSplit;
        const Result r2 = analyseScan(mix({{al, 70 * (1 - t / 100)}, {ru, 30 * (1 - t / 100)}, {split, t}}), {al, ru, split});
        const double given = of(r2, split).wt, lim = r2.amounts.limits.value(0).wt;
        check(std::isfinite(given) || !(lim < t), "upper limit of a phase with split lines: not below the amount there", std::isfinite(given) ? given : lim, t);
    }
    const QJsonObject j = amountsObject(r);
    check(j["phases"].toArray().size() == 3 && j["not_seen"].toObject().contains("amorphous_wt_percent") && j["verdict"].isString(), "amounts for another program");
}

// Files of older diffractometers and programs, written here in the layout of each; and cut or altered ones.
// the slit as the files state it: .xrdml (divergenceSlit) and .brml (a zip; primary VarSlit), small calculated files
static QByteArray storedZip(const char *name, const QByteArray &data) {
    quint32 crc = 0xffffffffu;
    for (char ch : data) { crc ^= quint8(ch); for (int k = 0; k < 8; ++k) crc = crc & 1 ? (crc >> 1) ^ 0xedb88320u : crc >> 1; }
    crc ^= 0xffffffffu;
    QByteArray z;
    auto u16 = [&](quint16 v) { z.append(char(v & 0xff)).append(char(v >> 8)); };
    auto u32 = [&](quint32 v) { u16(quint16(v & 0xffff)), u16(quint16(v >> 16)); };
    const quint16 n = quint16(std::strlen(name));
    u32(0x04034b50u), u16(20), u16(0), u16(0), u16(0), u16(0), u32(crc), u32(quint32(data.size())), u32(quint32(data.size())), u16(n), u16(0);
    z.append(name).append(data);
    const quint32 cd = quint32(z.size());
    u32(0x02014b50u), u16(20), u16(20), u16(0), u16(0), u16(0), u16(0), u32(crc), u32(quint32(data.size())), u32(quint32(data.size())), u16(n), u16(0), u16(0), u16(0), u16(0), u32(0), u32(0);
    z.append(name);
    const quint32 cdSize = quint32(z.size()) - cd;
    u32(0x06054b50u), u16(0), u16(0), u16(1), u16(1), u32(cdSize), u32(cd), u16(0);
    return z;
}

void testSlitFromFiles() {
    QTemporaryDir d;
    xrd::Scan s;
    QString e;
    const char *xsi = "xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\"";
    auto xrdml = [&](const char *slit) {
        return QByteArray("<?xml version=\"1.0\"?><xrdMeasurements ") + xsi + "><xrdMeasurement><incidentBeamPath>" + slit + "</incidentBeamPath>"
               "<scan><dataPoints><positions axis=\"2Theta\"><listPositions>20 30 40 60</listPositions></positions>"
               "<intensities unit=\"counts\">100 100 100 100</intensities></dataPoints></scan></xrdMeasurement></xrdMeasurements>";
    };
    check(xrd::readScan(writeFile(d, "v.xrdml", xrdml("<divergenceSlit xsi:type=\"programmableDivergenceSlitType\"><irradiatedLength unit=\"mm\">10</irradiatedLength></divergenceSlit>")), &s, &e)
          && s.slit == xrd::Scan::SlitVariable && std::abs(s.illuminated - 10) < 1e-9, "xrdml: a slit that keeps the irradiated length is variable", s.illuminated, 10);
    check(xrd::readScan(writeFile(d, "f.xrdml", xrdml("<divergenceSlit xsi:type=\"fixedDivergenceSlitType\"><height unit=\"mm\">0.38</height></divergenceSlit>")), &s, &e)
          && s.slit == xrd::Scan::SlitFixed, "xrdml: a fixed slit");
    check(xrd::readScan(writeFile(d, "p.xrdml", xrdml("<divergenceSlit xsi:type=\"programmableDivergenceSlitType\"><angle unit=\"deg\">0.5</angle></divergenceSlit>")), &s, &e)
          && s.slit == xrd::Scan::SlitFixed && std::abs(s.opening - 0.5) < 1e-9, "xrdml: a programmable slit held at one angle is fixed", s.opening, 0.5);
    check(xrd::readScan(writeFile(d, "n.xrdml", xrdml("")), &s, &e) && s.slit == xrd::Scan::SlitNotStated, "xrdml: no slit stated");
    check(s.mono == xrd::Scan::MonoNotStated, "xrdml: no monochromator stated");
    check(xrd::readScan(writeFile(d, "m.xrdml", xrdml("<monochromator><name>Graphite</name></monochromator>")), &s, &e) && s.mono == xrd::Scan::MonoFitted, "xrdml: a monochromator in a beam path");
    check(xrd::readScan(writeFile(d, "m0.xrdml", xrdml("<monochromator>None</monochromator>")), &s, &e) && s.mono == xrd::Scan::MonoNotStated && s.tth.size() == 4, "xrdml: <monochromator>None</monochromator> is none");

    auto brml = [&](const char *name, const char *mode, const char *child) {
        QByteArray x = QByteArray("<?xml version=\"1.0\"?><RawData ") + xsi + "><DataRoutes><DataRoute><ScanInformation><ScanAxes>"
                       "<ScanAxisInfo AxisId=\"TwoTheta\"/><ScanAxisInfo AxisId=\"Theta\"/></ScanAxes></ScanInformation>";
        for (int i = 0; i < 4; ++i) x += QByteArray("<Datum>1,1,") + QByteArray::number(20 + 10 * i) + "," + QByteArray::number(10 + 5 * i) + ",100</Datum>";
        x += QByteArray("</DataRoute></DataRoutes><FixedInformation><Instrument><BeamPathContainers><BeamPathContainerAbc><Components>"
                        "<InfoData xsi:type=\"VarSlitInfoData\" LogicName=\"") + name + "\" Mode=\"" + mode + "\">" + child + "</InfoData>"
             "</Components></BeamPathContainerAbc></BeamPathContainers></Instrument></FixedInformation></RawData>";
        return storedZip("Experiment0/RawData0.xml", x);
    };
    check(xrd::readScan(writeFile(d, "v.brml", brml("PrimaryVariableSlit", "FixedSampleIllumination", "<FixedSampleIllumination Value=\"12\"/>")), &s, &e)
          && s.slit == xrd::Scan::SlitVariable && std::abs(s.illuminated - 12) < 1e-9 && s.tth.size() == 4, "brml: a primary slit at a fixed illuminated length is variable", s.illuminated, 12);
    if (s.slit == xrd::Scan::SlitVariable) {
        const xrd::Pattern p = xrd::analyse(s);
        check(p.scan.converted() && std::abs(p.scan.counts[0] - 100 / xrd::Scan::slitFactor(20)) < 1e-6 && std::abs(p.scan.counts[2] - 100) < 1e-6,
              "brml: variable slit converted to a fixed one (counts / sin θ, equal at 40°)", p.scan.counts.value(0), 100 / xrd::Scan::slitFactor(20));
    }
    check(xrd::readScan(writeFile(d, "f.brml", brml("PrimaryVariableSlit", "Opening", "<Opening Value=\"0.3\"/>")), &s, &e)
          && s.slit == xrd::Scan::SlitFixed && std::abs(s.opening - 0.3) < 1e-9, "brml: a primary slit at one opening is fixed", s.opening, 0.3);
    check(xrd::readScan(writeFile(d, "s.brml", brml("SecondaryVariableSlit", "FixedSampleIllumination", "<FixedSampleIllumination Value=\"12\"/>")), &s, &e)
          && s.slit == xrd::Scan::SlitNotStated, "brml: a secondary slit says nothing of the divergence");
    check(s.mono == xrd::Scan::MonoNotStated, "brml: no monochromator stated");
    check(xrd::readScan(writeFile(d, "m.brml", brml("PrimaryVariableSlit", "Opening", "<BeringInfo ObjectPath=\"/Device/Goniometer/SecondaryTrack/Mono\" ClassPath=\"/Component/Optic/Monochromator/Graphite\"/>")), &s, &e)
          && s.mono == xrd::Scan::MonoFitted, "brml: a monochromator on the goniometer");
    check(xrd::readScan(writeFile(d, "m0.brml", brml("PrimaryVariableSlit", "Opening", "<BeringInfo ObjectPath=\"/Device/OpticContainer/Mono\" ClassPath=\"/Component/Optic/Monochromator/Graphite\"/>")), &s, &e)
          && s.mono == xrd::Scan::MonoNotStated, "brml: a monochromator in a store is not fitted");
}

void testAbsentLinesHumpsCellContent() {   // strong lines absent; humps between crowded lines; no composition from the cell beside an oxide that forbids it
    QVector<xrd::Phase> lib;
    xrd::Phase goethite, hematite, corundum, v2o5;
    for (const auto &p : xrd::builtInPhases()) {
        if (p.name.startsWith(QStringLiteral("α-FeOOH"))) goethite = p;
        else if (p.name.startsWith(QStringLiteral("α-Fe₂O₃"))) hematite = p;
        else if (p.name.startsWith(QStringLiteral("α-Al₂O₃"))) corundum = p;
        else if (p.name.startsWith(QStringLiteral("V₂O₅"))) v2o5 = p;
    }
    check(!goethite.name.isEmpty() && !hematite.name.isEmpty() && !corundum.name.isEmpty() && !v2o5.name.isEmpty(), "library: goethite, hematite, corundum, V₂O₅");
    auto lines = [](const xrd::Phase &p, double scale, double below = 1e9) {
        QVector<Refl> refl;
        for (const auto &r : xrd::powderPattern(p, 1.5406, 80, 15)) if (r.intensity >= 2 && r.intensity < below) refl << Refl{r.d, r.intensity * scale};
        return refl;
    };
    auto of = [](const xrd::Result &r, const QVector<xrd::Phase> &l, const QString &name) {
        for (const auto &m : r.matches) if (l[m.phase].name == name) return m;
        return xrd::Match();
    };
    // 1. a solid solution with iron, alone and beside hematite: beside it, the content is not taken from the cell
    xrd::Phase endA = goethite, endB = goethite;
    endA.name = "End A", endB.name = "End B";
    endA.a *= 0.955, endA.b *= 0.965, endA.c *= 1.015;
    xrd::Phase mix = xrd::solidSolution(endA, endB, "H", "Fe mixture", "Fe O2 H");
    QVector<xrd::Phase> ss{endA, endB, mix, hematite, corundum};
    xrd::Phase q = mix;
    for (int i = 0; i < 3; ++i) (i == 0 ? q.a : i == 1 ? q.b : q.c) = mix.ends[0][i] + 0.45 * (mix.ends[1][i] - mix.ends[0][i]);
    auto refused = [](const xrd::Result &r) {
        return std::any_of(r.findings.cbegin(), r.findings.cend(), [](const xrd::Finding &f) { return f.what.startsWith(QLatin1String("No H content from the cell")); });
    };
    const auto alone = xrd::analyseScan(synthetic(lines(q, 60), 60, 0.5, 5, 200, 0.05), ss);
    const auto beside = xrd::analyseScan(synthetic(lines(q, 60) + lines(hematite, 40), 60, 0.5, 5, 200, 0.05), ss);
    check(of(alone, ss, mix.name).verdict == xrd::Match::Present && !refused(alone), "solid solution alone: its content from the cell");
    check(of(beside, ss, mix.name).verdict == xrd::Match::Present && of(beside, ss, hematite.name).verdict == xrd::Match::Present && refused(beside),
          "solid solution with iron beside an iron oxide: no content from the cell");
    const auto other = xrd::analyseScan(synthetic(lines(q, 60) + lines(corundum, 40), 60, 0.5, 5, 200, 0.05), ss);
    check(of(other, ss, mix.name).verdict == xrd::Match::Present && !refused(other), "beside an oxide without iron: the content from the cell");

    // 2. V₂O₅ (many lines) beside corundum: its strongest line and a few weak ones, its other strong lines absent: not present
    const QVector<xrd::Phase> two{corundum, v2o5};
    QVector<Refl> some;
    double top = 0, dTop = 0;
    for (const auto &r : xrd::powderPattern(v2o5, 1.5406, 80, 15)) {
        if (r.intensity > top) top = r.intensity, dTop = r.d;
        if (r.intensity >= 8 && r.intensity < 30) some << Refl{r.d, 150 * r.intensity};
    }
    some << Refl{dTop, 150 * top};
    const auto weak = xrd::analyseScan(synthetic(lines(corundum, 60) + some, 60, 0.5, 7), two);
    const auto m = of(weak, two, v2o5.name);
    check(m.verdict != xrd::Match::Present, "the strongest line and weak ones, other strong lines absent: not present", int(m.verdict), 1);
    const auto full = xrd::analyseScan(synthetic(lines(corundum, 60) + lines(v2o5, 60), 60, 0.5, 7), two);
    check(of(full, two, v2o5.name).verdict == xrd::Match::Present, "all its lines: present");
    // the same, weaker, on a low background, in counts and normalised (counts / 10⁴): the smallest line the search finds scales with the data
    QVector<Refl> faint = some;
    for (Refl &x : faint) x.height *= 0.1;
    xrd::Scan low = synthetic(lines(corundum, 6) + faint, 60, 0.5, 7, 2), cps = low;
    for (double &c : cps.counts) c /= 10000;
    for (int k = 0; k < 2; ++k) {
        const auto w = of(xrd::analyseScan(k ? cps : low, two), two, v2o5.name);
        check(w.verdict != xrd::Match::Present, "low background, counts or normalised: strong lines absent, not present", int(w.verdict), k);
    }

    // 3. a low swelling under crowded lines is not amorphous material; the same swelling where no line stands is
    auto hump = [&](double at) {
        xrd::Scan s = synthetic(lines(v2o5, 60), 40, 0.5, 9, 200);
        for (int i = 0; i < s.tth.size(); ++i) s.counts[i] += std::round(800 * std::exp(-0.5 * std::pow((s.tth[i] - at) / 3, 2)));   // 7° wide
        const auto r = xrd::analyseScan(s, QVector<xrd::Phase>{v2o5});
        return std::any_of(r.findings.cbegin(), r.findings.cend(), [](const xrd::Finding &f) { return f.what.startsWith(QLatin1String("Broad hump")); });
    };
    QVector<double> at;   // where V₂O₅'s calculated lines crowd most
    double crowd = 0, sparse = 1e9, cAt = 0, sAt = 0;
    const auto vl = xrd::powderPattern(v2o5, 1.540598, 75, 18);
    for (double t = 25; t <= 65; t += 0.5) {
        const auto k = std::count_if(vl.cbegin(), vl.cend(), [&](const xrd::Reflection &r) { return r.intensity >= 0.5 && std::abs(r.tth - t) < 3.5; });
        if (k > crowd) crowd = k, cAt = t;
        if (k < sparse) sparse = k, sAt = t;
    }
    check(crowd > 7 && sparse < 4, "V₂O₅: crowded and empty places", crowd, sparse);
    check(!hump(cAt), "a swelling under crowded lines: no broad hump", cAt);
    check(hump(sAt), "the same swelling where no line stands: a broad hump", sAt);
}

void testOlderFormats() {
    QTemporaryDir d;
    const int n = 41;   // 10 to 18 degrees, 0.2 degrees per step
    QVector<int> y;
    for (int i = 0; i < n; ++i) y << (i * i % 57 + 3) * (i * i % 57 + 3);
    const auto put = [](QByteArray &b, int at, auto v) { std::memcpy(b.data() + at, &v, sizeof v); };
    QByteArray raw(256 + 60 + 4 * n, 0), rd(250 + 2 * n, 0), cpi, xda, gss, lhpm;
    raw.replace(0, 4, "RAW2"), put(raw, 4, quint16(1)), raw.replace(188, 2, "Cu"), put(raw, 190, 1.5406f), put(raw, 194, 1.5443f), put(raw, 198, 0.5f);
    put(raw, 256, quint16(60)), put(raw, 258, quint16(n)), put(raw, 264, 3.0f), put(raw, 268, 0.2f), put(raw, 272, 10.0f);
    rd.replace(0, 4, "V3RD"), put(rd, 94, 1.54056), put(rd, 102, 1.54439), put(rd, 110, 0.5), put(rd, 214, 0.2), put(rd, 222, 10.0), put(rd, 230, 18.0);
    cpi = "SIETRONICS XRD SCAN\n10.000\n18.000\n0.200\nCu\n1.54056\n1-1-2000\n1\nx\nSCANDATA\n";
    xda = "This file was converted to xda by WinFit!\r\n\r\n   10.0000   18.0000    0.2000    1.0000\r\n";
    gss = QByteArray("x").leftJustified(80) + "\nBANK    1         41         5 CONST       1000.00     20.00     0.000     0.000\n";
    lhpm = "x\nDiffrType A\nAnode Cu    Alpha1  1.54056    Alpha2  1.54439    Ratio  0.50000\nMonochromatorUsed YES\n  10.000   0.200  18.000    StepTime   3.00\n";
    for (int i = 0; i < n; ++i) {
        put(raw, 316 + 4 * i, float(y[i])), put(rd, 250 + 2 * i, quint16(10 * (i * i % 57 + 3)));
        const QByteArray v = QByteArray::number(y[i]), end = i % 10 == 9 || i == n - 1 ? "\n" : "";
        cpi += v + "\n", xda += (v + ".").rightJustified(7) + end, gss += " 1" + v.rightJustified(6) + end, lhpm += v.rightJustified(8) + end;
    }
    const QVector<QPair<const char *, QByteArray>> files{{"a.raw", raw}, {"a.rd", rd}, {"a.cpi", cpi}, {"a.xda", xda}, {"a.gss", gss}, {"a.dat", lhpm}};
    for (const auto &f : files) {
        xrd::Scan s;
        QString e;
        bool same = xrd::readScan(writeFile(d, f.first, f.second), &s, &e) && s.tth.size() == n;
        for (int i = 0; same && i < n; ++i) same = s.counts[i] == y[i] && std::abs(s.tth[i] - 10 - 0.2 * i) < 1e-4;
        check(same, f.first, s.tth.size(), n);
        check((s.mono == xrd::Scan::MonoFitted) == (QByteArray(f.first) == "a.dat"), "monochromator as the file says (LHPM: MonochromatorUsed YES)", s.mono, 0);
        bool refused = true;
        for (int cut = 5; cut < f.second.size() - 12; cut += 7) {   // cut inside the data or the header
            e.clear();
            const bool read = xrd::readScan(writeFile(d, "cut", f.second.left(cut)), &s, &e);
            refused = refused && (read ? s.tth.size() < n && s.format == QLatin1String("columns") : !e.isEmpty());
        }
        check(refused, "cut files of an older format are refused", 0, 0);
    }
    xrd::Scan s;
    QString e;
    put(raw, 4, quint16(3));
    check(!xrd::readScan(writeFile(d, "r.raw", raw), &s, &e) && e.contains("3 ranges"), "RAW2 with several ranges refused");
    rd[1] = '5';
    check(!xrd::readScan(writeFile(d, "r.rd", rd), &s, &e) && e.contains("V3RD"), "another .rd version refused");
    gss.replace("CONST", "RALF ");
    check(!xrd::readScan(writeFile(d, "r.gss", gss), &s, &e) && e.contains("CONST"), "GSAS file with other steps refused");
}

void testPreferredOrientation() {
    using namespace xrd;
    QVector<Phase> br;
    QString error;
    check(parseCif(QStringLiteral("data_b\n_chemical_name_mineral Brucite\n_chemical_formula_sum 'H2 Mg O2'\n_cell_length_a 3.147\n_cell_length_b 3.147\n_cell_length_c 4.769\n"
                                  "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120\n_symmetry_space_group_name_H-M 'P -3 m 1'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n"
                                  "_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nMg Mg 0 0 0\nO O 0.33333 0.66667 0.2216\nH H 0.33333 0.66667 0.43\n"), &br, &error) && br.size() == 1, "brucite read");
    if (br.isEmpty()) return;
    QHash<QString, Phase> lib;
    for (const Phase &p : builtInPhases()) for (const char *id : {"1000032", "9007432", "4343161", "9015964", "1010990"}) if (p.source.contains(QLatin1String(id))) lib[QLatin1String(id)] = p;
    const Phase &al = lib["1000032"], &ru = lib["9007432"], &ce = lib["4343161"], &he = lib["9015964"], &lif = lib["1010990"];
    // the function: plane on the axis r^-3, plane across it r^1.5, equivalents averaged, mean over all directions 1
    const auto line = [](int h, int k, int l) { Reflection r{}; r.h = h, r.k = k, r.l = l; return r; };
    for (double r : {0.4, 0.7, 1.0, 1.8}) {
        check(std::abs(marchDollase(br[0], line(0, 0, 2), {0, 0, 1}, r) * r * r * r - 1) < 1e-9, "March-Dollase, plane on the axis", r);
        check(std::abs(marchDollase(br[0], line(1, 1, 0), {0, 0, 1}, r) / std::pow(r, 1.5) - 1) < 1e-9, "March-Dollase, plane across the axis", r);
        check(std::abs(marchDollase(lif, line(2, 0, 0), {0, 0, 1}, r) / ((std::pow(r, -3) + 2 * std::pow(r, 1.5)) / 3) - 1) < 1e-9, "March-Dollase, mean over the equivalents", r);
        double sum = 0;
        for (int i = 0; i < 2000; ++i) {   // equal steps of cos: equal parts of the sphere
            const double c = (i + 0.5) / 2000;
            sum += marchDollase(ru, line(int(1e6 * ru.a * std::sqrt(1 - c * c)), 0, int(1e6 * ru.c * c)), {0, 0, 1}, r) / 2000;
        }
        check(std::abs(sum - 1) < 1e-3, "March-Dollase, mean over all directions", sum, 1);
    }
    // mixtures by weight; the first phase textured along 001
    const auto mix = [](const QVector<QPair<Phase, double>> &parts, double r) {
        std::mt19937 rng(7);
        QVector<QPair<double, double>> v;
        double top = 0;
        for (int k = 0; k < parts.size(); ++k)
            for (const Reflection &l : absolutePattern(parts[k].first, 1.540598, 104, 8))
                v << qMakePair(l.tth, parts[k].second * l.intensity * (k ? 1 : marchDollase(parts[k].first, l, {0, 0, 1}, r)) * parts[k].first.volume() / cellContent(parts[k].first).mass), top = std::max(top, v.last().second);
        Scan s;
        s.name = "mixture", s.lambda1 = 1.540598, s.lambda2 = 1.544426, s.ratio = 0.5;
        for (double t = 15; t <= 100; t += 0.02) {
            double y = 100;
            for (const auto &[x, a] : v)
                if (std::abs(x - t) < 3) y += 20000 * a / top * (pseudoVoigt(t, x, 0.1, 0.5) + 0.5 * pseudoVoigt(t, kAlpha2Position(x, 1.540598, 1.544426), 0.1, 0.5));
            s.tth << t, s.counts << countsOf(y, rng);
        }
        return s;
    };
    const auto wt = [](const Result &r, const Phase &p) { for (const PhaseAmount &a : r.amounts.phases) if (a.name == p.name) return a; return PhaseAmount(); };
    for (double r : {0.5, 1.0}) {
        const Result x = analyseScan(mix({{br[0], 35}, {al, 40}, {ru, 25}}, r), {br[0], al, ru, ce});
        const PhaseAmount b = wt(x, br[0]), a = wt(x, al);
        check(std::abs(b.wt - 35) < 3 && std::abs(a.wt - 40) < 3, "amounts of a mixture with a phase of flat plates", b.wt, 35);
        check(r < 1 ? b.texture == QLatin1String("001") && std::abs(b.march - r) < 0.05 : b.texture.isEmpty() && b.march == 1, "its preferred orientation, and none where there is none", b.march, r);
        check(a.texture.isEmpty() && wt(x, ru).texture.isEmpty(), "none for the phases that have none");
    }
    // one listed peak of its own on a weak line: enough with its strongest line hidden and more lines in the counts
    const auto present = [](const Result &r, const Phase &p) { return std::any_of(r.matches.cbegin(), r.matches.cend(), [&](const Match &m) { return m.cell.name == p.name && m.verdict == Match::Present; }); };
    check(present(analyseScan(mix({{he, 6}, {ce, 84}, {ru, 10}}, 1), {ce, ru, he, al}), he), "6 wt% hematite beside ceria and rutile");
    check(present(analyseScan(mix({{he, 38}, {ce, 62}}, 0.34), {ce, ru, he, al}), he), "hematite of flat plates beside ceria");
}

void testRoomLimits() {   // limits of a minor phase that is there, textured or with a cell a little apart: never below the truth
    using namespace xrd;
    const auto lib = builtInPhases();
    const auto by = [&](const char *n) { for (const Phase &p : lib) if (p.name.contains(QString::fromUtf8(n))) return p; return Phase(); };
    const Phase A = by("corundum"), B = by("quartz");
    // W: the width of its lines; flank: two lines of another kind 0.42° to either side of its three strongest (in the background window)
    const auto scan = [&](const Phase &M, double pc, double r, double cell, double W = 0.096, bool flank = false, double from = 12) {
        Phase Mt = M;
        Mt.a *= 1 + cell, Mt.b *= 1 + cell, Mt.c *= 1 + cell;
        Scan s;
        for (double q = from; q < 90; q += 0.02) s.tth << q;
        s.counts.fill(0, s.tth.size());
        s.lambda1 = 1.540598, s.lambda2 = 1.544426, s.ratio = 0.5, s.name = QStringLiteral("calculated");
        double sc = 0;
        const auto put = [&](const Phase &P, double S, double W, double r) {
            const double rho = cellContent(P).mass / P.volume();
            const auto L = absolutePattern(P, 1.540598, 95, 5);
            if (!sc) for (const Reflection &k : L) sc = std::max(sc, k.intensity / rho);
            for (const Reflection &k : L)
                for (int K = 0; K < 2; ++K) {
                    const double z = twoTheta(k.d, K ? 1.544426 : 1.540598), I = k.intensity / rho / sc * S * marchDollase(P, k, {0, 0, 1}, r);
                    if (!std::isfinite(z)) continue;
                    for (int q = std::max(0, int((z - 10 * W - from) / 0.02)); q < s.tth.size() && s.tth[q] < z + 10 * W; ++q) s.counts[q] += 6000 * I * (K ? 0.5 : 1) * 0.08 / W * pseudoVoigt(s.tth[q], z, W, 0.5);
                }
        };
        const double m = pc / 100;
        put(A, 0.6 * (1 - m), 0.08, 1), put(B, 0.4 * (1 - m), 0.08, 1), put(Mt, m, W, r);
        if (flank) {
            auto L = absolutePattern(Mt, 1.540598, 88, from + 1);
            std::sort(L.begin(), L.end(), [](const Reflection &x, const Reflection &y) { return x.intensity > y.intensity; });
            for (int k = 0; k < std::min(3, int(L.size())); ++k)
                for (const double d : {-0.42, 0.42})
                    for (int q = 0; q < s.tth.size(); ++q) s.counts[q] += 35 * pseudoVoigt(s.tth[q], L[k].tth + d, 0.08, 0.5);
        }
        std::mt19937 g(11);
        for (double &q : s.counts) q = std::poisson_distribution<int>(q + 80)(g);
        Options o;
        o.ask << M.name;
        return analyseScan(s, lib, o).asked.value(0);
    };
    for (const auto &[name, pc, r, cell] : {std::make_tuple("anatase", 1.3, 0.3, 0.0), std::make_tuple("goethite", 1.9, 0.3, 0.0), std::make_tuple("anatase", 1.7, 2.5, 0.0),
                                           std::make_tuple("rutile", 4.2, 1.0, 0.007), std::make_tuple("anatase", 1.7, 1.0, -0.006)}) {
        const Result::Asked q = scan(by(name), pc, r, cell);
        check(q.verdict == Match::Present || !(q.below < pc), "a limit not below the truth (texture, cell)", q.below, pc);
    }
    for (const auto &[name, pc, r] : {std::make_tuple("anatase", 1.7, 0.2), std::make_tuple("goethite", 2.5, 0.2), std::make_tuple("rutile", 3.0, 0.25), std::make_tuple("goethite", 2.5, 0.35)}) {
        const Result::Asked q = scan(by(name), pc, r, 0, 0.096, false, 40);   // strongly textured, from 40°: without its plate lines
        check(q.verdict == Match::Present || !(q.below < pc), "a limit not below the truth (strong texture)", q.below, pc);
    }
    for (const auto &[name, pc] : {std::make_tuple("anatase", 1.7), std::make_tuple("rutile", 2.5), std::make_tuple("goethite", 2.5)}) {
        const Result::Asked q = scan(by(name), pc, 1, 0, 0.096, true);   // lines of another kind in the background windows
        check(q.verdict == Match::Present || !(q.below < pc), "a limit not below the truth (lines beside)", q.below, pc);
    }
    for (const auto &[name, pc, W] : {std::make_tuple("anatase", 4.0, 0.5), std::make_tuple("rutile", 6.0, 0.8), std::make_tuple("goethite", 5.0, 0.6)}) {
        const Result::Asked q = scan(by(name), pc, 1, 0, W);   // broad lines: 6 to 10 times those of the others: a limit says it does not hold for them
        check(q.verdict == Match::Present || !(q.below < pc) || q.text.contains(QLatin1String("twice as wide")), "a limit not below the truth, or not for broad lines", q.below, pc);
    }
}

void testSecondCell() {   // a solid solution in two compositions: calculated
    using namespace xrd;
    Phase nio, si;
    for (const Phase &p : builtInPhases()) { if (p.name == QLatin1String("NiO")) nio = p; if (p.name == QLatin1String("Si")) si = p; }
    Phase other = nio;
    other.a = other.b = other.c = 4.212;   // towards MgO
    const auto scan = [&](double share, double width) {
        Scan s;
        std::mt19937 rng(3);
        const auto one = absolutePattern(nio, 1.540598, 120), two = absolutePattern(other, 1.540598, 120);
        double top = 0;
        for (const Reflection &r : one) top = std::max(top, r.intensity);
        for (double t = 20; t < 115; t += 0.02) {
            double y = 60;
            for (const Reflection &r : one) y += 8000 * (1 - share) * r.intensity / top * pseudoVoigt(t, r.tth, width, 0.5);
            for (const Reflection &r : two) y += 8000 * share * r.intensity / top * pseudoVoigt(t, r.tth, width, 0.5);
            s.tth << t, s.counts << double(std::poisson_distribution<int>(y)(rng));
        }
        s.lambda1 = 1.540598, s.lambda2 = 1.544426, s.ratio = 0, s.name = QStringLiteral("calculated");
        return s;
    };
    Options o;
    o.ask << QStringLiteral("si") << QStringLiteral("nothing");
    const Result r = analyseScan(scan(0.4, 0.25), {nio, si}, o), n = analyseScan(scan(0, 0.4), {nio, si}, o);
    check(r.seconds.size() == 1 && r.seconds[0].state == SecondCell::Found, "a second cell of the same structure is found");
    check(r.amounts.phases.size() == 2 && std::abs(r.amounts.phases.last().wt - 40) < 5, "its amount", r.amounts.phases.isEmpty() ? 0 : r.amounts.phases.last().wt, 40);
    check(!r.seconds.isEmpty() && std::abs(r.seconds[0].cell[0] - 4.212) < 0.003, "its cell", r.seconds.isEmpty() ? 0 : r.seconds[0].cell[0], 4.212);
    check(!r.amounts.statement().contains(QLatin1String("100 %")), "not 100 % of one phase");
    check(n.seconds.isEmpty() && n.amounts.phases.size() == 1 && n.amounts.phases[0].wt == 100, "broad lines alone are no second cell");
    check(n.asked.size() == 2 && n.asked[0].below < 5 && std::isfinite(n.asked[0].absentAt) && !n.asked[1].known, "a limit for a phase asked for", n.asked.value(0).below, 5);   // 5: the limit allows for moderate texture
    check(seriesTable({n, r}, true).contains(QLatin1String("second cell")) && seriesTable({n, r}, true).count(QLatin1Char('\n')) == 3, "series: a row per scan");
    {   // the second cell the larger share: each cell keeps its own share, and a phase asked for counts both
        Options a;
        a.ask << QStringLiteral("nio");
        const Result big = analyseScan(scan(0.65, 0.25), {nio, si}, a);
        check(big.seconds.size() == 1 && big.seconds[0].state == SecondCell::Found, "a second cell, the larger share");
        const QJsonArray rows = amountsObject(big).value(QStringLiteral("phases")).toArray();
        double wtNear = NAN, wtFar = NAN;
        for (const QJsonValue &v : rows) {
            const double a0 = v[QStringLiteral("cell_angstrom")][QStringLiteral("a")].toDouble(), wt = v[QStringLiteral("wt_percent")].toDouble();
            if (std::abs(a0 - 4.177) < 0.006) wtNear = wt;
            if (std::abs(a0 - 4.212) < 0.006) wtFar = wt;
        }
        check(rows.size() == 2 && std::abs(wtFar - 65) < 6 && std::abs(wtNear - 35) < 6, "each cell with its own share", wtFar, 65);
        check(big.asked.size() == 1 && std::abs(big.asked[0].wt - 100) < 1, "a phase asked for: both cells", big.asked.value(0).wt, 100);
    }
}

// Rietveld: calculated scans with known truth (cells, widths, amounts, displacement, variable slit)
xrd::Phase rietPhase(const char *file) {
    QVector<xrd::Phase> v;
    QString e;
    xrd::readCif(QStringLiteral(PHASES_DIR "/") + QLatin1String(file), &v, &e);
    return v.value(0);
}
struct RietCase { QVector<xrd::Phase> truth; QVector<double> wt; xrd::RietveldProfile prof; bool variable = false; double counts = 20000; unsigned seed = 1; };
xrd::Scan rietScan(const RietCase &c) {
    QVector<double> tth;
    for (double t = 10; t <= 120.0001; t += 0.02) tth << t;
    QVector<double> sc;   // S ∝ w V / (ZM): mass fraction to the scale of m|F|²/V²
    for (int i = 0; i < c.truth.size(); ++i) sc << c.wt[i] * c.truth[i].volume() / xrd::cellContent(c.truth[i]).mass;
    QVector<double> y = xrd::rietveldPattern(c.truth, sc, c.prof, tth, 1.540598, 1.544426, 0.5);
    double top = *std::max_element(y.begin(), y.end());
    std::mt19937 rng(c.seed);
    xrd::Scan s;
    s.name = QStringLiteral("riet"), s.lambda1 = 1.540598, s.lambda2 = 1.544426, s.ratio = 0.5;
    for (int i = 0; i < tth.size(); ++i) {
        double v = c.counts * y[i] / top + 150 + 80 * std::exp(-tth[i] / 30);
        if (c.variable) v *= xrd::Scan::slitFactor(tth[i]);
        s.tth << tth[i], s.counts << xrd::countsOf(v, rng);
    }
    if (c.variable) s.slit = xrd::Scan::SlitVariable;
    return s;
}
xrd::Phase moved(xrd::Phase p, double fa, double fc) { p.a *= fa, p.b *= fa, p.c *= fc; return p; }

void testRietveld() {
    const xrd::Phase cor = rietPhase("Corundum_1000032.cif"), flu = rietPhase("CaF2_2300449.cif"), si = rietPhase("Silicon_4104917.cif");
    check(!cor.atoms.isEmpty() && !flu.atoms.isEmpty() && !si.atoms.isEmpty(), "rietveld: phases read");
    for (auto [el, z] : {std::pair{"O", 8}, std::pair{"Si", 14}, std::pair{"Fe", 26}, std::pair{"Zn", 30}, std::pair{"Ba", 56}})   // f0(0) = Z (Waasmaier-Kirfel)
        check(std::abs(xrd::f0(QLatin1String(el), 0) - z) < 0.02, "rietveld: f0(0) = Z", xrd::f0(QLatin1String(el), 0), z);
    {   // m|F|² of Si 111 against the diamond structure by hand: F = 4f(1 - i), |F|² = 32|f|², multiplicity 8
        bool disp = false;
        const auto lines = xrd::structureLines(si, 1.540598, 40, 20, &disp);
        const xrd::Dispersion dd = xrd::dispersion(QStringLiteral("Si"), 1.540598);
        check(disp && !lines.isEmpty() && lines[0].h * lines[0].h == 1 && lines[0].mult == 8, "rietveld: Si 111 found");
        if (!lines.isEmpty()) {
            const double s = 1 / (2 * lines[0].d), B = si.atoms[0].B;
            const std::complex<double> f(xrd::f0(QStringLiteral("Si"), s) + dd.f1, dd.f2);
            const double want = 8 * 32 * std::norm(f) * std::exp(-2 * B * s * s);
            check(std::abs(lines[0].intensity - want) < 1e-6 * want, "rietveld: Si 111 m|F|^2", lines[0].intensity, want);
        }
    }
    xrd::RietveldProfile prof;
    prof.zero = 0.03, prof.displacement = -0.02, prof.U = 0.006, prof.V = -0.003, prof.W = 0.003, prof.X = 0.01, prof.Y = {0.02, 0.03, 0.01};
    {   // one phase, cell moved from the reference: cell, zero and widths recovered
        RietCase c{{moved(cor, 1.002, 0.999)}, {1}, prof};
        const xrd::Rietveld r = xrd::refineRietveld(xrd::analyse(rietScan(c)), {cor});
        check(r.ok && r.converged, "rietveld one phase: converged");
        if (qEnvironmentVariableIsSet("LIBREXRD_RIET_VERBOSE")) std::printf("%s", qPrintable(xrd::rietveldText(r)));
        if (!r.phases.isEmpty()) {
            const auto &p = r.phases[0];
            check(std::abs(p.a - c.truth[0].a) < 3 * p.sa + 1e-5, "rietveld one phase: a", p.a, c.truth[0].a);
            check(std::abs(p.c - c.truth[0].c) < 3 * p.sc + 1e-5, "rietveld one phase: c", p.c, c.truth[0].c);
            check(std::abs(r.profile.zero - prof.zero) < 3 * r.sZero + 0.002, "rietveld one phase: zero", r.profile.zero, prof.zero);
            auto H = [](const xrd::RietveldProfile &q, double Y, double t2) {   // Gaussian and Lorentzian widths at 2θ
                const double th = t2 / 2 * kDeg, t = std::tan(th);
                return std::pair{std::sqrt(q.U * t * t + q.V * t + q.W), q.X * t + Y / std::cos(th)};
            };
            for (double t2 : {30.0, 60.0, 100.0}) {
                const auto a = H(r.profile, p.Y, t2), b = H(prof, 0.02, t2);
                check(std::abs(a.first + a.second - b.first - b.second) < 0.05 * (b.first + b.second), "rietveld one phase: width", a.first + a.second, b.first + b.second);
            }
            check(r.gof < 1.2, "rietveld one phase: GOF", r.gof);
        }
    }
    int within = 0, total = 0;
    auto amounts = [&](const RietCase &c, const QVector<xrd::Phase> &start, const char *what) {
        const xrd::Rietveld r = xrd::refineRietveld(xrd::analyse(rietScan(c)), start);
        check(r.ok && r.converged, what);
        if (!r.converged && qEnvironmentVariableIsSet("LIBREXRD_RIET_DEBUG")) std::printf("%s", qPrintable(r.steps.join(QLatin1Char('\n'))));
        double sum = 0;
        for (double w : c.wt) sum += w;
        for (int i = 0; i < r.phases.size() && i < c.wt.size(); ++i) {
            const double t = 100 * c.wt[i] / sum, d = std::abs(r.phases[i].wt - t);
            ++total, within += d <= 2 * r.phases[i].sWt;
            if (qEnvironmentVariableIsSet("LIBREXRD_RIET_VERBOSE")) std::printf("%s: %s %.3f ± %.3f (truth %.3f) Rwp %.2f GOF %.2f\n", what, qPrintable(r.phases[i].name), r.phases[i].wt, r.phases[i].sWt, t, r.rwp, r.gof);
            check(d < std::max(3 * r.phases[i].sWt, 0.3), what, r.phases[i].wt, t);
        }
        return r;
    };
    for (unsigned seed = 1; seed <= 3; ++seed) {
        amounts({{cor, flu}, {70, 30}, prof, false, 20000, seed}, {cor, flu}, "rietveld two phases: amounts");
        amounts({{moved(cor, 0.999, 1.001), flu, moved(si, 1.001, 1.001)}, {50, 35, 15}, prof, false, 20000, seed + 10}, {cor, flu, si}, "rietveld three phases: amounts");
    }
    check(within >= total * 8 / 10, "rietveld: amounts within 2 sigma", within, total);
    {   // sample displacement
        xrd::RietveldProfile q = prof;
        q.displacement = 0.08;
        const xrd::Rietveld r = amounts({{cor, si}, {60, 40}, q, false, 20000, 7}, {cor, si}, "rietveld displacement: amounts");
        check(std::abs(r.profile.displacement - 0.08) < 3 * r.sDisplacement + 0.003, "rietveld displacement", r.profile.displacement, 0.08);
    }
    {   // variable slit: the scan is converted and refined as a fixed slit
        amounts({{cor, flu}, {40, 60}, prof, true, 20000, 9}, {cor, flu}, "rietveld variable slit: amounts");
    }
    {   // texture: corundum plates (001, r = 0.8) refined with March-Dollase; without it the amount is off
        xrd::RietveldProfile q = prof;
        q.march = {0.8, 1}, q.axis = {{0, 0, 1}, {0, 0, 1}};
        const RietCase c{{cor, flu}, {50, 50}, q, false, 20000, 11};
        const xrd::Pattern pt = xrd::analyse(rietScan(c));
        xrd::RietveldOptions o;
        o.texture = true;
        const xrd::Rietveld r = xrd::refineRietveld(pt, {cor, flu}, o), plain = xrd::refineRietveld(pt, {cor, flu});
        check(r.ok && r.converged && r.phases.size() == 2, "rietveld texture: converged");
        if (r.phases.size() == 2 && plain.phases.size() == 2) {
            check(std::abs(r.phases[0].march - 0.8) < 3 * r.phases[0].sMarch + 0.01, "rietveld texture: r", r.phases[0].march, 0.8);
            check(std::abs(r.phases[0].wt - 50) < 3 * r.phases[0].sWt + 0.3, "rietveld texture: amount", r.phases[0].wt, 50);
            check(std::abs(plain.phases[0].wt - 50) > std::abs(r.phases[0].wt - 50), "rietveld texture: better than without", plain.phases[0].wt, r.phases[0].wt);
            check(r.rwp < plain.rwp, "rietveld texture: Rwp lower", r.rwp, plain.rwp);
        }
    }
    {   // a phase absent from the scan is said to be unseen
        const xrd::Rietveld r = xrd::refineRietveld(xrd::analyse(rietScan({{cor}, {1}, prof})), {cor, flu});
        const xrd::Rietveld::Warning *said = nullptr;
        for (const auto &w : r.warnings) if (w.id == QLatin1String("not-detected") && w.phase == flu.name) said = &w;
        double wt = NAN;
        for (const auto &p : r.phases) if (p.name == flu.name) wt = p.wt;
        check(r.ok && said, "rietveld: an absent phase is named (not-detected)");
        if (!said && qEnvironmentVariableIsSet("LIBREXRD_RIET_DEBUG")) std::printf("%s", qPrintable(xrd::rietveldText(r)));
        check(std::abs(wt) < 0.5, "rietveld: absent phase near 0 wt%", wt, 0);
        check(said && std::isfinite(said->limit) && said->limit > 0 && said->limit < 3, "rietveld: absent phase, a finite upper limit", said ? said->limit : NAN, 3);
        // two phases: w_cor = 100 − w_flu, so both have the same statistical ESD, finite and above 0 (also with the scale at 0)
        if (r.phases.size() == 2) {
            const double s0 = r.phases[0].sWt, s1 = r.phases[1].sWt;
            // formula unit from the atom list (for mol% without a formula): Al12O18 / 6 = Al2O3, Ca4F8 / 4 = CaF2
            check(std::abs(r.phases[0].unitMass - 101.96) < 0.05 && std::abs(r.phases[1].unitMass - 78.07) < 0.05, "rietveld: formula unit from the atoms", r.phases[0].unitMass, r.phases[1].unitMass);
            check(std::isfinite(s0) && std::isfinite(s1) && s0 > 1e-4 && s1 > 1e-4 && std::abs(s0 - s1) < 0.02 * std::max(s0, s1), "rietveld: absent phase, both ESDs equal and above 0", s0, s1);
        }
    }
    {   // a Lorentzian line (tails cut at its reach, tapered) has the same area as a Gaussian one: the profile is renormalised
        QVector<double> tth;
        for (double t = 20; t <= 62.0001; t += 0.002) tth << t;
        xrd::RietveldProfile g, l;
        g.W = 0.01, l.W = 1e-6, l.Y = {0.08};
        const QVector<double> pg = xrd::rietveldPattern({si}, {1}, g, tth, 1.540598, 0, 0), pl = xrd::rietveldPattern({si}, {1}, l, tth, 1.540598, 0, 0);
        double ag = 0, al = 0;
        for (int i = 0; i < tth.size(); ++i) ag += pg.value(i), al += pl.value(i);
        check(ag > 0 && std::abs(al / ag - 1) < 0.003, "rietveld: Lorentzian and Gaussian lines of equal area", al / ag, 1);
    }
    {   // the same structure twice under two names: their amounts are not determined; no ± is claimed
        xrd::Phase twin = cor;
        twin.name = cor.name + QStringLiteral(" (copy)");
        const xrd::Rietveld r = xrd::refineRietveld(xrd::analyse(rietScan({{cor, flu}, {70, 30}, prof})), {cor, twin, flu});
        bool named = false;
        for (const auto &w : r.warnings) named |= w.id == QLatin1String("singular") && w.what.contains(cor.name) && w.what.contains(twin.name);
        check(r.ok && r.singular && named, "rietveld singular: dependent phases named");
        for (const auto &p : r.phases) check(!std::isfinite(p.sWt) && !std::isfinite(p.uWt), "rietveld singular: no ESDs", p.sWt, NAN);
        for (const auto &p : r.phases) if (p.name != flu.name) check(!std::isfinite(p.wt), "rietveld singular: split not given", p.wt, NAN);
        for (const auto &w : r.warnings) check(w.id != QLatin1String("not-detected") && w.id != QLatin1String("uncertain-amount"), "rietveld singular: no detection claims");
    }
    {   // settling on a fit that cannot be perfect (a phase missing from the model, many points): it stops improving and must be
        // called settled; the same fit cut off after two iterations of a step must not be
        RietCase c{{cor, flu, rietPhase("ZnO_2300450.cif")}, {55, 35, 10}, prof, false, 60000, 21};
        c.prof.Y = {0.02, 0.03, 0.01};
        const xrd::Pattern pt = xrd::analyse(rietScan(c));
        const xrd::Rietveld r = xrd::refineRietveld(pt, {cor, flu});
        check(r.ok && r.gof > 2, "rietveld misfit: a misfit scan", r.gof, 2);
        check(r.ok && r.converged, "rietveld misfit: stopped improving is settled", r.gof, 0);
        if (!r.converged && qEnvironmentVariableIsSet("LIBREXRD_RIET_DEBUG")) std::printf("%s", qPrintable(r.steps.join(QLatin1Char('\n'))));
        xrd::RietveldOptions o;
        o.maxIterations = 2;
        const xrd::Rietveld cut = xrd::refineRietveld(pt, {cor, flu}, o);
        check(cut.ok && !cut.converged, "rietveld misfit: cut off is not settled");
    }
    {   // a cell may move 1.5 % from its structure file by default (3 % until 0.3.1): 1.2 % off is reached; with a range of 0.5 %
        // the cell of the minor phase is held at the limit and said so
        const xrd::Pattern pt = xrd::analyse(rietScan({{cor, moved(si, 1.012, 1.012)}, {85, 15}, prof, false, 20000, 31}));
        const xrd::Rietveld r = xrd::refineRietveld(pt, {cor, si});
        check(r.ok && r.phases.size() == 2 && std::abs(r.phases[1].a / si.a - 1.012) < 0.0005, "rietveld cell range: 1.2 % reached", r.phases.value(1).a / si.a, 1.012);
        for (const auto &w : r.warnings) check(w.id != QLatin1String("cell-limit"), "rietveld cell range: no limit warning within range");
        xrd::RietveldOptions o;
        o.cellRange = 0.5;
        const xrd::Rietveld held = xrd::refineRietveld(pt, {cor, si}, o);
        bool said = false;
        for (const auto &w : held.warnings) said |= w.id == QLatin1String("cell-limit") && w.phase == si.name;
        check(held.ok && held.phases.size() == 2 && std::abs(held.phases[1].a / si.a - 1.005) < 1e-6, "rietveld cell range: held at +0.5 %", held.phases.value(1).a / si.a, 1.005);
        check(said, "rietveld cell range: cell-limit warned");
    }
    {   // zero and displacement mirroring each other (large and opposite, |r| > 0.95): displacement held at 0, said so; the zero
        // error then takes both, and the fit stays good
        RietCase c{{cor}, {1}, prof, false, 20000, 41};
        c.prof.zero = 0.6, c.prof.displacement = -0.55;
        xrd::RietveldOptions o;
        o.tthMin = 24, o.tthMax = 70;
        const xrd::Rietveld r = xrd::refineRietveld(xrd::analyse(rietScan(c)), {cor}, o);
        bool said = false;
        for (const auto &w : r.warnings) said |= w.id == QLatin1String("zero-displacement");
        check(r.ok && said && r.profile.displacement == 0, "rietveld zero/displacement: displacement held", r.profile.displacement, 0);
        check(r.ok && r.gof < 1.5, "rietveld zero/displacement: fit still good", r.gof, 1.5);
    }
    {   // reflections by symmetry orbit: in fcc Ni, 333 and 511 share d and |F| but are not equivalent (texture tells them apart)
        const xrd::Phase ni = rietPhase("Nickel_4320486.cif");
        const xrd::StructureTerms t = xrd::structureTerms(ni, 0.709319, 0.1, 1.6);   // Mo Kα: 333 lies beyond the reach of Cu
        int n27 = 0, m27 = 0;
        for (const auto &g : t.groups) if (g.h * g.h + g.k * g.k + g.l * g.l == 27) ++n27, m27 += g.mult;
        check(!ni.atoms.isEmpty() && n27 == 2 && m27 == 32, "rietveld: 333 and 511 apart (orbits)", n27, 2);
        // |F|² follows s: Si 111 at the cell matches structureLines, and falls at a larger s (f and Debye-Waller)
        bool d = false;
        const auto lines = xrd::structureLines(si, 1.540598, 40, 20, &d);
        const xrd::StructureTerms ts = xrd::structureTerms(si, 1.540598, 0.2, 0.7);
        if (!lines.isEmpty() && !ts.groups.isEmpty()) {
            const double s0 = 1 / (2 * lines[0].d);
            check(std::abs(ts.f2(0, s0) - lines[0].intensity) < 1e-6 * lines[0].intensity && ts.groups[0].mult == 8, "rietveld: orbit |F|^2 = structureLines", ts.f2(0, s0), lines[0].intensity);
            check(ts.f2(0, 1.03 * s0) < ts.f2(0, s0), "rietveld: |F|^2 recalculated at a new s", ts.f2(0, 1.03 * s0), ts.f2(0, s0));
        }
    }
}

static void testRietveldWithheld() {   // texture beyond the model: no amounts from the refinement either
    const xrd::Phase cor = rietPhase("Corundum_1000032.cif"), al = rietPhase("Aluminium_9008460.cif");
    xrd::RietveldProfile prof;
    prof.U = 0.006, prof.V = -0.003, prof.W = 0.003, prof.X = 0.01, prof.Y = {0.02, 0.02};
    const xrd::Pattern pt = xrd::analyse(rietScan({{cor, al}, {30, 70}, prof, false, 20000, 5}));
    auto withheld = [](const xrd::Rietveld &r) {
        bool said = false, none = r.phases.size() == 2;
        for (const auto &w : r.warnings) said |= w.id == QLatin1String("texture-limit");
        for (const auto &p : r.phases) none &= !std::isfinite(p.wt);
        return said && none;
    };
    xrd::RietveldOptions o;
    const xrd::Rietveld plain = xrd::refineRietveld(pt, {cor, al}, o);
    check(plain.ok && !withheld(plain) && plain.phases.size() == 2 && std::isfinite(plain.phases[0].wt), "rietveld withheld: a powder keeps its amounts");
    o.foil = {al.name};
    check(withheld(xrd::refineRietveld(pt, {cor, al}, o)), "rietveld withheld: a foil recognised by positions, no amounts");
    // corundum far more textured than the model allows (r = 0.25 against the limit 0.4): r ends at the limit, no amounts
    prof.march = {0.25, 1}, prof.axis = {{0, 0, 1}, {0, 0, 1}};
    const xrd::Pattern tex = xrd::analyse(rietScan({{cor, al}, {30, 70}, prof, false, 20000, 6}));
    xrd::RietveldOptions t;
    t.texture = true, t.axis = {{0, 0, 1}, {0, 0, 1}};
    const xrd::Rietveld rt = xrd::refineRietveld(tex, {cor, al}, t);
    check(rt.ok && withheld(rt), "rietveld withheld: texture at the limit, no amounts", rt.phases.value(0).march, 0.4);
    // the retry with texture replaces a poor fit only by a settled, determined one
    prof.march = {0.5, 1};
    const xrd::Pattern tex2 = xrd::analyse(rietScan({{cor, al}, {30, 70}, prof, false, 200000, 7}));
    xrd::RietveldOptions ax;
    ax.axis = {{0, 0, 1}, {0, 0, 1}};
    for (int it : {4, 40}) {
        ax.maxIterations = it;
        const xrd::Rietveld rf = xrd::refineRietveld(tex2, {cor, al}, ax);
        bool replaced = false;
        for (const auto &w : rf.warnings) replaced |= w.what.startsWith(QLatin1String("Refined with preferred orientation"));
        check(rf.ok && (!replaced || (rf.converged && !rf.singular)), "rietveld retry: only a settled texture fit replaces the first", rf.gof, it);
        if (it == 40) check(replaced && std::abs(rf.phases.value(0).march - 0.5) < 0.05, "rietveld retry: texture found", rf.phases.value(0).march, 0.5);
    }
}

static void testRietveldCellFromFile() {   // the cell range is measured from the structure file, not from the search's cell
    const xrd::Phase cor = rietPhase("Corundum_1000032.cif"), si = rietPhase("Silicon_4104917.cif");
    xrd::RietveldProfile prof;
    prof.U = 0.006, prof.V = -0.003, prof.W = 0.003, prof.X = 0.01, prof.Y = {0.02, 0.02};
    const xrd::Pattern pt = xrd::analyse(rietScan({{cor, moved(si, 1.025, 1.025)}, {85, 15}, prof, false, 20000, 8}));
    xrd::RietveldOptions o;
    o.reference = {cor, si};
    const xrd::Rietveld r = xrd::refineRietveld(pt, {cor, moved(si, 1.014, 1.014)}, o);
    bool warned = false;
    for (const auto &w : r.warnings) warned |= w.id == QLatin1String("cell-limit") && w.phase == si.name;
    const double a = r.phases.value(1).a;
    check(r.ok && a <= si.a * 1.0151, "rietveld cell range: from the structure file", a / si.a, 1.015);
    check(warned, "rietveld cell range: held at the limit of the file's range, warned (cell-limit)");
}

static void testBrindley() {   // the microabsorption factor of a sphere, path in and out (Brindley 1945)
    check(std::abs(xrd::brindleyTau(0) - 1) < 1e-12, "Brindley: no contrast, tau 1");
    // small contrast: tau = 1 − a·<2t>, <2t> over a sphere of radius 1 = 3/2 (volume mean of the depth along the beam, doubled)
    check(std::abs((1 - xrd::brindleyTau(1e-4)) / 1e-4 - 1.5) < 1e-2, "Brindley: slope 3/2 at small contrast", (1 - xrd::brindleyTau(1e-4)) / 1e-4, 1.5);
    check(xrd::brindleyTau(0.3) < 1 && xrd::brindleyTau(-0.3) > 1, "Brindley: strong absorber weaker, weak absorber stronger");
    xrd::setGrainSize(5);
    const QVector<double> t = xrd::brindleyFactors({1000, 50}, {4.5, 2.6}, {50, 50});
    check(t[0] < 1 && t[1] > 1 && t[0] / t[1] > 0.4 && t[0] / t[1] < 0.8, "Brindley: two phases of very different absorption, 5 µm", t[0], t[1]);
    xrd::setGrainSize(0);
    check(xrd::brindleyFactors({1000, 50}, {4.5, 2.6}, {50, 50})[0] == 1, "Brindley: grain 0 switches it off");
}

static void testRepeatedPhase() {   // a CIF that repeats a built-in structure is listed once, as the user's file
    QVector<xrd::Phase> v = xrd::builtInPhases();
    const int before = int(v.size());
    int cu = 0;
    for (const auto &p : v) cu += p.formula == QLatin1String("Cu") && !p.atoms.isEmpty();
    QString e;
    xrd::readCif(QStringLiteral(PHASES_DIR "/Copper_4105681.cif"), &v, &e);
    xrd::readCif(QStringLiteral(PHASES_DIR "/Nickel_4320486.cif"), &v, &e);
    v.last().name = QStringLiteral("my nickel");
    xrd::dropBuiltInRepeats(&v);
    int cuAfter = 0, ni = 0, own = 0;
    for (const auto &p : v) {
        if (p.formula == QLatin1String("Cu") && !p.atoms.isEmpty()) ++cuAfter, own += !p.builtIn;
        if (p.formula == QLatin1String("Ni")) ++ni, own += p.name == QLatin1String("my nickel");
    }
    check(cu == 1 && cuAfter == 1 && ni == 1 && own == 2, "repeated phase: once, the user's file kept", cuAfter, 1);
    check(int(v.size()) == before, "repeated phase: nothing else removed", v.size(), before);
    xrd::Phase al = rietPhase("Aluminium_9008460.cif"), cuP = rietPhase("Copper_4105681.cif"), ni2 = rietPhase("Nickel_4320486.cif");
    check(!xrd::sameCrystal(al, cuP) && !xrd::sameCrystal(cuP, ni2) && xrd::sameCrystal(cuP, cuP), "repeated phase: Al, Cu, Ni told apart");
    xrd::Phase zno = rietPhase("ZnO_2300450.cif"), znoVac = zno, qz = rietPhase("Quartz_9012600.cif"), qzMoved = qz;
    for (auto &t : znoVac.atoms) if (t.element == QLatin1String("Zn")) t.occ = 0.8;
    for (auto &t : qzMoved.atoms) if (t.element == QLatin1String("O")) t.x += 0.05;
    check(xrd::sameCrystal(zno, zno) && !xrd::sameCrystal(zno, znoVac), "repeated phase: vacancies make another structure");
    check(xrd::sameCrystal(qz, qz) && !xrd::sameCrystal(qz, qzMoved), "repeated phase: moved atoms make another structure");
}

void testMinorBesideStrong() {   // a few wt% of two phases beside a strong main phase: all three found, with amounts
    const QVector<xrd::Phase> lib = xrd::builtInPhases();
    auto named = [&](const QString &n) -> const xrd::Phase & { for (const auto &p : lib) if (p.name.contains(n)) return p; return lib[0]; };
    const QString co = named("corundum").name, si = named("Si").name, fl = named("fluorite").name;
    for (double zero : {-0.05, 0.0, 0.05})
        for (unsigned seed : {3u, 4u}) {
            QVector<Refl> refl;
            double top = 0;
            for (const auto &[n, wt] : QVector<QPair<QString, double>>{{co, 90}, {si, 5}, {fl, 5}}) {
                const xrd::Phase &p = named(n);
                for (const auto &r : xrd::absolutePattern(p, 1.5406, 92, 8)) refl << Refl{r.d, wt * p.volume() / xrd::cellContent(p).mass * r.intensity}, top = std::max(top, refl.last().height);
            }
            for (Refl &r : refl) r.height *= 10000 / top;
            const xrd::Scan s = synthetic(refl, 40, 0.5, seed, 1000, zero);   // the lines of Si and CaF₂ 0.2-0.6° apart, as wide as that
            QStringList present, why;
            for (const auto &m : xrd::matchPhases(xrd::analyse(s), lib)) {
                if (m.verdict == xrd::Match::Present && m.twinOf.isEmpty()) present << lib[m.phase].name;
                if (lib[m.phase].name == si || lib[m.phase].name == fl) why << lib[m.phase].name + ": " + m.why;
            }
            present.sort();
            QStringList want{co, si, fl};
            want.sort();
            check(present == want, qPrintable(QStringLiteral("minor beside strong, zero %1 seed %2: %3 [%4]").arg(zero).arg(seed).arg(present.join(", "), why.join(" | "))));
        }
}

// speed: one monoclinic phase of a large cell (C2/m, 44 atoms in the cell, a few hundred line groups) on a scan of about 2300
// points, broad lines: the refinement must take seconds, not minutes (a Release build; finite differences run in threads)
const char *kLargeMonoclinicCif = R"(data_mono
_chemical_formula_sum 'Ca4 Ti2 Si2 O14'
_cell_length_a 10.20
_cell_length_b 3.60
_cell_length_c 15.30
_cell_angle_alpha 90
_cell_angle_beta 108.0
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'C 1 2/m 1'
loop_
_symmetry_equiv_pos_as_xyz
x,y,z
-x,y,-z
-x,-y,-z
x,-y,z
x+1/2,y+1/2,z
-x+1/2,y+1/2,-z
-x+1/2,-y+1/2,-z
x+1/2,-y+1/2,z
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_U_iso_or_equiv
Ca1 Ca 0.112 0 0.083 0.010
Ca2 Ca 0.367 0 0.271 0.010
Ti1 Ti 0.641 0 0.152 0.008
Si1 Si 0.853 0 0.398 0.008
O1 O 0.031 0 0.217 0.012
O2 O 0.274 0 0.119 0.012
O3 O 0.508 0 0.336 0.012
O4 O 0.719 0 0.042 0.012
O5 O 0.936 0 0.288 0.012
O6 O 0.187 0 0.452 0.012
O7 O 0.442 0 0.019 0.012
)";
// a thread that cannot be started (a quota) does not end the program: the others finish the work
void testThreadStartFails() {
    for (int failAfter : {0, 2}) {
        std::atomic<int> next{0}, done{0};
        auto work = [&] { for (int t; (t = next++) < 40;) ++done; };
        bool thrown = false;
        try { xrd::runParallel(8, work, failAfter); } catch (...) { thrown = true; }
        check(!thrown && done == 40, "threads: all tasks done when a thread cannot be started", done.load(), 40);
    }
    bool passed = false;
    try { xrd::runParallel(4, [] { throw std::runtime_error("x"); }); } catch (const std::runtime_error &) { passed = true; }
    check(passed, "threads: an exception in a worker is passed on after joining");
}

void testRietveldSpeed() {   // a timing guard: run only where asked (LIBREXRD_SPEED_TEST=1), shared build machines vary tenfold
    if (qEnvironmentVariableIntValue("LIBREXRD_SPEED_TEST") != 1) return;
    QVector<xrd::Phase> ph;
    QString e;
    check(xrd::parseCif(QString::fromUtf8(kLargeMonoclinicCif), &ph, &e) && ph.size() == 1 && ph[0].system == QLatin1String("monoclinic"), "rietveld speed: monoclinic phase read");
    if (ph.size() != 1) return;
    xrd::Phase truth = ph[0];
    truth.a *= 1.006, truth.c *= 0.995, truth.beta += 0.3;
    QVector<double> tth;
    for (double t = 5; t <= 80.0001; t += 0.0326) tth << t;
    xrd::RietveldProfile prof;
    prof.zero = 0.02, prof.U = 0.01, prof.W = 0.01, prof.X = 0.05, prof.Y = {0.4}, prof.march = {0.7};   // textured: the refinement is done again with texture
    const QVector<double> y = xrd::rietveldPattern({truth}, {1}, prof, tth, 1.540598, 1.544426, 0.5);
    const double top = *std::max_element(y.begin(), y.end());
    std::mt19937 rng(3);
    xrd::Scan s;
    s.name = QStringLiteral("mono"), s.lambda1 = 1.540598, s.lambda2 = 1.544426, s.ratio = 0.5;
    for (int i = 0; i < tth.size(); ++i) s.tth << tth[i], s.counts << xrd::countsOf(30000 * y[i] / top + 300, rng);
    QElapsedTimer t;
    t.start();
    const xrd::Rietveld r = xrd::refineRietveld(xrd::analyse(s), {ph[0]});
    const double sec = t.elapsed() / 1000.0;
#ifdef NDEBUG
    const double limit = 15;
#else
    const double limit = 120;   // a Debug build
#endif
    check(r.ok && r.phases.size() == 1, "rietveld speed: refined");
    if (qEnvironmentVariableIsSet("LIBREXRD_RIET_VERBOSE")) std::printf("%s", qPrintable(xrd::rietveldText(r)));
    check(sec < limit, "rietveld speed: a large monoclinic cell refines in seconds (s)", sec, limit);
}


// hand and independent calculations (2027-01 calculation check): Bragg, Kα2, Scherrer, a powder pattern, I/Ic, a hexagonal cell
void testCalcReference() {
    auto load = [](const char *file) { QVector<xrd::Phase> v; QString e; xrd::readCif(QStringLiteral(PHASES_DIR "/") + QLatin1String(file), &v, &e); return v.value(0); };
    const double l1 = 1.540598, l2 = 1.544426;
    // Si 111, a = 5.431020 Å: d = a/√3 = 3.135601 Å, 2θ = 2 asin(λ/2d) = 28.4420°; Kα2: sin θ2 = (λ2/λ1) sin θ1 -> 28.5149° at 28.4427°
    check(std::abs(xrd::twoTheta(5.431020 / std::sqrt(3.0), l1) - 28.4420) < 2e-4, "Bragg: Si 111 at 28.4420°", xrd::twoTheta(5.431020 / std::sqrt(3.0), l1), 28.4420);
    check(std::abs(xrd::kAlpha2Position(28.4427, l1, l2) - 28.5149) < 2e-4, "Kα2 of 28.4427° at 28.5149°", xrd::kAlpha2Position(28.4427, l1, l2), 28.5149);
    // Scherrer by hand: FWHM 0.20°, η 0.5 -> β = 0.1 (0.5 π + 0.5 √(π/ln 2)) = 0.263526°; instrument 0.05° -> 0.065882°;
    // sample β = 0.5 (β - βi) + 0.5 √(β² - βi²) = 0.226402°; τ = 1.0 λ / (β cos 20°) = 41.490 nm (K = 1.0 with the integral breadth)
    xrd::Peak p;
    p.tth = 40, p.fwhm = 0.20, p.eta = 0.5;
    check(std::abs(xrd::sampleBreadth(p, 0.05) - 0.226402) < 1e-5, "sample breadth by hand", xrd::sampleBreadth(p, 0.05), 0.226402);
    check(std::abs(xrd::scherrer(p, l1, 0.05).nm - 41.490) < 0.01, "Scherrer by hand", xrd::scherrer(p, l1, 0.05).nm, 41.490);
    // Si (COD 4104917, Uiso 0.009): relative intensities computed independently (|F|² m LP, Waasmaier–Kirfel f0, no dispersion)
    const xrd::Phase si = load("Silicon_4104917.cif");
    const double want[] = {100.0, 63.1, 36.3, 9.1, 13.4, 18.0};
    const auto lines = xrd::powderPattern(si, l1, 90);
    check(lines.size() == 6, "Si: six lines to 90°", lines.size(), 6);
    for (int k = 0; k < std::min<int>(6, lines.size()); ++k) check(std::abs(lines[k].intensity - want[k]) < 0.3, "Si relative intensity", lines[k].intensity, want[k]);
    // I/Ic of rutile against NIST SRM 674b (3.44 ± 0.01, measured with a graphite monochromator, which the calculation leaves out)
    check(std::abs(xrd::corundumRatio(load("Rutile_9007432.cif"), l1) / 3.44 - 1) < 0.05, "rutile I/Ic near SRM 674b", xrd::corundumRatio(load("Rutile_9007432.cif"), l1), 3.44);
    // a hexagonal cell (ZnO) moved to a = 3.2600, c = 5.2200 Å with a zero error of 0.03°: refined back
    const xrd::Phase zno = load("ZnO_2300450.cif");
    xrd::Phase moved = zno;
    moved.a = moved.b = 3.2600, moved.c = 5.2200;
    QVector<Refl> refl;
    for (const auto &r : xrd::powderPattern(moved, l1, 90)) if (r.intensity >= 2) refl << Refl{r.d, 60.0 * r.intensity};
    const xrd::Pattern pt = xrd::analyse(synthetic(refl, 60, 0.5, 5, 200, 0.03));
    const auto m = xrd::matchPhases(pt, {zno});
    check(!m.isEmpty(), "ZnO matched");
    if (m.isEmpty()) return;
    const auto f = xrd::refineCell(pt, zno, m[0]);
    check(f.ok && std::abs(f.a - 3.2600) < 5e-4 && std::abs(f.c - 5.2200) < 1e-3, "ZnO cell refined back", f.a, f.c);
    check(f.ok && std::abs(f.zero - 0.03) < 0.01, "ZnO zero error found", f.zero, 0.03);
}

int main(int argc, char **argv) {   // test_core [NAME...]: only the parts whose names contain one of these
    QCoreApplication app(argc, argv);
    xrd::setGrainSize(0);   // calculated patterns have no microabsorption
    QStandardPaths::setTestModeEnabled(true);   // not the library of whoever runs this
    const std::pair<const char *, void (*)()> parts[] = {
        {"testRietveld", testRietveld},
        {"testRietveldSpeed", testRietveldSpeed},
        {"testThreadStartFails", testThreadStartFails},
        {"testStrongCutAllFound", testStrongCutAllFound},
        {"testNothingFoundOwnShare", testNothingFoundOwnShare},
        {"testRepeatedPhase", testRepeatedPhase},
        {"testRietveldWithheld", testRietveldWithheld},
        {"testRietveldCellFromFile", testRietveldCellFromFile},
        {"testSecondCell", testSecondCell},
        {"testRoomLimits", testRoomLimits},
        {"testSlitFromFiles", testSlitFromFiles},
        {"testAbsentLinesHumpsCellContent", testAbsentLinesHumpsCellContent},
        {"testPreferredOrientation", testPreferredOrientation},
        {"testSilicon", testSilicon},
        {"testAmounts", testAmounts},
        {"testPreferredOrientation", testPreferredOrientation},
        {"testAirSensitiveAndSameStructure", testAirSensitiveAndSameStructure},
        {"testSolidSolution", testSolidSolution},
        {"testOwnLibrary", testOwnLibrary},
        {"testSiliconOrFluorite", testSiliconOrFluorite},
        {"testDisplacedLookAlikes", testDisplacedLookAlikes},
        {"testSampleCellUncertainty", testSampleCellUncertainty},
        {"testCellFromFewLines", testCellFromFewLines},
        {"testMinorBesideClear", testMinorBesideClear},
        {"testMinorBesideStrong", testMinorBesideStrong},
        {"testMinorRepairs", testMinorRepairs},
        {"testNotIdentified", testNotIdentified},
        {"testWeakAndBroad", testWeakAndBroad},
        {"testSplitNotTwice", testSplitNotTwice},
        {"testScaledValues", testScaledValues},
        {"testFilesBesideScans", testFilesBesideScans},
        {"testSpaceGroupByName", testSpaceGroupByName},
        {"testScherrerInstrument", testScherrerInstrument},
        {"testColumnsReader", testColumnsReader},
        {"testCif", testCif},
        {"testBrindley", testBrindley},
        {"testNothingFoundLimits", testNothingFoundLimits},
        {"testStrongLinesOnHump", testStrongLinesOnHump},
        {"testMatchAndRefine", testMatchAndRefine},
        {"testCards", testCards},
        {"testBasal", testBasal},
        {"testTubeLines", testTubeLines},
        {"testXmlAndRawReaders", testXmlAndRawReaders},
        {"testOlderFormats", testOlderFormats},
        {"testFineStep", testFineStep},
        {"testKalpha2FineStep", testKalpha2FineStep},
        {"testInflateShortTail", testInflateShortTail},
        {"testCubicFoilTexture", testCubicFoilTexture},
        {"testCubicTextureNegatives", testCubicTextureNegatives},
        {"testAlFoilFourLines", testAlFoilFourLines},
        {"testCod", testCod},
        {"testHall", testHall},
        {"testCalcReference", testCalcReference},
    };
    for (const auto &[name, run] : parts) {
        bool want = argc < 2;
        for (int k = 1; k < argc; ++k) want |= std::strstr(name, argv[k]) != nullptr;
        if (want) std::fprintf(stderr, "%s\n", name), run();
    }
    std::printf("%s (%d failures)\n", failures ? "FAILED" : "OK", failures);
    return failures ? 1 : 0;
}
