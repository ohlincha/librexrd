#pragma once
// A powder diffraction scan and the readers for the files the lab's diffractometers and other programs write:
// .xrdml (XML), .brml (zip of XML), .raw (binary RAW1.01, RAW2 and RAW4.00), Philips .rd (V3RD),
// Sietronics .cpi, .xda, GSAS (constant steps), LHPM .dat, .xy / .csv / .txt (two columns).
#include <QString>
#include <QStringList>
#include <QVector>
#include <cmath>

namespace xrd {

struct Scan {
    QString path, name, format;
    QVector<double> tth, counts;   // 2θ (degrees), counts per step (or cps when the file gives only that)
    double lambda1 = NAN, lambda2 = NAN, ratio = NAN;   // Kα1, Kα2 (Å) and I(Kα2)/I(Kα1); NaN: not in the file
    QString anode;                                       // "Cu", "Co", ... when the file says
    double timePerStep = NAN;                            // s (effective, as the file states it)
    bool countsPerSecond = false;                        // counts are cps (two-column files: unknown, treated as counts)
    // The divergence slit. A variable (automatic) slit opens with θ and keeps the illuminated length L constant: its
    // opening is δ ≈ L sin θ / R (R: goniometer radius), so every intensity, background included, is sin θ times that
    // of a fixed slit. All calculated intensities are those of a fixed slit.
    enum Slit { SlitNotStated, SlitFixed, SlitVariable } slit = SlitNotStated;
    double illuminated = NAN;                            // mm along the beam (variable slit), when the file says
    double opening = NAN;                                // ° (fixed slit), when the file says
    QVector<double> measured;                            // the counts as measured, when `counts` were converted to a fixed slit
    // A crystal monochromator polarises the beam once more: a line at 2θ keeps (1 + cos²2θ cos²2θm) / (1 + cos²2θm) of
    // its intensity instead of (1 + cos²2θ) / 2. Only what the file says; an energy-resolving detector is no monochromator.
    enum Mono { MonoNotStated, MonoNone, MonoFitted } mono = MonoNotStated;
    static double slitFactor(double tth) {               // sin θ relative to 2θ = 40°, where the converted counts equal the measured ones
        constexpr double pi = 3.14159265358979323846;
        return std::max(std::sin(tth * pi / 360), 1e-3) / std::sin(20 * pi / 180);
    }
    bool converted() const { return !measured.isEmpty(); }
    // counts / slitFactor, once. Holds while the beam stays on the sample and the slit opens as far as asked; near the
    // direct beam (2θ under about 5°) the tube focus and the slit's smallest opening limit it.
    void toFixedSlit();
    QStringList notes;                                   // what the reader assumed or dropped
    double step() const { return tth.size() > 1 ? (tth.last() - tth.first()) / (tth.size() - 1) : NAN; }
};

bool readScan(const QString &path, Scan *scan, QString *error);
QStringList scanFilters();   // for file dialogs

}  // namespace xrd
