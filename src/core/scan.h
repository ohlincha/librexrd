#pragma once
// A powder diffraction scan and the readers for the files the lab's diffractometers and other programs write:
// .xrdml (XML), .brml (zip of XML), .raw (binary RAW1.01 and RAW4.00), .xy / .csv / .txt (two columns).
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
    QStringList notes;                                   // what the reader assumed or dropped
    double step() const { return tth.size() > 1 ? (tth.last() - tth.first()) / (tth.size() - 1) : NAN; }
};

bool readScan(const QString &path, Scan *scan, QString *error);
QStringList scanFilters();   // for file dialogs

}  // namespace xrd
