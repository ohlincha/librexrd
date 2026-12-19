// librexrd-cli FILE...   reads diffraction scans and prints what was read (format, range, wavelength)
#include "core/scan.h"

#include <QCoreApplication>
#include <cstdio>

int main(int argc, char **argv) {
    QCoreApplication app(argc, argv);
    int bad = 0;
    for (const QString &p : app.arguments().mid(1)) {
        xrd::Scan s;
        QString e;
        if (!xrd::readScan(p, &s, &e)) {
            std::printf("%s\tnot read: %s\n", p.toUtf8().constData(), e.toUtf8().constData());
            ++bad;
            continue;
        }
        double mx = 0;
        for (double c : s.counts) mx = std::max(mx, c);
        std::printf("%s\t%s\t%d pts\t%.4f-%.4f step %.5f\tλ1 %.5f λ2 %.5f ratio %.3f\tt %.3g\tmax %.0f\t%s\n", p.toUtf8().constData(), s.format.toUtf8().constData(),
                    int(s.tth.size()), s.tth.first(), s.tth.last(), s.step(), s.lambda1, s.lambda2, s.ratio, s.timePerStep, mx,
                    s.notes.join("; ").toUtf8().constData());
    }
    return bad ? 1 : 0;
}
