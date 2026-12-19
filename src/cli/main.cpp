// librexrd-cli FILE...   reads diffraction scans and prints what was read (format, range, wavelength)
#include "core/peaks.h"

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
        if (qEnvironmentVariableIsSet("LIBREXRD_PEAKS")) {
            const xrd::Pattern pt = xrd::analyse(s);
            for (const auto &k : pt.broad) std::printf("  broad %8.2f fwhm %.1f snr %.0f\n", k.tth, k.fwhm, k.snr);
            for (const auto &k : pt.peaks) {
                const auto sz = xrd::scherrer(k, pt.l1);
                std::printf("  %8.3f ±%.3f  d %7.4f  h %8.0f  fwhm %.3f  η %.2f  snr %6.1f  %s  size %.1f nm%s\n", k.tth, k.sigmaTth, k.d, k.height, k.fwhm, k.eta, k.snr,
                            k.fitted ? "fit" : "---", sz.nm, sz.lowerLimit ? " (≥)" : "");
            }
        }
    }
    return bad ? 1 : 0;
}
