#include "core/demo.h"
#include "core/noise.h"
#include "core/peaks.h"
#include "core/phase.h"


namespace xrd {

Scan demoScan() {
    Scan s;
    s.path = s.name = QStringLiteral("Example: corundum, quartz, silicon");
    s.format = QStringLiteral("example");
    s.lambda1 = 1.540598, s.lambda2 = 1.544426, s.ratio = 0.5, s.anode = QStringLiteral("Cu");
    const QVector<Phase> lib = builtInPhases();
    struct Part { QString start; double scale, size, shift; };
    const QVector<Part> parts{{QStringLiteral("α-Al₂O₃"), 9000, 60, 0}, {QStringLiteral("SiO₂ (α"), 6000, 45, 0}, {QStringLiteral("Si"), 4000, 80, 0}};
    QVector<QPair<Reflection, Part>> lines;
    for (const Part &p : parts)
        for (const Phase &ph : lib)
            if (p.start == QLatin1String("Si") ? ph.name == p.start : ph.name.startsWith(p.start))
                for (const Reflection &r : powderPattern(ph, s.lambda1, 82, 8)) lines << qMakePair(r, p);
    std::mt19937 rng(20261219);
    for (double t = 10; t <= 80.0001; t += 0.02) {
        double y = 180 + 900 * std::exp(-(t - 10) / 9) + 160 * std::exp(-0.5 * std::pow((t - 23) / 4.5, 2));
        for (const auto &[r, p] : lines) {
            const double t1 = r.tth + p.shift;
            const double fw = 0.9 * s.lambda1 / (p.size * 10 * std::cos(t1 / 2 * 3.14159265358979 / 180)) * 180 / 3.14159265358979 / 1.3 + 0.06;
            const double h = p.scale * r.intensity / 100;
            y += h * pseudoVoigt(t, t1, fw, 0.5) + 0.5 * h * pseudoVoigt(t, kAlpha2Position(t1, s.lambda1, s.lambda2), fw, 0.5);
        }
        s.tth << t;
        s.counts << countsOf(y, rng);
    }
    s.timePerStep = 1;
    return s;
}

}  // namespace xrd
