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
    // True composition: corundum 80, quartz 14, silicon 6 % by weight (at.%: O 58.3, Al 32.5, Si 9.2 in all). Line areas = weight x
    // calculated absolute intensity / density, so the amounts the program reports can be compared with these. The hump is not in them.
    struct Part { QString start; double wt, size; };
    const QVector<Part> parts{{QStringLiteral("α-Al₂O₃"), 80, 60}, {QStringLiteral("SiO₂ (α"), 14, 45}, {QStringLiteral("Si"), 6, 80}};
    // (the example's widths as up to 0.3.4, with 0.9: "size" is only a width setting of the made-up scan, shown nowhere)
    const auto width = [&](double tth, double size) { return 0.9 * s.lambda1 / (size * 10 * std::cos(tth / 2 * 3.14159265358979 / 180)) * 180 / 3.14159265358979 / 1.3 + 0.06; };
    struct Line { double tth, height, fw; };
    QVector<Line> lines;
    double top = 0;   // the strongest line of all has 9000 counts
    for (const Part &p : parts)
        for (const Phase &ph : lib)
            if (p.start == QLatin1String("Si") ? ph.name == p.start : ph.name.startsWith(p.start)) {
                const double perWeight = ph.volume() / cellContent(ph).mass;
                for (const Reflection &r : absolutePattern(ph, s.lambda1, 82, 8)) {
                    const double fw = width(r.tth, p.size);
                    lines.push_back({r.tth, p.wt * r.intensity * perWeight / fw, fw});
                    top = std::max(top, lines.last().height);
                }
            }
    std::mt19937 rng(20261219);
    for (double t = 10; t <= 80.0001; t += 0.02) {
        double y = 180 + 900 * std::exp(-(t - 10) / 9) + 160 * std::exp(-0.5 * std::pow((t - 23) / 4.5, 2));
        for (const Line &l : lines) {
            const double h = 9000 * l.height / top;
            y += h * pseudoVoigt(t, l.tth, l.fw, 0.5) + 0.5 * h * pseudoVoigt(t, kAlpha2Position(l.tth, s.lambda1, s.lambda2), l.fw, 0.5);
        }
        s.tth << t;
        s.counts << countsOf(y, rng);
    }
    s.timePerStep = 1;
    return s;
}

}  // namespace xrd
