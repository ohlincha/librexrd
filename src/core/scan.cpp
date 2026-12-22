#include "core/scan.h"
#include "core/inflate.h"

#include <QFile>
#include <QFileInfo>
#include <QRegularExpression>
#include <QTextStream>
#include <QXmlStreamReader>
#include <algorithm>
#include <cstring>
#include <numeric>

namespace xrd {
namespace {

bool fail(QString *error, const QString &why) {
    if (error) *error = why;
    return false;
}

// a wavelength or ratio from the file only when it is a number in range; otherwise the default (Cu Kα) stays
void setIf(double *to, const QString &text, double lo, double hi) {
    bool ok = false;
    const double v = text.trimmed().toDouble(&ok);
    if (ok && (v > lo || (lo == 0 && v == 0)) && v <= hi) *to = v;   // above lo (λ > 0.1 Å, as the analysis tests); a ratio may be 0 (monochromated Kα1)
}

template <typename T> T get(const QByteArray &b, qint64 at) {
    T v;
    std::memcpy(&v, b.constData() + at, sizeof(T));   // little-endian files, little-endian hosts
    return v;
}

void dropMissing(Scan *s) {   // unmeasured points (-9999 in unfinished scans), NaN
    QVector<double> x, y;
    for (int i = 0; i < s->tth.size(); ++i)
        if (std::isfinite(s->tth[i]) && std::isfinite(s->counts[i]) && s->counts[i] > -9998) x << s->tth[i], y << s->counts[i];
    if (x.size() < s->tth.size()) s->notes << QStringLiteral("%1 points without data left out (scan not finished?)").arg(s->tth.size() - x.size());
    s->tth = x, s->counts = y;
}

// ---- .xrdml -----------------------------------------------------------------------------------------------
bool readXrdml(const QByteArray &data, Scan *s, QString *error) {
    QXmlStreamReader x(data);
    double start = NAN, end = NAN, time = NAN;
    QVector<double> list, y;
    bool inScan = false, done = false, cps = false, more = false;
    QString axis;
    static const QRegularExpression ws(QStringLiteral("\\s+"));
    while (!x.atEnd() && !more) {
        x.readNext();
        if (x.isEndElement() && x.name() == QLatin1String("scan") && inScan && !y.isEmpty()) done = true;
        if (!x.isStartElement()) continue;
        const auto n = x.name();
        if (done) {   // only the first scan is read; a second one is noted
            more = n == QLatin1String("scan");
            continue;
        }
        if (n == QLatin1String("kAlpha1")) setIf(&s->lambda1, x.readElementText(), 0.1, 10);
        else if (n == QLatin1String("kAlpha2")) setIf(&s->lambda2, x.readElementText(), 0.1, 10);
        else if (n == QLatin1String("ratioKAlpha2KAlpha1")) setIf(&s->ratio, x.readElementText(), 0, 1);
        else if (n == QLatin1String("anodeMaterial")) s->anode = x.readElementText().trimmed();
        else if (n == QLatin1String("scan")) inScan = true;
        else if (n == QLatin1String("positions")) axis = x.attributes().value(QLatin1String("axis")).toString();
        else if (n == QLatin1String("startPosition") && axis == QLatin1String("2Theta")) start = x.readElementText().toDouble();
        else if (n == QLatin1String("endPosition") && axis == QLatin1String("2Theta")) end = x.readElementText().toDouble();
        else if (n == QLatin1String("listPositions") && axis == QLatin1String("2Theta"))
            for (const QString &v : x.readElementText().split(ws, Qt::SkipEmptyParts)) list << v.toDouble();
        else if (n == QLatin1String("commonCountingTime")) time = x.readElementText().toDouble();
        else if ((n == QLatin1String("intensities") || n == QLatin1String("counts")) && y.isEmpty()) {
            cps = x.attributes().value(QLatin1String("unit")).toString() == QLatin1String("cps");
            for (const QString &v : x.readElementText().split(ws, Qt::SkipEmptyParts)) y << v.toDouble();
        }
    }
    if (x.hasError() && !done) return fail(error, QStringLiteral("XML: %1").arg(x.errorString()));
    if (y.size() < 2) return fail(error, QStringLiteral("no 2θ scan in the file"));
    s->counts = y;
    if (list.size() == y.size()) s->tth = list;
    else if (std::isfinite(start) && std::isfinite(end))
        for (int i = 0; i < y.size(); ++i) s->tth << start + (end - start) * i / (y.size() - 1);
    else return fail(error, QStringLiteral("no 2θ positions in the file"));
    s->timePerStep = time;
    s->countsPerSecond = cps;
    if (more) s->notes << QStringLiteral("first scan of several read");
    return true;
}

// ---- .brml: zip of XML; the scan is Experiment0/RawData0.xml, one <Datum> per step ---------------------------
bool readBrml(const QString &path, Scan *s, QString *error) {
    ZipReader z;
    QString e;
    if (!z.open(path, &e)) return fail(error, QStringLiteral("not a readable .brml (%1)").arg(e));
    QString raw;
    for (const QString &n : z.names())
        if (n.contains(QLatin1String("RawData")) && n.endsWith(QLatin1String(".xml"))) { raw = n; break; }
    QByteArray data;
    if (raw.isEmpty() || !z.read(raw, &data, &e)) return fail(error, QStringLiteral("no scan data in the .brml%1").arg(e.isEmpty() ? QString() : ": " + e));
    QXmlStreamReader x(data);
    int axisIndex = -1, axes = 0, column2T = -1, routes = 0, minCols = 0;
    while (!x.atEnd()) {
        x.readNext();
        if (x.isEndElement() && x.name() == QLatin1String("DataRoute") && !s->tth.isEmpty()) {   // the first route only, as the other readers
            while (!x.atEnd()) {
                x.readNext();
                if (x.isStartElement() && x.name() == QLatin1String("DataRoute")) ++routes;
            }
            if (routes) s->notes << QStringLiteral("The .brml holds %1 more scan range(s); only the first is read.").arg(routes);
            break;
        }
        if (!x.isStartElement()) continue;
        const auto n = x.name();
        const auto attr = [&](const char *a) { return x.attributes().value(QLatin1String(a)).toString(); };
        if (n == QLatin1String("ScanAxisInfo")) {
            if (attr("AxisId") == QLatin1String("TwoTheta") && axisIndex < 0) axisIndex = axes;
            ++axes;
        } else if (n == QLatin1String("WaveLengthAlpha1")) setIf(&s->lambda1, attr("Value"), 0.1, 10);
        else if (n == QLatin1String("WaveLengthAlpha2")) setIf(&s->lambda2, attr("Value"), 0.1, 10);
        else if (n == QLatin1String("WaveLengthRatio")) setIf(&s->ratio, attr("Value"), 0, 1);
        else if (n == QLatin1String("TubeMaterial") && s->anode.isEmpty()) s->anode = x.readElementText().trimmed();
        else if (n == QLatin1String("Datum")) {
            const QStringList f = x.readElementText().split(QLatin1Char(','));
            // time per step, a flag, then one column per scan axis, then the counts
            if (column2T < 0) {   // from the first step: every axis column plus the counts, or the plain 5-column layout
                if (axisIndex >= 0 && f.size() >= 2 + axes + 1) column2T = 2 + axisIndex, minCols = 2 + axes + 1;
                else if (f.size() >= 5) column2T = 2, minCols = 5;
            }
            if (column2T < 0) return fail(error, QStringLiteral(".brml step %1 has too few columns").arg(s->tth.size() + 1));
            if (f.size() < minCols || f.size() <= column2T + 1) return fail(error, QStringLiteral(".brml step %1 has too few columns").arg(s->tth.size() + 1));
            bool ok1 = false, ok2 = false;
            const double t = f[column2T].toDouble(&ok1), c = f.last().toDouble(&ok2);
            if (!ok1 || !ok2) return fail(error, QStringLiteral(".brml step %1 is not numeric").arg(s->tth.size() + 1));
            s->tth << t;
            s->counts << c;
            if (std::isnan(s->timePerStep)) s->timePerStep = f[0].toDouble();
        }
    }
    if (x.hasError()) return fail(error, QStringLiteral(".brml XML: %1").arg(x.errorString()));
    if (s->tth.size() < 2) return fail(error, QStringLiteral("no 2θ scan in the .brml"));
    return true;
}

// ---- .raw: RAW1.01 (ranges after a 712-byte header) and RAW4.00 (tagged records; the counts end the file) -----
bool readRaw1(const QByteArray &b, Scan *s, QString *error) {
    qint64 at = 712;
    const int ranges = std::max(1, get<qint32>(b, 12));
    for (int r = 0; r < ranges && at + 304 <= b.size(); ++r) {
        const qint32 head = get<qint32>(b, at), steps = get<qint32>(b, at + 4);
        const double start = get<double>(b, at + 16), inc = get<double>(b, at + 176), lambda = get<double>(b, at + 240);
        const qint32 extra = get<qint32>(b, at + 256);
        const qint64 data = at + head + std::max(0, extra);
        if (head < 304 || steps < 2 || steps > 1000000 || !(inc > 0) || data + 4LL * steps > b.size())
            return fail(error, QStringLiteral("RAW1.01 range %1 is not readable").arg(r + 1));
        if (r == 0) {
            for (int i = 0; i < steps; ++i) s->tth << start + i * inc, s->counts << get<float>(b, data + 4LL * i);
            if (lambda > 0.3 && lambda < 3) s->lambda1 = lambda;
        } else if (r == 1) s->notes << QStringLiteral("%1 ranges in the file; the first is read").arg(ranges);
        at = data + 4LL * steps;
    }
    return s->tth.size() >= 2 || fail(error, QStringLiteral("no scan in the RAW1.01 file"));
}

bool readRaw4(const QByteArray &b, Scan *s, QString *error) {
    // the scan record: start 2θ and step (doubles) and the number of steps (int32); its counts (float32) end the
    // file. The first such record is 2θ (θ follows). Checked against the .brml twins of the same scans.
    const qint64 L = b.size();
    bool mismatch = false;
    for (qint64 p = 8; p + 20 <= L; ++p) {
        const double start = get<double>(b, p), inc = get<double>(b, p + 8);
        if (!(start >= 0 && start <= 170 && inc >= 1e-4 && inc <= 2)) continue;
        const qint32 n = get<qint32>(b, p + 16);
        if (n < 10 || n > 1000000 || L - 4LL * n <= p + 20 || start + inc * (n - 1) > 180) continue;
        // the counts start 443 bytes after the record in every file checked; anything else is a truncated or other layout
        // (header bytes can look like a record by chance: keep looking)
        if (L != p + 443 + 4LL * n) {
            mismatch = true;
            continue;
        }
        for (int i = 0; i < n; ++i) s->tth << start + i * inc, s->counts << get<float>(b, L - 4LL * n + 4LL * i);
        break;
    }
    if (s->tth.size() < 2)
        return fail(error, mismatch ? QStringLiteral("RAW4 data length does not match its scan record (file truncated?)") : QStringLiteral("no scan found in the RAW4 file"));
    for (double c : s->counts)
        if (!std::isfinite(c) || c < 0 || c > 1e10) return fail(error, QStringLiteral("RAW4 counts are not readable"));
    for (qint64 q = 8; q + 40 <= L; ++q) {   // wavelengths: average, Kα1, Kα2, Kβ, ratio (doubles)
        const double avg = get<double>(b, q), a1 = get<double>(b, q + 8), a2 = get<double>(b, q + 16), ratio = get<double>(b, q + 32);
        if (a1 > 0.3 && a1 < 3 && a2 > a1 && a2 < a1 * 1.01 && std::abs(avg - (2 * a1 + a2) / 3) < 2e-4 && ratio > 0 && ratio < 1) {
            s->lambda1 = a1, s->lambda2 = a2, s->ratio = ratio;
            break;
        }
    }
    return true;
}

// ---- two columns: 2θ, counts (comment lines and a header line skipped; , ; tab or space) --------------------
bool readColumns(const QByteArray &data, Scan *s, QString *error) {
    QTextStream in(data);
    static const QRegularExpression sep(QStringLiteral("[\\s,;]+"));
    int row = 0, badAt = 0, whole = 0, five = 0, balanced = 0;
    while (!in.atEnd()) {
        const QString line = in.readLine().trimmed();
        ++row;
        if (line.isEmpty() || line.startsWith(QLatin1Char('#')) || line.startsWith(QLatin1Char(';')) || line.startsWith(QLatin1Char('\''))) continue;
        const QStringList f = line.split(sep, Qt::SkipEmptyParts);
        bool ok1 = false, ok2 = false;
        const double a = f.value(0).toDouble(&ok1), c = f.value(1).toDouble(&ok2);
        if (!ok1 || !ok2) {
            if (s->tth.isEmpty()) continue;   // a header
            if (!badAt) badAt = row;           // text after the data is a trailer; data after it means a broken row
            continue;
        }
        if (badAt) return fail(error, QStringLiteral("line %1 is not two numbers (2θ, intensity)").arg(badAt));
        s->tth << a, s->counts << c;
        if (f.size() >= 4) {
            const double d = f[2].toDouble(), e = f[3].toDouble();
            balanced += std::abs(c - d - e) <= 2e-4 * (1 + std::abs(c));
            five += f.size() == 5;
            whole += c == std::round(c) && d == std::round(d) && e == std::round(e) && std::abs(c) < 100 && std::abs(d) < 100;
        }
    }
    // files other programs leave beside the scans
    bool even = true;   // a scan has equal steps, a list of reflections does not, sorted or not
    const double step = s->tth.size() > 1 ? (s->tth.last() - s->tth.first()) / double(s->tth.size() - 1) : 0;
    for (int i = 1; i < s->tth.size(); ++i) even = even && std::abs(s->tth[i] - s->tth[i - 1] - step) <= 0.5 * std::abs(step);
    if (five > 2 && five == s->tth.size() && whole == five && !even && balanced <= 0.95 * s->tth.size())
        return fail(error, QStringLiteral("a list of reflections (2θ, h, k, l, intensity) from a refinement, not a scan"));
    if (s->tth.size() >= 2 && std::all_of(s->counts.cbegin(), s->counts.cend(), [](double v) { return v == 0; }))
        return fail(error, QStringLiteral("every intensity in it is 0: the export holds no pattern"));
    if (balanced > 10 && balanced > 0.95 * s->tth.size())
        s->notes << QStringLiteral("from a refinement: measured, calculated and difference; the measured pattern is shown");
    if (s->tth.size() < 2) return fail(error, QStringLiteral("no two numeric columns (2θ, intensity)"));
    if (badAt) s->notes << QStringLiteral("text after the data (line %1 on) left out").arg(badAt);
    return true;
}

}  // namespace

QStringList scanFilters() {
    return {QStringLiteral("Diffraction scans (*.xrdml *.brml *.raw *.xy *.csv *.txt *.dat)"), QStringLiteral("All files (*)")};
}

bool readScan(const QString &path, Scan *s, QString *error) {
    *s = Scan();
    s->path = path;
    s->name = QFileInfo(path).completeBaseName();
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) return fail(error, f.errorString());
    if (f.size() > 512LL * 1024 * 1024) return fail(error, QStringLiteral("file too large for a scan"));
    if (f.size() == 0) return fail(error, QStringLiteral("empty file (0 bytes)"));
    const QByteArray head = f.peek(16);
    bool ok = false;
    if (head.startsWith("PK")) {
        f.close();
        s->format = QStringLiteral("brml");
        ok = readBrml(path, s, error);
    } else {
        const QByteArray b = f.readAll();
        if (b.startsWith("RAW4.00")) s->format = QStringLiteral("RAW4"), ok = readRaw4(b, s, error);
        else if (b.startsWith("RAW1.01")) s->format = QStringLiteral("RAW1.01"), ok = b.size() > 712 + 304 ? readRaw1(b, s, error) : fail(error, QStringLiteral("RAW1.01 file too short"));
        else if (b.startsWith("RAW")) return fail(error, QStringLiteral("this RAW version (%1) is not read yet").arg(QString::fromLatin1(b.left(7))));
        else if (b.left(512).contains("<xrdMeasurements")) s->format = QStringLiteral("xrdml"), ok = readXrdml(b, s, error);
        else s->format = QStringLiteral("columns"), ok = readColumns(b, s, error);
    }
    if (!ok) return false;
    dropMissing(s);
    if (s->tth.size() < 2) return fail(error, QStringLiteral("the scan holds no measured points"));
    // ascending 2θ everywhere downstream
    if (!std::is_sorted(s->tth.cbegin(), s->tth.cend())) {
        QVector<int> ix(s->tth.size());
        std::iota(ix.begin(), ix.end(), 0);
        std::stable_sort(ix.begin(), ix.end(), [&](int a, int b) { return s->tth[a] < s->tth[b]; });
        QVector<double> x, y;
        for (int i : ix) x << s->tth[i], y << s->counts[i];
        s->tth = x, s->counts = y;
        s->notes << QStringLiteral("points put in ascending 2θ");
    }
    // count rates with a known counting time become counts, so the counting noise is right
    if (s->countsPerSecond && std::isfinite(s->timePerStep) && s->timePerStep > 0) {
        for (double &c : s->counts) c *= s->timePerStep;
        s->countsPerSecond = false;
        s->notes << QStringLiteral("cps × %1 s counting time = counts").arg(s->timePerStep);
    }
    if (!(s->lambda1 > 0.1)) s->notes << QStringLiteral("no wavelength in the file: Cu Kα assumed");
    return true;
}

}  // namespace xrd
