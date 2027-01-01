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
    bool inScan = false, done = false, cps = false, more = false, inSlit = false;
    int beamPath = 0;   // inside an incident or diffracted beam path
    QString axis;
    static const QRegularExpression ws(QStringLiteral("\\s+"));
    while (!x.atEnd() && !more) {
        x.readNext();
        if (x.isEndElement() && x.name() == QLatin1String("scan") && inScan && !y.isEmpty()) done = true;
        if (x.isEndElement() && x.name() == QLatin1String("divergenceSlit")) inSlit = false;
        if (x.isEndElement() && (x.name() == QLatin1String("incidentBeamPath") || x.name() == QLatin1String("diffractedBeamPath"))) beamPath = std::max(0, beamPath - 1);
        if (!x.isStartElement()) continue;
        const auto n = x.name();
        if (done) {   // only the first scan is read; a second one is noted
            more = n == QLatin1String("scan");
            continue;
        }
        if (n == QLatin1String("kAlpha1")) setIf(&s->lambda1, x.readElementText(), 0.1, 10);
        else if (n == QLatin1String("kAlpha2")) setIf(&s->lambda2, x.readElementText(), 0.1, 10);
        else if (n == QLatin1String("ratioKAlpha2KAlpha1")) setIf(&s->ratio, x.readElementText(), 0, 1);
        else if (n == QLatin1String("divergenceSlit")) {
            const QString type = x.attributes().value(QStringLiteral("http://www.w3.org/2001/XMLSchema-instance"), QStringLiteral("type")).toString();
            inSlit = s->slit == Scan::SlitNotStated;
            if (inSlit && type.contains(QLatin1String("fixed"), Qt::CaseInsensitive)) s->slit = Scan::SlitFixed;
        } else if (inSlit && n == QLatin1String("irradiatedLength")) s->slit = Scan::SlitVariable, setIf(&s->illuminated, x.readElementText(), 0.1, 500);
        else if (inSlit && n == QLatin1String("angle")) s->slit = Scan::SlitFixed, setIf(&s->opening, x.readElementText(), 1e-3, 20);   // a programmable slit held at one opening, too
        else if (n == QLatin1String("anodeMaterial")) s->anode = x.readElementText().trimmed();
        else if (n.compare(QLatin1String("monochromator"), Qt::CaseInsensitive) == 0 && beamPath > 0) {   // a component of a beam path, not "none"
            const QString t = x.readElementText(QXmlStreamReader::IncludeChildElements).simplified().toLower();
            if (t != QLatin1String("none") && t != QLatin1String("no") && t != QLatin1String("false")) s->mono = Scan::MonoFitted;
        }
        else if (n == QLatin1String("incidentBeamPath") || n == QLatin1String("diffractedBeamPath")) ++beamPath;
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
    bool first = true, other = false, inSlit = false;
    while (!x.atEnd()) {
        x.readNext();
        if (x.isEndElement() && x.name() == QLatin1String("DataRoute") && !s->tth.isEmpty()) first = false;   // the first route only, as the other readers
        if (!x.isStartElement()) continue;
        if (!first && x.name() == QLatin1String("DataRoute")) ++routes, other = true;
        if (x.name() == QLatin1String("FixedInformation")) other = false;   // tube and slits stand after the routes
        if (other) continue;
        const auto n = x.name();
        const auto attr = [&](const char *a) { return x.attributes().value(QLatin1String(a)).toString(); };
        if (n == QLatin1String("ScanAxisInfo")) {
            if (attr("AxisId") == QLatin1String("TwoTheta") && axisIndex < 0) axisIndex = axes;
            ++axes;
        } else if (n == QLatin1String("WaveLengthAlpha1")) setIf(&s->lambda1, attr("Value"), 0.1, 10);
        else if (n == QLatin1String("WaveLengthAlpha2")) setIf(&s->lambda2, attr("Value"), 0.1, 10);
        else if (n == QLatin1String("WaveLengthRatio")) setIf(&s->ratio, attr("Value"), 0, 1);
        else if (n == QLatin1String("InfoData") && x.attributes().value(QStringLiteral("http://www.w3.org/2001/XMLSchema-instance"), QStringLiteral("type")).startsWith(QLatin1String("VarSlit"))) {
            const QString mode = attr("Mode");   // the primary slit: the first motorised one listed
            if (s->slit == Scan::SlitNotStated && attr("LogicName").contains(QLatin1String("Primary"), Qt::CaseInsensitive))
                s->slit = mode.startsWith(QLatin1String("FixedSampleIllumination")) || mode.startsWith(QLatin1String("VariableSlit")) ? Scan::SlitVariable
                        : mode.startsWith(QLatin1String("Opening")) || mode.startsWith(QLatin1String("FixedSlit")) ? Scan::SlitFixed : Scan::SlitNotStated,
                inSlit = s->slit != Scan::SlitNotStated;
            else inSlit = false;
        } else if (n == QLatin1String("InfoData")) inSlit = false;
        else if (inSlit && n == QLatin1String("FixedSampleIllumination")) setIf(&s->illuminated, attr("Value"), 0.1, 500);
        else if (inSlit && n == QLatin1String("Opening")) setIf(&s->opening, attr("Value"), 1e-3, 20);
        else if (n == QLatin1String("TubeMaterial") && s->anode.isEmpty()) s->anode = x.readElementText().trimmed();
        else if (n == QLatin1String("BeringInfo") && attr("ClassPath").contains(QLatin1String("/Monochromator"), Qt::CaseInsensitive)
                 && attr("ObjectPath").contains(QLatin1String("/Goniometer/"), Qt::CaseInsensitive)) s->mono = Scan::MonoFitted;   // mounted on the goniometer, not one in a store
        else if (first && n == QLatin1String("Datum")) {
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
    if (routes) s->notes << QStringLiteral("The .brml holds %1 more scan range(s); only the first is read.").arg(routes);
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

// ---- RAW2 (Siemens/Bruker, version 2): 256 bytes, then a range header with its own length, then the counts (float32) ----
bool readRaw2(const QByteArray &b, Scan *s, QString *error) {
    if (b.size() < 256 + 48) return fail(error, QStringLiteral("RAW2 file too short"));
    const int ranges = get<quint16>(b, 4), head = get<quint16>(b, 256), steps = get<quint16>(b, 258);
    if (ranges != 1) return fail(error, QStringLiteral("RAW2 file with %1 ranges: only files with one range are read").arg(ranges));
    const float time = get<float>(b, 264), inc = get<float>(b, 268), start = get<float>(b, 272);
    if (head < 48 || steps < 2 || !(inc > 1e-4f && inc <= 2) || !(start >= -10 && start < 170) || start + double(inc) * (steps - 1) > 180)
        return fail(error, QStringLiteral("the range header of the RAW2 file is not readable"));
    if (b.size() != 256 + head + 4LL * steps) return fail(error, QStringLiteral("the RAW2 file does not have the length its header states (cut, or another layout)"));
    const double step = std::round(inc * 1e5) / 1e5, first = std::round(start * 1e5) / 1e5;   // single precision in the file
    for (int i = 0; i < steps; ++i) {
        const float c = get<float>(b, 256 + head + 4LL * i);
        if (!std::isfinite(c) || c < 0 || c > 1e10f) return fail(error, QStringLiteral("the RAW2 counts are not readable"));
        s->tth << first + i * step, s->counts << c;
    }
    const float l1 = get<float>(b, 190), l2 = get<float>(b, 194), ratio = get<float>(b, 198);
    if (l1 > 0.3f && l1 < 3 && l2 > l1 && l2 < l1 * 1.01f && ratio > 0 && ratio < 1) {
        s->lambda1 = l1, s->lambda2 = l2, s->ratio = ratio;
        const QString a = QString::fromLatin1(b.mid(188, 2)).trimmed();
        if (!a.isEmpty() && a[0].isUpper()) s->anode = a;
    }
    if (std::isfinite(time) && time > 0 && time < 1e5f) s->timePerStep = time;
    return true;
}

// ---- Philips .rd (V3RD): 250 bytes, then one 16-bit number per step, ten times the square root of the counts -----------
bool readPhilipsRd(const QByteArray &b, Scan *s, QString *error) {
    if (!b.startsWith("V3RD")) return fail(error, QStringLiteral("this version of a Philips .rd file (%1) is not read, only V3RD").arg(QString::fromLatin1(b.left(4))));
    if (b.size() < 250 + 4) return fail(error, QStringLiteral("Philips .rd file too short"));
    const double inc = get<double>(b, 214), start = get<double>(b, 222), end = get<double>(b, 230);
    if (!(inc > 1e-4 && inc <= 2 && start >= -10 && end > start && end <= 180)) return fail(error, QStringLiteral("the angles in the Philips .rd file are not readable"));
    const qint64 steps = std::llround((end - start) / inc) + 1;
    if (b.size() != 250 + 2 * steps) return fail(error, QStringLiteral("the Philips .rd file does not have the length its angles need (cut, or another layout)"));
    for (qint64 i = 0; i < steps; ++i) {
        const double v = get<quint16>(b, 250 + 2 * i);
        s->tth << start + double(i) * inc, s->counts << std::floor(v * v / 100);
    }
    const double l1 = get<double>(b, 94), l2 = get<double>(b, 102), ratio = get<double>(b, 110);
    if (l1 > 0.3 && l1 < 3 && l2 > l1 && l2 < l1 * 1.01 && ratio > 0 && ratio < 1) s->lambda1 = l1, s->lambda2 = l2, s->ratio = ratio;
    s->notes << QStringLiteral("the file holds square roots of the counts: strong counts are rounded");
    return true;
}

// ---- text files with the angles in a header and the counts after it -------------------------------------------------
QStringList textLines(const QByteArray &b) {
    QStringList v = QString::fromLatin1(b).split(QLatin1Char('\n'));
    for (QString &l : v) while (l.endsWith(QLatin1Char('\r')) || l.endsWith(QChar(0x1a))) l.chop(1);
    while (!v.isEmpty() && v.last().trimmed().isEmpty()) v.removeLast();
    return v;
}
bool evenScan(const QString &what, double start, double step, double end, const QStringList &lines, int from, Scan *s, QString *error) {
    if (!(step > 1e-4 && step <= 2 && start >= -10 && end > start && end <= 180)) return fail(error, QStringLiteral("the angles in the %1 file are not readable").arg(what));
    const qint64 need = std::llround((end - start) / step) + 1;
    static const QRegularExpression ws(QStringLiteral("\\s+"));
    QVector<double> y;
    for (int i = from; i < lines.size(); ++i)
        for (const QString &w : lines[i].split(ws, Qt::SkipEmptyParts)) {
            bool ok = false;
            const double v = w.toDouble(&ok);
            if (!ok || !std::isfinite(v)) return fail(error, QStringLiteral("line %1 of the %2 file holds something else than counts").arg(i + 1).arg(what));
            y << v;
        }
    if (y.size() != need) return fail(error, QStringLiteral("the %1 file holds %2 counts, its angles need %3 (cut, or another layout)").arg(what).arg(y.size()).arg(need));
    for (int i = 0; i < y.size(); ++i) s->tth << start + i * step;
    s->counts = y;
    return true;
}
bool readCpi(const QByteArray &b, Scan *s, QString *error) {   // start, end, step, anode, wavelength, ... SCANDATA, one count per line
    const QStringList l = textLines(b);
    const int data = int(l.indexOf(QStringLiteral("SCANDATA")));
    if (data < 6) return fail(error, QStringLiteral("no SCANDATA line in the Sietronics .cpi file"));
    if (!evenScan(QStringLiteral("Sietronics .cpi"), l[1].toDouble(), l[3].toDouble(), l[2].toDouble(), l, data + 1, s, error)) return false;
    s->anode = l[4].trimmed();
    setIf(&s->lambda1, l[5], 0.1, 10);
    return true;
}
bool readXda(const QByteArray &b, Scan *s, QString *error) {   // a line of text, an empty one, then start, end, step, 1
    QStringList l = textLines(b);
    for (int i = 3; i < l.size(); ++i) l[i].replace(QLatin1Char('.'), QLatin1String(". "));   // whole numbers with a point, seven wide: large ones touch
    const QStringList h = l.value(2).simplified().split(QLatin1Char(' '));
    if (h.size() != 4) return fail(error, QStringLiteral("no line with start, end and step in the .xda file"));
    return evenScan(QStringLiteral(".xda"), h[0].toDouble(), h[2].toDouble(), h[1].toDouble(), l, 3, s, error);
}
bool readLhpm(const QByteArray &b, Scan *s, QString *error) {   // four lines of text, then start, step, end
    const QStringList l = textLines(b), h = l.value(4).simplified().split(QLatin1Char(' '));
    if (h.size() < 3) return fail(error, QStringLiteral("no line with start, step and end in the LHPM file"));
    if (!evenScan(QStringLiteral("LHPM"), h[0].toDouble(), h[1].toDouble(), h[2].toDouble(), l, 5, s, error)) return false;
    const QString all = l.mid(1, 4).join(QLatin1Char(' '));
    const auto word = [&](const char *key) { return QRegularExpression(QLatin1String(key) + QStringLiteral("\\s+(\\S+)")).match(all).captured(1); };
    s->anode = word("Anode");
    const QString mono = word("MonochromatorUsed").toUpper();
    if (mono == QLatin1String("YES")) s->mono = Scan::MonoFitted;
    else if (mono == QLatin1String("NO")) s->mono = Scan::MonoNone;
    setIf(&s->lambda1, word("Alpha1"), 0.1, 10), setIf(&s->lambda2, word("Alpha2"), 0.1, 10), setIf(&s->ratio, word("Ratio"), 0, 1);
    double t = 0;
    setIf(&t, word("StepTime"), 0, 1e5);
    if (t > 0) s->timePerStep = t;
    return true;
}
bool readGsas(const QByteArray &b, Scan *s, QString *error) {   // BANK n points records CONST start step (1/100 degree); ten times (I2, F6) per line
    const QStringList l = textLines(b);
    int at = 0;
    while (at < l.size() && !l[at].startsWith(QLatin1String("BANK"))) ++at;
    const QStringList h = l.value(at).simplified().split(QLatin1Char(' '));
    if (h.size() < 7) return fail(error, QStringLiteral("the BANK line of the GSAS file is not readable"));
    if (h[4] != QLatin1String("CONST") || (h.size() > 9 && h[9] != QLatin1String("STD")))
        return fail(error, QStringLiteral("GSAS file of type %1: only constant steps (CONST, STD) are read").arg(h.mid(4, 1).join(QString()) + (h.size() > 9 ? QLatin1Char(' ') + h[9] : QString())));
    const int need = h[2].toInt();
    const double start = h[5].toDouble() / 100, step = h[6].toDouble() / 100;
    if (need < 2 || !(step > 1e-4 && step <= 2 && start >= -10 && start + step * (need - 1) <= 180)) return fail(error, QStringLiteral("the BANK line of the GSAS file is not readable"));
    for (int i = at + 1; i < l.size() && s->counts.size() < need; ++i)
        for (int k = 0; k + 8 <= l[i].size() + 7 && s->counts.size() < need; k += 8) {
            const QString f = l[i].mid(k + 2, 6).trimmed(), n = l[i].mid(k, 2).trimmed();
            if (f.isEmpty() && n.isEmpty()) continue;
            bool ok = false;
            const double v = f.toDouble(&ok);
            if (!ok || !std::isfinite(v) || (!n.isEmpty() && n.toInt() < 1)) return fail(error, QStringLiteral("line %1 of the GSAS file is not readable").arg(i + 1));
            s->tth << start + s->counts.size() * step, s->counts << v;
        }
    if (s->counts.size() != need) return fail(error, QStringLiteral("the GSAS file holds %1 counts, its BANK line states %2 (cut, or another layout)").arg(s->counts.size()).arg(need));
    for (int i = at + 1; i < l.size(); ++i)
        if (l[i].startsWith(QLatin1String("BANK"))) { s->notes << QStringLiteral("several banks in the file; the first is read"); break; }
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
    return {QStringLiteral("Diffraction scans (*.xrdml *.brml *.raw *.rd *.xy *.csv *.txt *.dat *.cpi *.xda *.gss *.gsa)"), QStringLiteral("All files (*)")};
}

void Scan::toFixedSlit() {
    if (converted() || counts.size() != tth.size()) return;
    measured = counts;
    for (int i = 0; i < counts.size(); ++i) counts[i] /= slitFactor(tth[i]);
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
        else if (b.startsWith("RAW2")) s->format = QStringLiteral("RAW2"), ok = readRaw2(b, s, error);
        else if (b.startsWith("RAW")) return fail(error, QStringLiteral("this RAW version (%1) is not read yet").arg(QString::fromLatin1(b.left(7))));
        else if (b.left(512).contains("<xrdMeasurements")) s->format = QStringLiteral("xrdml"), ok = readXrdml(b, s, error);
        else if (b.mid(1).startsWith("3RD") || b.mid(1).startsWith("5RD")) s->format = QStringLiteral("Philips .rd"), ok = readPhilipsRd(b, s, error);
        else if (b.startsWith("SIETRONICS XRD SCAN")) s->format = QStringLiteral("Sietronics .cpi"), ok = readCpi(b, s, error);
        else if (b.startsWith("This file was converted to xda")) s->format = QStringLiteral("xda"), ok = readXda(b, s, error);
        else if (b.startsWith("BANK ") || b.left(4096).contains("\nBANK ")) s->format = QStringLiteral("GSAS"), ok = readGsas(b, s, error);
        else if (b.left(1024).contains("\nDiffrType")) s->format = QStringLiteral("LHPM"), ok = readLhpm(b, s, error);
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
