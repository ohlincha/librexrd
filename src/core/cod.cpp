#include "core/cod.h"

#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QMap>
#include <QRegularExpression>
#include <QStandardPaths>
#include <QUrl>
#include <algorithm>

namespace xrd {
namespace {

bool isElement(const QString &s) {
    static const QStringList all = QStringLiteral(
        "H D He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe "
        "Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm").split(QLatin1Char(' '));
    return all.contains(s);
}

double number(const QJsonValue &v) { return v.isDouble() ? v.toDouble() : v.toString().toDouble(); }

}  // namespace

QString codQuery(const QString &typed, QString *why) {
    QString s = typed.simplified();
    static const QString subs = QStringLiteral("₀₁₂₃₄₅₆₇₈₉");
    for (int i = 0; i < 10; ++i) s.replace(subs[i], QChar('0' + i));
    if (s.size() < 1) {
        if (why) *why = QStringLiteral("Type a formula, elements or a name.");
        return {};
    }
    const QStringList words = s.split(QRegularExpression(QStringLiteral("[ ,;]+")), Qt::SkipEmptyParts);
    const auto enc = [](const QString &v) { return QString::fromLatin1(QUrl::toPercentEncoding(v)); };
    if (words.size() > 1 && std::all_of(words.cbegin(), words.cend(), isElement)) {   // these elements and no others
        QStringList el = words;
        el.removeDuplicates();
        if (el.size() > 8) {
            if (why) *why = QStringLiteral("At most eight elements.");
            return {};
        }
        QString q;
        for (int i = 0; i < el.size(); ++i) q += QStringLiteral("el%1=%2&").arg(i + 1).arg(el[i]);
        return q + QStringLiteral("strictmin=%1&strictmax=%1&format=json").arg(el.size());
    }
    // a formula, also written with spaces: "KAlSi3O8", "K Al Si3 O8", "Ni(OH)2"
    static const QRegularExpression token(QStringLiteral("\\G(?:([A-Z][a-z]?)((?:\\d+(?:\\.\\d+)?)?)|(\\()|\\)((?:\\d+(?:\\.\\d+)?)?))"));
    // "LiOH.H2O", "LiOH·H2O", "CaSO4*2H2O": the parts of a hydrate, each with its own number in front
    static const QRegularExpression dot(QStringLiteral("[·*]|(?<!\\d)\\.(?=\\d*\\(?[A-Z])|\\.(?=\\d*H2O)")), front(QStringLiteral("^(\\d+(?:\\.\\d+)?)(.+)$"));
    QString f;
    for (const QString &part : words.join(QString()).split(dot, Qt::SkipEmptyParts)) {
        const auto m = front.match(part);
        f += m.hasMatch() ? QStringLiteral("(%1)%2").arg(m.captured(2), m.captured(1)) : part;
    }
    QVector<QMap<QString, double>> level{{}};
    int at = 0;
    bool ok = !f.isEmpty();
    while (ok && at < f.size()) {
        const auto m = token.match(f, at);
        if (!m.hasMatch() || m.capturedLength() == 0) { ok = false; break; }
        at = int(m.capturedEnd());
        if (!m.captured(1).isEmpty()) {
            if (!isElement(m.captured(1))) { ok = false; break; }
            level.last()[m.captured(1)] += m.captured(2).isEmpty() ? 1 : m.captured(2).toDouble();
        } else if (!m.captured(3).isEmpty()) {
            level << QMap<QString, double>{};
        } else {
            if (level.size() < 2) { ok = false; break; }
            const auto inner = level.takeLast();
            const double n = m.captured(4).isEmpty() ? 1 : m.captured(4).toDouble();
            for (auto it = inner.cbegin(); it != inner.cend(); ++it) level.last()[it.key()] += n * it.value();
        }
    }
    if (ok && level.size() == 1 && !level[0].isEmpty() && !(words.size() == 1 && level[0].size() == 1 && f.size() > 2 && !f[f.size() - 1].isDigit())) {
        QMap<QString, double> n = level[0];   // Hill order, as COD stores formulas
        QStringList order;
        if (n.contains(QStringLiteral("C"))) {
            order << QStringLiteral("C");
            if (n.contains(QStringLiteral("H"))) order << QStringLiteral("H");
        }
        for (const QString &e : n.keys()) if (!order.contains(e)) order << e;
        QStringList p;
        for (const QString &e : order) p << (n[e] == 1 ? e : e + QString::number(n[e], 'g', 6));
        return QStringLiteral("formula=%1&format=json").arg(enc(p.join(QLatin1Char(' '))));
    }
    if (s.size() < 3) {
        if (why) *why = QStringLiteral("Type at least three letters of a name.");
        return {};
    }
    return QStringLiteral("text=%1&format=json").arg(enc(s));
}

bool parseCodList(const QByteArray &json, QVector<CodEntry> *out, QString *error) {
    QJsonParseError pe;
    const QJsonDocument d = QJsonDocument::fromJson(json, &pe);
    if (!d.isArray()) {
        if (error) *error = QStringLiteral("the database gave no list");
        return false;
    }
    out->clear();
    for (const auto &v : d.array()) {
        const QJsonObject o = v.toObject();
        CodEntry e;
        e.id = o["file"].toVariant().toString();
        if (!codIdValid(e.id) || !o["duplicateof"].toVariant().toString().isEmpty()) continue;
        auto formula = [&](const char *k) { return o[QLatin1String(k)].toString().remove(QLatin1Char('-')).simplified(); };
        e.formula = formula("formula").isEmpty() ? formula("calcformula") : formula("formula");
        e.name = !o["mineral"].toString().isEmpty() ? o["mineral"].toString() : o["commonname"].toString().isEmpty() ? o["chemname"].toString() : o["commonname"].toString();
        e.spaceGroup = o["sg"].toString();
        e.a = number(o["a"]), e.b = number(o["b"]), e.c = number(o["c"]);
        e.alpha = number(o["alpha"]), e.beta = number(o["beta"]), e.gamma = number(o["gamma"]);
        e.temperature = number(o["celltemp"]) > 0 ? number(o["celltemp"]) : number(o["diffrtemp"]);
        const QString year = o["year"].toVariant().toString();
        e.reference = o["journal"].toString() + (year.isEmpty() ? QString() : QStringLiteral(" (%1)").arg(year));
        const QString status = o["status"].toString().toLower();
        e.flagged = status.contains(QLatin1String("error")) || status.contains(QLatin1String("retract"));
        *out << e;
    }
    return true;
}

QStringList codServers() { return {QStringLiteral("https://www.crystallography.net/cod/"), QStringLiteral("https://qiserver.ugr.es/cod/")}; }

bool codIdValid(const QString &id) {
    static const QRegularExpression re(QStringLiteral("^[0-9]{7}$"));
    return re.match(id).hasMatch();
}

QString codFolder() { return QStandardPaths::writableLocation(QStandardPaths::GenericDataLocation) + QStringLiteral("/LibreXRD/structures"); }

}  // namespace xrd
