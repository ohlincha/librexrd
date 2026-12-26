#pragma once
// Searching the Crystallography Open Database (COD, open access): what the user typed as a query, and the list it answers.
// The window does the network part (gui/coddialog).
#include <QByteArray>
#include <QString>
#include <QStringList>
#include <QVector>

namespace xrd {

struct CodEntry {
    QString id;         // "2100916"
    QString formula;    // as the publication gives it, "Fe Li O4 P"
    QString name;       // mineral or chemical name
    QString spaceGroup;
    double a = 0, b = 0, c = 0, alpha = 0, beta = 0, gamma = 0;
    QString reference;  // journal and year
    double temperature = 0;   // K; 0: not stated
    bool flagged = false;     // COD marks it as having errors, or as retracted
};

// "KAlSi3O8": that formula; "Ca Mg Fe Si O" (elements with spaces): exactly these elements in any amounts; other words: text (mineral, name).
// Empty: nothing to search for, with the reason.
QString codQuery(const QString &typed, QString *why = nullptr);
bool parseCodList(const QByteArray &json, QVector<CodEntry> *out, QString *error);
QStringList codServers();                     // base addresses, tried in this order
bool codIdValid(const QString &id);           // seven digits
// where structures fetched from COD are kept; LibreMaterials uses them too
QString codFolder();

}  // namespace xrd
