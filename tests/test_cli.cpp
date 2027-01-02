// Numbers on the command line: a point or one comma as the decimal sign; anything else stops librexrd-cli with a
// message naming the option, before anything is printed. The calculated example scan only (synthetic).
#include "core/clinumber.h"

#include <QCoreApplication>
#include <QProcess>
#include <QTemporaryDir>
#include <cstdio>
#ifdef Q_OS_UNIX
#include <sys/stat.h>
#endif

static int failed = 0;
static void check(bool ok, const QString &what) {
    if (!ok) ++failed, std::printf("FAIL %s\n", qPrintable(what));
}

struct Run {
    int code;
    QString out, err;
};
static Run run(const QStringList &a, int ms = 120000) {
    QProcess p;
    p.start(QStringLiteral(CLI_PATH), a);
    if (!p.waitForFinished(ms)) {   // still running (waiting on an input): a fault
        p.kill();
        p.waitForFinished(5000);
        return {-1, QString(), QStringLiteral("(did not finish)")};
    }
    return {p.exitCode(), QString::fromUtf8(p.readAllStandardOutput()), QString::fromUtf8(p.readAllStandardError())};
}

int main(int argc, char **argv) {
    QCoreApplication app(argc, argv);
    const struct { const char *text; bool ok; double value; } cases[] = {
        {"0.05", true, 0.05}, {"0,05", true, 0.05}, {"-1,5", true, -1.5}, {" 2,5 ", true, 2.5}, {"1e-3", true, 1e-3},
        {"", false, 0}, {"1,234.5", false, 0}, {"1,2,3", false, 0}, {",5", false, 0}, {"5,", false, 0}, {"1,5e3", false, 0},
        {"abc", false, 0}, {"0.1deg", false, 0}, {"nan", false, 0}, {"inf", false, 0}};
    for (const auto &c : cases) {
        double v = -99;
        const bool ok = clinum::parseNumber(QString::fromLatin1(c.text), &v);
        check(ok == c.ok && (ok ? v == c.value : v == -99), QStringLiteral("parse \"%1\"").arg(QLatin1String(c.text)));
    }
    double v = 0;
    QString why;
    check(!clinum::number(QStringLiteral("--inst"), QStringLiteral("11"), &v, &why, 0, 10) && why.contains(QLatin1String("--inst")), why);

    // the same report with a point or a comma; a value that is not a number stops it, nothing on stdout
    const Run point = run({"--report", "--library", "--example", "--inst", "0.05"});
    const Run comma = run({"--report", "--library", "--example", "--inst", "0,05"});
    check(point.code == 0 && !point.out.isEmpty(), QStringLiteral("report with --inst 0.05: ") + point.err);
    check(comma.code == point.code && comma.out == point.out, QStringLiteral("--inst 0,05 gives the same report"));
    const Run none = run({"--report", "--library", "--example"});
    check(none.out != point.out, QStringLiteral("--inst changes the report (sizes)"));
    for (const char *bad : {"0,0,5", "0.05,1", "x", "-1"}) {
        const Run r = run({"--report", "--library", "--example", "--inst", bad});
        check(r.code == 2 && r.out.isEmpty() && r.err.contains(QLatin1String("--inst")) && r.err.contains(QLatin1String(bad)),
              QStringLiteral("--inst %1 refused: %2").arg(QLatin1String(bad), r.err));
    }
    const Run last = run({"--report", "--library", "--example", "--grain"});
    check(last.code == 2 && last.err.contains(QLatin1String("--grain")), QStringLiteral("--grain without its value: ") + last.err);
    const Run cell = run({"--rietveld", "--example", "--cell-range", "4"});
    check(cell.code == 2 && cell.err.contains(QLatin1String("--cell-range")), QStringLiteral("--cell-range 4 refused: ") + cell.err);
    // every option is checked before anything is read or printed
    auto refused = [](const QStringList &args, const char *option, const QString &what, int ms = 120000) {
        const Run r = run(args, ms);
        check(r.code == 2 && r.out.isEmpty() && r.err.contains(QLatin1String(option)), what + QStringLiteral(": ") + QString::number(r.code) + QLatin1Char(' ') + r.err);
    };
    refused({"--limits", "--inst", "invalid", "--example"}, "--limits", QStringLiteral("--limits without its value"));
    refused({"--report", "--example", "--cif", "--inst", "0.05"}, "--cif", QStringLiteral("--cif without its value"));
    refused({"--report", "--library", "--example", "--inst", "0.05", "--inst", "0,06"}, "--inst", QStringLiteral("--inst given twice"));
    refused({"--report", "--library", "--example", "--monochromator", "maybe"}, "--monochromator", QStringLiteral("--monochromator maybe"));
    refused({"--report", "--library", "--example", "--monochromator"}, "--monochromator", QStringLiteral("--monochromator without its value"));
    // unknown options, options of another mode, empty values: named, before anything is read or printed
    refused({"--report", "--library", "--example", "--grains", "5"}, "--grains: not an option", QStringLiteral("--grains (unknown) refused"));
    refused({"--cif", "phase.cif", "--unknown", "--example"}, "--unknown", QStringLiteral("--unknown refused before --cif is read"));
    refused({"--library", "--cif", "", "--example"}, "--cif: the value is empty", QStringLiteral("--cif \"\" refused"));
    refused({"--report", "--library", "--example", "--limits", ""}, "--limits", QStringLiteral("--limits \"\" refused"));
    refused({"--report", "--library", "--example", "--limits", ","}, "--limits", QStringLiteral("--limits , refused"));
    refused({"--report", "--library", "--example", "--limits", " ; "}, "--limits", QStringLiteral("--limits ; refused"));
    refused({"--report", "--library", "--example", "--cell-range", "2"}, "--cell-range: only with --rietveld", QStringLiteral("--cell-range without --rietveld"));
    refused({"--report", "--library", "--example", "--csv"}, "--csv", QStringLiteral("--csv without --series"));
    const Run neg = run({"--report", "--library", "--example", "--inst", "-0,5"});   // a negative number is a value, refused by its range
    check(neg.code == 2 && neg.err.contains(QLatin1String("--inst")) && !neg.err.contains(QLatin1String("missing")), QStringLiteral("--inst -0,5: ") + neg.err);
    const Run semi = run({"--report", "--library", "--example", "--limits", "AskedOne;AskedTwo"});
    check(semi.code == 0 && semi.out.contains(QLatin1String("AskedOne")) && semi.out.contains(QLatin1String("AskedTwo")) &&
              !semi.out.contains(QLatin1String("AskedOne;")), QStringLiteral("--limits with a semicolon: two phases"));
    const Run lists = run({"--report", "--library", "--library", "--example", "--limits", "AskedOne", "--limits", "AskedTwo"});
    check(lists.code == 0 && lists.out.contains(QLatin1String("AskedOne")) && lists.out.contains(QLatin1String("AskedTwo")), QStringLiteral("--limits twice: both lists"));
#ifdef Q_OS_UNIX
    // a structure file that would block when opened (a pipe nobody writes to): the bad number stops the command first
    QTemporaryDir dir;
    const QString fifo = dir.filePath(QStringLiteral("phase.cif"));
    if (::mkfifo(fifo.toLocal8Bit().constData(), 0600) == 0)
        refused({"--cif", fifo, "--inst", "invalid", "--example"}, "--inst", QStringLiteral("--inst checked before --cif is read"), 15000);
#endif
    std::printf("%s\n", failed ? "FAILED" : "all passed");
    return failed ? 1 : 0;
}
