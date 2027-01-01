// The window driven from outside: every control has a command, the commands do what the window does, and a picture of every page.
// librexrd-windowtest LIBREXRD-CLI PICTURE-FOLDER      (offscreen; no network: the search is filled from here)
#include "app/theme.h"
#include "core/cod.h"
#include "core/phase.h"
#include "gui/coddialog.h"
#include "gui/mainwindow.h"
#include "gui/remote.h"

#include <QtWidgets>
#include <QJsonArray>
#include <QLocalSocket>
#include <cstdio>
#include <QNetworkProxy>
#include <QTcpServer>
#ifdef Q_OS_UNIX
#include <sys/stat.h>
#include <unistd.h>
#endif

static int failed = 0;
static void check(bool good, const QString &what) { std::printf("%s %s\n", good ? "ok  " : "FAIL", qPrintable(what)); failed += !good; }

int main(int argc, char **argv) {
    QTemporaryDir tmp;
    qputenv("LIBREXRD_REMOTE", QByteArray("librexrd-test-") + QByteArray::number(QCoreApplication::applicationPid()));
    QStandardPaths::setTestModeEnabled(true);
    QSettings::setDefaultFormat(QSettings::IniFormat);
    QSettings::setPath(QSettings::IniFormat, QSettings::UserScope, tmp.path());
    QApplication app(argc, argv);
    QApplication::setOrganizationName("LibreXRD"), QApplication::setApplicationName("LibreXRD-test");
    Theme::apply(&app, "dark");
    const QString cli = QFileInfo(app.arguments().value(1)).absoluteFilePath(), pictures = QFileInfo(app.arguments().value(2)).absoluteFilePath();
    QDir().mkpath(pictures);
    MainWindow w;
    w.resize(1366, 768);
    w.show();
    Remote r(&w);
    QString why;
    check(r.listen(&why), "the window listens " + why);
    {   // one window per user listens: a second one is refused and the first keeps the socket
        MainWindow w2;
        Remote r2(&w2);
        QString why2;
        check(!r2.listen(&why2) && why2.contains("opened first"), "a second window does not listen: " + why2);
    }
#ifdef Q_OS_UNIX
    {   // the socket's folder: a folder (not a link), this user's, nobody else may do anything in it
        const QString dir = QFileInfo(Remote::socketName()).absolutePath();
        struct stat st;
        check(dir.endsWith("librexrd-" + QString::number(::getuid())) && ::lstat(QFile::encodeName(dir).constData(), &st) == 0 && S_ISDIR(st.st_mode) &&
              st.st_uid == ::getuid() && (st.st_mode & 077) == 0, "the socket is in a private folder of the user: " + Remote::socketName());
        const QByteArray name = qgetenv("LIBREXRD_REMOTE");
        QDir(tmp.path()).mkpath("open/sub"), QDir(tmp.path()).mkpath("private");
        QFile::setPermissions(tmp.filePath("open"), QFileDevice::ReadOwner | QFileDevice::WriteOwner | QFileDevice::ExeOwner | QFileDevice::ReadGroup | QFileDevice::ExeGroup | QFileDevice::ReadOther | QFileDevice::ExeOther);
        QFile::setPermissions(tmp.filePath("private"), QFileDevice::ReadOwner | QFileDevice::WriteOwner | QFileDevice::ExeOwner);
        check(QFile::link(tmp.filePath("open/sub"), tmp.filePath("private/link")) && QFileInfo(tmp.filePath("private/link")).isSymLink() &&
              QFileInfo(tmp.filePath("private/link")).canonicalFilePath() == QFileInfo(tmp.filePath("open/sub")).canonicalFilePath(), "the link private/link leads to open/sub");
        qputenv("LIBREXRD_REMOTE", QFile::encodeName(tmp.filePath("open/sock")));
        check(Remote::socketName().isEmpty(), "an existing folder others may read is refused");
        qputenv("LIBREXRD_REMOTE", QFile::encodeName(tmp.filePath("private/link/../sock")));   // checked as private/, it would be open/
        check(Remote::socketName().isEmpty(), "a link and .. out of the private folder are refused: " + Remote::socketName());
        qputenv("LIBREXRD_REMOTE", QFile::encodeName(tmp.filePath("private/sock")));
        check(Remote::socketName() == QFileInfo(tmp.filePath("private")).canonicalFilePath() + "/sock", "a private folder: the socket in it " + Remote::socketName());
        qputenv("LIBREXRD_REMOTE", name);
    }
#endif
    const auto run = [&](const QString &cmd, const QStringList &a = {}) { return r.handle({{"cmd", cmd}, {"args", QJsonArray::fromStringList(a)}, {"cwd", tmp.path()}}); };
    int code = 0;
    const auto shell = [&](const QStringList &a) {   // the real command-line program
        QProcess p;
        p.setWorkingDirectory(tmp.path());
        p.start(cli, QStringList{"--remote"} + a);
        QElapsedTimer t;
        t.start();
        while (p.state() != QProcess::NotRunning && t.elapsed() < 60000) QApplication::processEvents(QEventLoop::AllEvents, 20);
        code = p.exitCode();
        if (const QByteArray e = p.readAllStandardError(); !e.isEmpty()) std::printf("  %s", e.constData());
        return QJsonDocument::fromJson(p.readAllStandardOutput()).object();
    };
    const auto covered = [&](const QString &where) { const QStringList u = r.uncovered(); check(u.isEmpty(), where + ": every control has a command " + u.join("; ")); };
    covered("window");
    for (const auto &c : r.commands()) check(!c.help.isEmpty() && c.example.startsWith(c.name), "help and example: " + c.name);

    check(!run("table")["ok"].toBool() && !run("report")["ok"].toBool(), "nothing open: refused");
    check(run("example")["scans"].toArray().size() == 1, "example");
    QFile xy(tmp.filePath("one.xy"));   // three synthetic peaks
    if (xy.open(QIODevice::WriteOnly)) for (int i = 0; i < 3000; ++i) {
        const double x = 20 + 0.02 * i;
        double y = 100 + (i * 7919 % 13);
        for (const double p : {38.5, 44.7, 65.1}) y += 4000 * std::exp(-std::pow((x - p) / 0.08, 2));
        xy.write(QStringLiteral("%1 %2\n").arg(x, 0, 'f', 2).arg(y, 0, 'f', 0).toLatin1());
    }
    xy.close();
    const QJsonObject o = shell({"add", "one.xy"});
    check(code == 0 && o["busy"].toBool(), "add answers busy");
    check(shell({"wait", "60"})["scans"].toArray().size() == 2 && code == 0, "wait answers when it is done");
    shell({"page", "nowhere"});
    check(code == 1, "refused: exit code 1");
    check(run("scan", {"number", "1"})["scan_shown"].toInt() == 1, "scan");
    for (const QString &theme : {QString("dark"), QString("light")}) {
        run("theme", {theme}), QApplication::processEvents();
        for (const char *page : {"Phases", "Peaks", "Cell and size", "Layer spacing", "Compare scans"}) {
            check(run("page", {page})["ok"].toBool(), QString("page ") + page);
            QApplication::processEvents();
            const QJsonObject t = run("table");
            check(!t["columns"].toArray().isEmpty() && !t["rows"].toArray().isEmpty(), "table");
            for (const auto &m : t["meaning"].toObject()) if (m.toString().isEmpty()) check(false, QString("a column without a meaning: ") + page);
            auto *table = w.findChild<QStackedWidget *>()->findChild<QTableWidget *>();
            for (auto *x : w.findChildren<QTableWidget *>()) if (x->isVisible()) table = x;
            check(run("picture", {QDir(pictures).filePath(theme + '-' + QString(page).section(' ', 0, 0) + ".png"), "--replace"})["ok"].toBool(), "picture");
            check(table->horizontalScrollBar()->maximum() <= 2, QString("%1: the table fits its width (%2 px over)").arg(page).arg(table->horizontalScrollBar()->maximum()));
        }
    }
    check(w.width() == 1366 && w.height() == 768, "the window keeps its size");
    {   // Rietveld: one button on page Phases, off the GUI thread; the result in words, the fit and the difference in the plot
        run("scan", {"number", "1"}), run("page", {"Phases"});
        const QJsonObject a = run("refine");
        check(a["ok"].toBool(), "refine starts");
        QElapsedTimer t;
        t.start();
        while (run("state")["busy"].toBool() && t.elapsed() < 60000) QApplication::processEvents(QEventLoop::AllEvents, 20);
        const QJsonObject res = run("refinement");
        const QString text = res["text"].toString();
        check(res["ok"].toBool() && res["numbers"].toObject()["phases"].toArray().size() == 3, "refinement: the three phases of the example " + text.left(300));
        check(text.contains("wt%") && text.contains("mol%") && text.contains("sample and structure errors"), "refinement: in words, ± explained");
        const QJsonObject p0 = res["numbers"].toObject()["phases"].toArray().first().toObject();
        check(p0["uWt"].toDouble() > p0["sWt"].toDouble() && p0["uWt"].toDouble() >= 0.5, QString("refinement: the ± shown is the realistic one (%1), the statistical ESD apart (%2)").arg(p0["uWt"].toDouble()).arg(p0["sWt"].toDouble()));
        QTextBrowser *rt = nullptr, *sum = nullptr;
        for (auto *b : w.findChildren<QTextBrowser *>()) {
            if (b->toPlainText().contains("Cell (Å)")) rt = b;
            if (b->toPlainText().contains("Amounts: Rietveld refinement")) sum = b;
        }
        check(sum && sum->toPlainText().contains("Before the refinement") == false, "Summary: the refined amounts, the peak-area ones only under Details");
        for (const QSize sz : {QSize(1366, 768), QSize(1536, 864)})
            for (const QString &theme : {QString("light"), QString("dark")}) {
                w.resize(sz), run("theme", {theme}), QApplication::processEvents();
                const QJsonObject p = run("picture", {QDir(pictures).filePath(QString("%1-refine-%2.png").arg(theme).arg(sz.width())), "--replace"});
                check(p["ok"].toBool(), "picture: refine " + p["error"].toString());
                check(rt && rt->verticalScrollBar()->maximum() == 0, QString("Refinement fits without scrolling at %1 (%2 px over)").arg(sz.width()).arg(rt ? rt->verticalScrollBar()->maximum() : -1));
            }
        w.resize(1366, 768), QApplication::processEvents();
        check(run("tick", {"off", "all"})["ticked"].toArray().isEmpty(), "tick off all");
        check(run("tick", {"on", "1"})["ticked"].toArray().size() == 1 && !run("tick", {"on", "99"})["ok"].toBool() && !run("tick", {"maybe", "1"})["ok"].toBool(), "tick on 1; a row not there is refused");
        check(run("refinement", {"details"})["ok"].toBool() && w.findChild<QTabWidget *>()->currentIndex() == 2, "refinement details shows that tab");
        check(run("refinement", {"found"})["ok"].toBool() && w.findChild<QTabWidget *>()->currentIndex() == 0 && !run("refinement", {"elsewhere"})["ok"].toBool(), "refinement found");
        run("tick", {"off", "all"});   // nothing ticked: refused, and the earlier result is gone (window and commands)
        const QJsonObject none = run("refine");
        check(!none["ok"].toBool() && none["error"].toString().contains("Tick at least one"), "refine with nothing ticked is refused: " + none["error"].toString());
        check(!run("refinement")["ok"].toBool() && !run("refinement", {"details"})["ok"].toBool() && !w.findChild<QTabWidget *>()->isTabEnabled(2), "and the earlier refinement is no longer shown");
    }
    check(run("peak", {"38.5"})["ok"].toBool() || run("scan", {"number", "2"})["ok"].toBool(), "peak");
    check(run("width", {"0.05"})["instrument_peak_width_deg_2theta"].toDouble() == 0.05 && !run("width", {"7"})["ok"].toBool(), "width");
    check(run("references", {"off", "all"})["references_compared"].toInt() == 0, "references off");
    check(run("answers")["result"].toString().contains("no references compared"), "said without references");
    const int all = run("references", {"on", "all"})["references_compared"].toInt();
    check(all > 25 && run("references", {"off", "1"})["references_compared"].toInt() == all - 1, "one reference off");
    check(!run("references", {"remove", "1"})["ok"].toBool(), "a built-in reference is not removed");
    QFile card(tmp.filePath("card.csv"));
    if (card.open(QIODevice::WriteOnly)) card.write("d,I\n2.338,100\n2.024,47\n1.431,22\n");
    card.close();
    check(run("references", {"add", "card.csv"})["references_listed"].toInt() == all + 1, "references add");
    {   // a card (lines, no crystal structure) cannot be ticked: not by name, not with all
        run("scan", {"number", "2"}), run("page", {"Phases"});
        int row = -1;
        QString phase;
        const QJsonArray rows = run("table")["rows"].toArray();
        for (int i = 0; i < rows.size() && row < 0; ++i)
            for (const auto &c : rows[i].toArray()) if (c.toString().contains("card", Qt::CaseInsensitive)) { row = i, phase = rows[i].toArray().first().toString(); break; }
        check(row >= 0, "the card is in the table of phases");
        const QJsonObject t = run("tick", {"on", QString::number(row + 1)});
        check(row >= 0 && !t["ok"].toBool() && t["error"].toString().contains("No crystal structure"), "a card is not ticked: " + t["error"].toString());
        check(!run("tick", {"on", "all"})["ticked"].toArray().contains(QJsonValue(phase)), "tick on all leaves the card out");
        QTableWidget *cell = nullptr;
        for (auto *x : w.findChildren<QTableWidget *>()) if (row >= 0 && x->rowCount() == rows.size() && x->item(row, 0) && x->item(row, 0)->text() == phase) cell = x;
        check(cell && !(cell->item(row, 0)->flags() & Qt::ItemIsUserCheckable), "the window shows no tick box for it either");
    }
    check(run("references", {"remove", "1"})["references_listed"].toInt() == all, "references remove");
    check(run("save", {"r.txt"})["ok"].toBool() && !run("save", {"r.txt"})["ok"].toBool() && run("save", {"r.txt", "--replace"})["ok"].toBool(), "save; replace is asked");
    check(run("export", {"t.txt"})["ok"].toBool() && run("copy", {"report"})["ok"].toBool(), "export, copy");
    check(!run("export", {"t.txt"})["ok"].toBool() && run("export", {"t.txt", "--replace"})["ok"].toBool(), "export: replace is asked");
#ifdef Q_OS_UNIX
    check(QFile::link(tmp.filePath("r.txt"), tmp.filePath("link.txt")) && QFileInfo(tmp.filePath("link.txt")).isSymLink() &&
          QFileInfo(tmp.filePath("link.txt")).canonicalFilePath() == QFileInfo(tmp.filePath("r.txt")).canonicalFilePath(), "the link link.txt leads to r.txt");
    {   // a file replaced keeps its mode (a private one stays private); a new one gets the usual mode (0666 less the umask)
        struct stat st;
        const mode_t mask = ::umask(0);
        ::umask(mask);
        check(::stat(QFile::encodeName(tmp.filePath("t.txt")).constData(), &st) == 0 && (st.st_mode & 07777) == (0666 & ~mask), "a new file: the usual mode");
        ::chmod(QFile::encodeName(tmp.filePath("r.txt")).constData(), 0600);
        check(run("save", {"r.txt", "--replace"})["ok"].toBool() && ::stat(QFile::encodeName(tmp.filePath("r.txt")).constData(), &st) == 0 && (st.st_mode & 07777) == 0600, "a private file replaced stays private");
    }
    const QJsonObject l = run("save", {"link.txt", "--replace"});
    check(!l["ok"].toBool() && l["error"].toString().contains("link"), "a link is not written through");
#endif
    check(run("zoom", {"30", "40"})["ok"].toBool() && run("zoom", {"30", "40", "0", "500"})["ok"].toBool() && run("zoom", {"reset"})["ok"].toBool() && !run("zoom", {"30"})["ok"].toBool(), "zoom");
    check(run("points", {"on"})["ok"].toBool() && run("points", {"off"})["ok"].toBool() && run("details", {"on"})["ok"].toBool(), "points, details");
    for (const char *t : {"instructions", "methods", "about"}) {
        check(!run("help", {t})["text"].toString().isEmpty(), QString("help ") + t);
        covered(QString("dialog ") + t);
        check(!run("page", {"Peaks"})["ok"].toBool(), "a dialog is open: refused");
        run("picture", {QDir(pictures).filePath(QString("dialog-") + t + ".png"), "--replace"});
        check(run("close")["ok"].toBool(), "close");
        QApplication::sendPostedEvents(nullptr, QEvent::DeferredDelete);
    }
    const QJsonObject q = run("search", {"hematite"});
    check(!q["ok"].toBool() && q["choices"].toArray().size() == 1, "the search asks before it goes online");
    check(!w.findChild<CodDialog *>(), "and has opened nothing");
    CodDialog d(&w);
    d.open();
    covered("search dialog");
    xrd::CodEntry e;
    e.id = "1000000", e.formula = "Si", e.name = "Silicon", e.spaceGroup = "F d -3 m", e.a = e.b = e.c = 5.431, e.alpha = e.beta = e.gamma = 90;
    d.showFound({e});
    check(run("search", {"list"})["search"].toObject()["found"].toArray().size() == 1 && !run("search", {"add", "9"})["ok"].toBool(), "search list");
    run("picture", {QDir(pictures).filePath("dialog-search.png"), "--replace"});
    run("close");
    {   // a solid solution in two compositions (two cells of one structure, 60 : 40): the Phases page and File > Table of all scans
        xrd::Phase ce;
        for (const auto &p : xrd::builtInPhases()) if (p.name.startsWith(QStringLiteral("CeO₂"))) ce = p;
        QFile f(tmp.filePath("two-cells.xy"));
        if (!ce.name.isEmpty() && f.open(QIODevice::WriteOnly)) {
            QVector<QPair<double, double>> lines;
            for (const double a : {ce.a, ce.a * 0.992}) {
                xrd::Phase q = ce;
                q.a = q.b = q.c = a;
                for (const auto &r : xrd::powderPattern(q, 1.540598, 90, 15)) lines << qMakePair(r.tth, r.intensity * (a == ce.a ? 0.6 : 0.4));
            }
            for (int i = 0; i < 3750; ++i) {
                const double x = 15 + 0.02 * i;
                double y = 150 + (i * 7919 % 17);
                for (const auto &l : lines) y += 60 * l.second * std::exp(-std::pow((x - l.first) / 0.07, 2));
                f.write(QStringLiteral("%1 %2\n").arg(x, 0, 'f', 2).arg(y, 0, 'f', 0).toLatin1());
            }
            f.close();
            const QJsonObject added = run("add", {"two-cells.xy"});
            check(added["busy"].toBool(), "add answers busy");
            const QJsonObject q = run("quit");
            check(!q["ok"].toBool() && q["choices"].toArray().contains(QJsonValue("quit --anyway")), "quit while work is under way asks first");
            check(shell({"wait", "60"})["scans"].toArray().size() == 3 && code == 0, "a scan with two cells added");
            run("scan", {"number", "3"});
            for (const QString &theme : {QString("light"), QString("dark")}) {
                run("theme", {theme}), run("page", {"Phases"}), QApplication::processEvents();
                check(run("picture", {QDir(pictures).filePath(theme + "-two-cells-Phases.png"), "--replace"})["ok"].toBool(), "picture: two cells");
                for (QAction *x : w.menuBar()->findChildren<QAction *>()) if (x->text() == QStringLiteral("Table of all scans…")) x->trigger();
                QApplication::processEvents();
                QDialog *d = nullptr;
                for (auto *x : w.findChildren<QDialog *>()) if (x->isVisible() && x->windowTitle() == QStringLiteral("All scans")) d = x;
                check(d, "File > Table of all scans opens");
                if (!d) continue;
                QApplication::processEvents();
                d->grab().save(QDir(pictures).filePath(theme + "-all-scans.png"));
                auto *t = d->findChild<QTableWidget *>();
                check(t && t->rowCount() == 3, QStringLiteral("the table of all scans: one row per scan (%1)").arg(t ? t->rowCount() : -1));
                d->close(), QApplication::processEvents();
            }
        }
    }
    run("close");
    QLocalSocket s;   // too long: answered once, then dropped
    s.connectToServer(Remote::socketName());
    QApplication::processEvents();
    s.write(QByteArray(3 << 20, 'x')), s.write("\n");
    QByteArray got;
    for (QElapsedTimer t = [] { QElapsedTimer x; x.start(); return x; }(); t.elapsed() < 1500;) QApplication::processEvents(QEventLoop::AllEvents, 20), got += s.readAll();
    check(got.count('\n') == 1 && got.contains("too long"), "a too long command is answered once");
    s.abort();
    {   // the 10 s for a whole command run on over parts of it: a sender of a byte now and then is dropped all the same
        QLocalSocket slow;
        slow.connectToServer(Remote::socketName());
        QElapsedTimer t;
        t.start();
        bool at9 = false;
        for (qint64 next = 0; slow.state() == QLocalSocket::ConnectedState && t.elapsed() < 15000;) {
            if (t.elapsed() >= next) slow.write(next ? " " : "{\"cmd\":"), slow.flush(), next += 2000;
            QApplication::processEvents(QEventLoop::AllEvents, 20);
            if (t.elapsed() >= 9700 && t.elapsed() < 9950) at9 = at9 || slow.state() == QLocalSocket::ConnectedState;
        }
        check(at9 && slow.state() != QLocalSocket::ConnectedState && t.elapsed() < 12000, QString("a command in parts is dropped after 10 s (%1 ms)").arg(t.elapsed()));
    }
    {   // the window held up past a connection's 10 s: a command that arrives then is dropped, not carried out, whichever of
        // its readyRead and the overdue timer the event loop handles first
        QLocalSocket held;
        held.connectToServer(Remote::socketName());
        held.write("{\"cmd\":\"state\"}\n"), held.flush();
        for (int i = 0; i < 200 && !held.canReadLine(); ++i) QApplication::processEvents(QEventLoop::AllEvents, 20), held.waitForReadyRead(5);
        check(held.readLine().contains("\"ok\":true"), "a first command in time");   // answered: the connection's 10 s start again
        QThread::msleep(10200);   // the window does nothing meanwhile
        held.write("{\"cmd\":\"state\"}\n"), held.flush();
        QElapsedTimer ht;
        ht.start();
        while (held.state() == QLocalSocket::ConnectedState && ht.elapsed() < 3000) QApplication::processEvents(QEventLoop::AllEvents, 20), held.waitForReadyRead(5);
        check(!held.canReadLine() && held.state() != QLocalSocket::ConnectedState, "a command after the 10 s is dropped, not answered");
    }
    check(run("clear")["scans"].toArray().isEmpty(), "clear");
    qputenv("LIBREXRD_REMOTE", "librexrd-test-nobody");
    shell({"state"});
    check(code == 2, "no window: exit code 2");
    qputenv("LIBREXRD_REMOTE", QByteArray("librexrd-test-") + QByteArray::number(QCoreApplication::applicationPid()));
    {   // quit during a search (a modal dialog): asked first; --anyway cancels the search and closes. Meanwhile only state and help
        QTcpServer silent;   // a proxy that never answers: the search stays under way, and nothing leaves the computer
        silent.listen(QHostAddress::LocalHost);
        QNetworkProxy::setApplicationProxy(QNetworkProxy(QNetworkProxy::HttpProxy, "127.0.0.1", silent.serverPort()));
        check(run("search", {"silicon", "--online"})["busy"].toBool(), "a search under way");
        QElapsedTimer t;
        t.start();
        const QJsonObject wt = shell({"wait", "1"});
        check(!wt["ok"].toBool() && wt["error"].toString().contains("still under way") && t.elapsed() >= 900 && t.elapsed() < 4000,
              QString("wait 1 answers after a second (%1 ms): %2").arg(t.elapsed()).arg(wt["error"].toString()));
        const QJsonObject asked = run("quit");
        check(!asked["ok"].toBool() && asked["choices"].toArray().contains(QJsonValue("wait")) && asked["choices"].toArray().contains(QJsonValue("quit --anyway")),
              "quit during a search asks first: " + asked["error"].toString());
        const QJsonObject q = run("quit", {"--anyway"});
        check(q["closing"].toBool() && !QApplication::activeModalWidget() && !run("state")["busy"].toBool(), "quit --anyway cancels the search");
        check(run("page", {"Peaks"})["error"].toString() == "closing" && run("state")["closing"].toBool(), "closing: other commands refused");
        t.start();
        while (w.isVisible() && t.elapsed() < 3000) QApplication::processEvents(QEventLoop::AllEvents, 20);
        check(!w.isVisible(), "quit closes the window");
    }
    std::printf("%d commands, %d failed\n", int(r.commands().size()), failed);
    return failed ? 1 : 0;
}
