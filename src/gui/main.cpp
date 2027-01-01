// LibreXRD: the window.  LibreXRD [FILE|FOLDER...];  LIBREXRD_SHOT=out.png[,SECONDS[,TAB]] saves a screenshot and quits
#include "app/theme.h"
#include "gui/mainwindow.h"
#include "gui/remote.h"

#include <QApplication>
#include "app/plot.h"

#include <QIcon>
#include <QMouseEvent>
#include <QStatusBar>
#include <QListWidget>
#include <QTabBar>
#include <QTextBrowser>
#include <QTimer>
#include <QUrl>

int main(int argc, char **argv) {
    QApplication app(argc, argv);
    QApplication::setOrganizationName(QStringLiteral("LibreXRD"));
    QApplication::setApplicationName(QStringLiteral("LibreXRD"));
    QApplication::setApplicationVersion(QStringLiteral(LIBREXRD_VERSION));
    QGuiApplication::setDesktopFileName(QStringLiteral("io.github.ohlincha.librexrd"));   // Wayland app id = the .desktop file
    Theme::apply(&app, Theme::saved("LIBREXRD_THEME"));
    QApplication::setWindowIcon(QIcon(QStringLiteral(":/icon.png")));
    MainWindow w;
    w.resize(1536, 864);
    if (const QStringList wh = qEnvironmentVariable("LIBREXRD_SIZE").split(QLatin1Char('x')); wh.size() == 2) w.resize(wh[0].toInt(), wh[1].toInt());   // for pictures: 1366x768
    w.show();
    Remote remote(&w);   // librexrd-cli --remote COMMAND: the window listens from the start (not for a screenshot run)
    if (QString why; qEnvironmentVariable("LIBREXRD_SHOT").isEmpty() && !remote.listen(&why)) w.statusBar()->showMessage(why, 10000);
    if (app.arguments().size() > 1) w.openFiles(app.arguments().mid(1));
    if (qEnvironmentVariableIsSet("LIBREXRD_EXAMPLE")) w.openExample();
    if (qEnvironmentVariableIsSet("LIBREXRD_MODE"))
        if (auto *m = w.findChild<QListWidget *>()) m->setCurrentRow(qEnvironmentVariableIntValue("LIBREXRD_MODE"));
    if (qEnvironmentVariableIsSet("LIBREXRD_BOX"))   // test: right-drag a box over the plot from x0 to x1 (fractions of its width)
        QTimer::singleShot(1200, &w, [&w] {
            auto *p = w.findChild<Plot *>();
            if (!p) return;
            const QString b = qEnvironmentVariable("LIBREXRD_BOX");
            const QPointF a(p->width() * b.section(',', 0, 0).toDouble(), p->height() * 0.1), c(p->width() * b.section(',', 1, 1).toDouble(), p->height() * 0.8);
            QMouseEvent press(QEvent::MouseButtonPress, a, p->mapToGlobal(a), Qt::RightButton, Qt::RightButton, Qt::NoModifier);
            QMouseEvent move(QEvent::MouseMove, c, p->mapToGlobal(c), Qt::NoButton, Qt::RightButton, Qt::NoModifier);
            QMouseEvent release(QEvent::MouseButtonRelease, c, p->mapToGlobal(c), Qt::RightButton, Qt::NoButton, Qt::NoModifier);
            QApplication::sendEvent(p, &press);
            QApplication::sendEvent(p, &move);
            QApplication::sendEvent(p, &release);
        });
    const QString shot = qEnvironmentVariable("LIBREXRD_SHOT");
    if (!shot.isEmpty()) {
        const int tab = shot.section(',', 2, 2).isEmpty() ? -1 : shot.section(',', 2, 2).toInt();
        if (tab >= 0) QTimer::singleShot(500, &w, [&w, tab] { if (auto *t = w.findChild<QTabBar *>()) t->setCurrentIndex(tab); });
        QTimer::singleShot(int(1000 * (shot.section(',', 1, 1).isEmpty() ? 2 : shot.section(',', 1, 1).toDouble())), &w, [&w, shot] {
            if (qEnvironmentVariableIsSet("LIBREXRD_DETAILS"))   // with the notes behind Details open
                for (auto *b : w.findChildren<QTextBrowser *>()) emit b->anchorClicked(QUrl(QStringLiteral("notes")));
            QApplication::processEvents();
            w.grab().save(shot.section(',', 0, 0));
            QApplication::quit();
        });
    }
    return app.exec();
}
