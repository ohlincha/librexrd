// By hand: searches COD through the dialog, fetches the first structure, saves a picture of the list.
#include "gui/coddialog.h"

#include <QApplication>
#include <QTableWidget>
#include <QTimer>
#include <cstdio>

int main(int argc, char **argv) {
    QApplication app(argc, argv);
    CodDialog d;
    d.show();
    d.searchFor(QString::fromUtf8(argc > 1 ? argv[1] : "LiFePO4"));
    auto *t = d.findChild<QTableWidget *>();
    auto *w = new QTimer(&d);
    QObject::connect(w, &QTimer::timeout, &d, [&, w] {
        if (!t->rowCount()) return;
        w->stop();
        if (argc > 2) d.grab().save(QString::fromUtf8(argv[2]));
        std::printf("%d rows, first: %s\n", t->rowCount(), qPrintable(t->item(0, 0)->text()));
        t->selectRow(0);
        emit t->cellDoubleClicked(0, 0);
    });
    w->start(200);
    QTimer::singleShot(80000, &app, [] { std::puts("timed out"); QApplication::exit(1); });
    QObject::connect(&d, &QDialog::finished, &app, [&](int) {
        std::printf("fetched: %s\n", qPrintable(d.files().join(' ')));
        QApplication::exit(d.files().isEmpty());
    });
    return app.exec();
}
