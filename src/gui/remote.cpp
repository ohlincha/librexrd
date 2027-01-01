#include "gui/remote.h"

#include "app/plot.h"
#include "app/theme.h"
#include "core/demo.h"
#include "gui/coddialog.h"
#include "gui/mainwindow.h"
#include "gui/remoteclient.h"

#include <QtWidgets>
#include <QJsonArray>
#include <QJsonDocument>
#include <QLocalServer>
#include <QLocalSocket>
#include <QTemporaryFile>
#include <QThread>

#include <cerrno>
#ifdef Q_OS_WIN
#include <windows.h>
#else
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace {
QString u(const char *t) { return QString::fromUtf8(t); }
QJsonArray list(const QStringList &l) { return QJsonArray::fromStringList(l); }
QJsonObject ok(QJsonObject o = {}) { o["ok"] = true; return o; }
QJsonObject no(const QString &why, const QStringList &choices = {}) {   // a question of the program is an answer with its choices
    QJsonObject o{{"ok", false}, {"error", why}};
    if (!choices.isEmpty()) o["choices"] = list(choices);
    return o;
}
QString plain(const QString &t) { return (Qt::mightBeRichText(t) ? QTextDocumentFragment::fromHtml(t).toPlainText() : t).trimmed(); }
int find(const QStringList &names, const QString &what) {   // the whole name first, then the only one that begins so
    int hit = -1;
    for (int i = 0; i < names.size(); ++i) if (!names[i].compare(what, Qt::CaseInsensitive)) return i;
    for (int i = 0; i < names.size(); ++i) if (!what.isEmpty() && names[i].startsWith(what, Qt::CaseInsensitive)) { if (hit >= 0) return -1; hit = i; }
    return hit;
}
bool number(const QString &t, double *v) {
    bool good = false;
    *v = QString(t).replace(QLatin1Char(','), QLatin1Char('.')).toDouble(&good);
    return good && std::isfinite(*v);
}
void name(QObject *o, const char *commands) { o->setProperty("commands", QString::fromLatin1(commands)); }
}  // namespace

QString Remote::socketName() { return xrdSocketName(); }

QJsonObject Remote::target(QStringList a, const QString &cmd, QString *file, bool *replace_) const {
    const bool replace = a.removeAll(u("--replace"));
    *replace_ = replace;
    const QString f = path(a.join(' '));
    if (f.isEmpty()) return no(u("Which file?"), {cmd + u(" FILE")});
    if (QFileInfo(f).isDir()) return no(u("This is a folder: ") + f);
    if (QFileInfo(f).isSymLink()) return no(u("This is a link to another file: ") + f + u(". Give the file itself."));
    if (!replace && QFileInfo::exists(f)) return no(u("%1 exists. Replace it?").arg(f), {cmd + QLatin1Char(' ') + f + u(" --replace")});
    *file = f;
    return {};
}

bool Remote::place(const QString &f, bool replace, const std::function<bool(const QString &)> &write, QString *why) {
    if (replace) return write(f);   // the writers replace atomically (QSaveFile)
    QTemporaryFile t(QFileInfo(f).absolutePath() + u("/.") + QFileInfo(f).fileName() + u(".XXXXXX"));
    if (!t.open()) return *why = t.errorString(), false;
    t.close();
    const QString at = t.fileName();
    if (!write(at)) return false;
    // a new name only: link() and MoveFileEx without REPLACE_EXISTING fail when the name is taken, also by a link
    t.setAutoRemove(false);
#ifdef Q_OS_WIN
    const bool done = MoveFileExW(reinterpret_cast<LPCWSTR>(QDir::toNativeSeparators(at).utf16()), reinterpret_cast<LPCWSTR>(QDir::toNativeSeparators(f).utf16()), 0);
    const bool taken = !done && (GetLastError() == ERROR_ALREADY_EXISTS || GetLastError() == ERROR_FILE_EXISTS);
#else
    const bool done = ::link(QFile::encodeName(at).constData(), QFile::encodeName(f).constData()) == 0;
    const bool taken = !done && errno == EEXIST;
#endif
    bool copied = done;
    if (!done && !taken) {   // no hard links there (a FAT stick): copied into a file made new (O_EXCL)
        QFile from(at), to(f);
        if (from.open(QIODevice::ReadOnly) && to.open(QIODevice::WriteOnly | QIODevice::NewOnly)) {
            copied = true;
            while (copied && !from.atEnd()) copied = to.write(from.read(1 << 20)) >= 0;
            if (!to.flush() || !copied) copied = false, to.remove();
        }
    }
    QFile::remove(at);
    if (!copied) *why = QFileInfo::exists(f) || QFileInfo(f).isSymLink() ? u("%1 exists. Replace it?").arg(f) : u("Not written: ") + f;
    return copied;
}
QString Remote::path(const QString &p) const { return p.isEmpty() ? p : QDir::cleanPath(QDir(cwd_.isEmpty() ? QDir::currentPath() : cwd_).absoluteFilePath(p)); }

void Remote::add(const QString &n, const QString &args, const QString &help, const QString &example, std::function<QJsonObject(const QStringList &)> run) {
    commands_ << Command{n, args, help, example, std::move(run)};
}


Remote::Remote(MainWindow *w) : QObject(w), w_(w) {
    qApp->installEventFilter(this);   // the modal dialogs shown: busy()
    const auto pages = [this] { QStringList t; for (int i = 0; i < w_->modes_->count(); ++i) t << w_->modes_->item(i)->text(); return t; };
    const auto files = [this](const QStringList &a, QStringList *f, const char *cmd) {   // empty: all exist
        for (const QString &p : a) if (*f << path(p); !QFileInfo::exists(f->last())) return no(u("No such file: ") + f->last());
        return f->isEmpty() ? no(u("Which files?"), {u(cmd) + u(" FILE")}) : QJsonObject();
    };
    add("help", "[COMMAND | instructions | methods | about]", "All commands; or a text of the Help menu, opened in the window (close it with: close)", "help zoom", [this](const QStringList &a) {
        const QString t = a.value(0).toLower();
        if (t == "instructions" || t == "methods" || t == "about") {
            if (QApplication::activeModalWidget()) return no(u("A dialog is open."), {"close"});
            if (t == "about") {
                w_->about();
                const auto *m = qobject_cast<QMessageBox *>(QApplication::activeModalWidget());
                return ok({{"text", m ? plain(m->text()) : QString()}, {"next", "close"}});
            }
            w_->help(t == "methods");
            return ok({{"text", w_->helpText_->toPlainText()}, {"next", "close"}});
        }
        QJsonArray all;
        for (const Command &c : commands_) if (t.isEmpty() || c.name == t) all << QJsonObject{{"command", c.name}, {"arguments", c.args}, {"help", c.help}, {"example", u("librexrd-cli --remote ") + c.example}};
        return all.isEmpty() ? no(u("No command ") + t, {"help"}) : ok({{"commands", all}});
    });
    add("state", "", "Scans open, scan and page shown, result, settings, files not opened, dialog, and whether an analysis runs", "state", [this](const QStringList &) { return ok(state()); });
    add("open", "FILE|FOLDER...", "Opens scans or whole folders. The scans open before are closed (keep them: add)", "open scan.xy", [this, files](const QStringList &a) {
        QStringList f;
        if (const QJsonObject e = files(a, &f, "open"); !e.isEmpty()) return e;
        return work([this, f] { w_->openFiles(f); }, true);
    });
    add("add", "FILE|FOLDER...", "Opens scans beside those open, to compare", "add second.xy", [this, files](const QStringList &a) {
        QStringList f;
        if (const QJsonObject e = files(a, &f, "add"); !e.isEmpty()) return e;
        return work([this, f] { w_->openFiles(f, true); }, true);
    });
    add("example", "", "Opens the calculated example scan beside those open", "example", [this](const QStringList &) { return work([this] { w_->openExample(); }); });
    add("clear", "", "Closes all scans. Files are not changed", "clear", [this](const QStringList &) { w_->clearAll(); return ok(state()); });
    add("analyse", "", "Analyses all open scans again", "analyse", [this](const QStringList &) {
        if (w_->scans_.isEmpty()) return no(u("No scans open"), {"open FILE"});
        return work([this] { w_->analyse(); });
    });
    add("wait", "[SECONDS]", "Answers when the analysis is done (at most SECONDS, 600 without)", "wait 300", [this](const QStringList &) { return ok(state()); });   // while one runs: read()
    add("page", "NAME", "Shows a page (mode)", "page Peaks", [this, pages](const QStringList &a) {
        const int k = find(pages(), a.join(' '));
        if (k < 0) return no(u("Which page?"), pages());
        w_->modes_->setCurrentRow(k);
        return ok(state());
    });
    add("scan", "NAME | number N", "Shows an open scan (N from 1, as in state)", "scan number 2", [this](const QStringList &a) {
        QStringList n;
        for (const auto &s : w_->scans_) n << s.name;
        const int k = a.value(0) == "number" ? a.value(1).toInt() - 1 : n.count(a.join(' ')) > 1 ? -1 : find(n, a.join(' '));
        if (k < 0 || k >= n.size()) { for (int i = 0; i < n.size(); ++i) n[i] = u("number %1 (%2)").arg(i + 1).arg(n[i]); return no(n.isEmpty() ? u("No scans open") : u("Which scan?"), n); }
        w_->scan_->setCurrentIndex(k);
        return ok(state());
    });
    add("answers", "", "What the window says on the right: result, phases present, findings with what to do", "answers", [this](const QStringList &) { return answersNow(); });
    add("table", "", "The table of the page: columns with their meaning, and rows", "table", [this](const QStringList &) { return tableNow(); });
    add("details", "on|off", "The notes that change no answer, and all files not opened, in the Summary", "details on", [this](const QStringList &a) {
        if (a.value(0) != "on" && a.value(0) != "off") return no(u("On or off?"), {"on", "off"});
        w_->notesOpen_ = w_->allNotOpened_ = a[0] == "on";
        w_->showScan(w_->scan_->currentIndex());
        return ok({{"summary", w_->summary_->toPlainText()}});
    });
    add("peak", "ANGLE | none", "Page Peaks: picks the peak nearest to this 2θ (°) in the table and marks it in the plot", "peak 35.6", [this](const QStringList &a) {
        const int k = w_->scan_->currentIndex();
        if (k < 0 || k >= w_->results_.size()) return no(u("No scans open"), {"open FILE"});
        if (a.value(0) == "none") { w_->peaks_->clearSelection(); return ok(); }
        const auto &p = w_->results_[k].pt.peaks;
        double x = 0;
        if (!number(a.value(0), &x)) return no(u("At which angle (° 2θ)?"), {"peak ANGLE", "peak none"});
        int best = -1;
        for (int i = 0; i < p.size(); ++i) if (best < 0 || std::abs(p[i].tth - x) < std::abs(p[best].tth - x)) best = i;
        if (best < 0 || std::abs(p[best].tth - x) > 0.6) return no(u("No peak within 0.6° of %1° 2θ.").arg(x));
        w_->modes_->setCurrentRow(1), w_->peaks_->selectRow(best), w_->peaks_->scrollToItem(w_->peaks_->item(best, 0));
        QJsonObject o;
        for (int j = 0; j < w_->peaks_->columnCount(); ++j) o[w_->peaks_->horizontalHeaderItem(j)->text().replace('\n', ' ')] = w_->peaks_->item(best, j)->text();
        return ok({{"peak", o}});
    });
    add("width", "DEGREES | unknown", "Instrument peak width: FWHM (° 2θ) of a standard; taken off the peak widths before sizes are calculated", "width 0.06", [this](const QStringList &a) {
        double v = 0;
        if (a.value(0) != "unknown" && (!number(a.value(0), &v) || v <= 0 || v > w_->inst_->maximum())) return no(u("Which width? More than 0, at most %1° 2θ.").arg(w_->inst_->maximum()), {"width DEGREES", "width unknown"});
        return work([this, v] { w_->inst_->setValue(v); emit w_->inst_->editingFinished(); });
    });
    add("references", "[on|off N|NAME|all | add FILE... | remove N|NAME]", "References compared with the scans: list, tick, add files (CIF, cards), remove own ones", "references off all", [this, files](QStringList a) {
        const QString what = a.isEmpty() ? QString() : a.takeFirst();
        if (what.isEmpty()) return ok({{"references", references()}});
        if (what == "add") {
            QStringList f;
            if (const QJsonObject e = files(a, &f, "references add"); !e.isEmpty()) return e;
            QStringList bad;
            for (const QString &p : f) { QVector<xrd::Phase> t; QString e; if (!xrd::readReference(p, &t, &e)) bad << QFileInfo(p).fileName() + u(": ") + e; }
            if (!bad.isEmpty()) return no(u("Not read, nothing added: ") + bad.join(u("; ")));
            return work([this, f] { w_->addReferences(f); });
        }
        if (what != "on" && what != "off" && what != "remove") return no(u("What with the references?"), {"references on N", "references off N", "references add FILE", "references remove N"});
        QStringList n;
        for (int i = 0; i < w_->refList_->count(); ++i) n << w_->refList_->item(i)->text();
        QList<int> rows;
        bool isNumber = false;
        const QString t = a.join(' ');
        const int num = t.toInt(&isNumber);
        if (t == "all" && what != "remove") for (int i = 0; i < n.size(); ++i) rows << i;
        else if (const int k = isNumber ? num - 1 : n.count(t) > 1 ? -1 : find(n, t); k >= 0 && k < n.size()) rows << k;
        else { for (int i = 0; i < n.size(); ++i) n[i] = u("%1 (%2)").arg(i + 1).arg(n[i]); return no(u("Which reference? Its number or name."), n); }
        if (what != "remove") return work([this, rows, what] { w_->useReferences(rows, what == "on"); });
        w_->refList_->setCurrentRow(rows[0]);
        if (!w_->removeRef_->isEnabled()) return no(u("A built-in reference stays in the list."), {u("references off %1").arg(rows[0] + 1)});
        return work([this] { w_->removeRef_->click(); });
    });
    add("search", "TEXT --online | list | add N...", "Crystallography Open Database (COD): search by formula, elements or name; then add rows of the list as references", "search hematite --online", [this](QStringList a) {
        QPointer<CodDialog> d = w_->findChild<CodDialog *>();
        const bool online = a.removeAll(u("--online"));
        const QString what = a.value(0), text = a.join(' ');
        if (what == "list" || what == "add") {
            if (!d || !d->isVisible()) return no(u("No search is open."), {"search TEXT"});
            if (what == "list") return ok(state());
            QStringList ids;
            for (const QString &n : a.mid(1)) {
                const auto *it = d->list_->item(n.toInt() - 1, 0);
                if (!it) return no(u("The list has no row ") + n, {"search list"});
                ids << it->data(Qt::UserRole).toString();
            }
            if (ids.isEmpty()) return no(u("Which rows of the list?"), {"search add N"});
            d->fetch(ids);
            return ok(state());
        }
        if (text.isEmpty()) return no(u("Search for what?"), {"search TEXT"});
        if (!online) return no(u("This sends \"%1\" to crystallography.net over the internet. Go online?").arg(text), {u("search ") + text + u(" --online")});
        if (!d || !d->isVisible()) d = w_->openSearch();
        d->searchFor(text);
        return ok(state());
    });
    add("close", "", "Closes the dialog that is open (help, about, search)", "close", [this](const QStringList &) {
        auto *d = qobject_cast<QDialog *>(QApplication::activeModalWidget());
        if (!d) return no(u("No dialog is open."));
        d->reject();
        return ok(state());
    });
    add("report", "", "The report of all open scans, as text", "report", [this](const QStringList &) { return w_->results_.isEmpty() ? no(u("No scans open"), {"open FILE"}) : ok({{"text", w_->report()}}); });
    add("series", "", "One row per open scan: amounts, cells, unexplained share, what is new against the first; tab-separated", "series", [this](const QStringList &) { return w_->results_.isEmpty() ? no(u("No scans open"), {"open FILE"}) : ok({{"text", xrd::seriesTable(w_->results_, false)}}); });
    add("save", "FILE.txt [--replace]", "Saves the report of all open scans", "save report.txt", [this](const QStringList &a) {
        if (w_->results_.isEmpty()) return no(u("No scans open"), {"open FILE"});
        QString f, why;
        bool replace = false;
        if (const QJsonObject e = target(a, u("save"), &f, &replace); !e.isEmpty()) return e;
        if (!place(f, replace, [this, &why](const QString &to) { return w_->saveReportTo(to, &why); }, &why))
            return why.endsWith('?') ? no(why, {u("save ") + f + u(" --replace")}) : no(u("Not saved: ") + why);
        w_->status_->setText(u("Report saved: ") + f);
        return ok({{"file", f}});
    });
    add("export", "FILE [--replace]", "Saves the table of the page as text with tabs", "export peaks.txt", [this](const QStringList &a) {
        const QJsonObject t = tableNow();
        if (!t["ok"].toBool()) return t;
        QString f, why;
        bool replace = false;
        if (const QJsonObject e = target(a, u("export"), &f, &replace); !e.isEmpty()) return e;
        const QByteArray data = t["text"].toString().toUtf8();
        const bool done = place(f, replace, [&data, &why](const QString &to) {
            QSaveFile out(to);
            if (out.open(QIODevice::WriteOnly) && out.write(data) == data.size() && out.commit()) return true;
            why = out.errorString();
            return false;
        }, &why);
        if (!done) return why.endsWith('?') ? no(why, {u("export ") + f + u(" --replace")}) : no(u("Not saved: ") + why);
        return ok({{"file", f}});
    });
    add("copy", "report|table", "To the clipboard: the report of all scans, or the table of the page", "copy report", [this](const QStringList &a) {
        if (a.value(0) != "report" && a.value(0) != "table") return no(u("Copy what?"), {"copy report", "copy table"});
        const QJsonObject t = tableNow();
        if (!t["ok"].toBool()) return t;
        if (a[0] == "report") w_->copy_->trigger(); else QApplication::clipboard()->setText(t["text"].toString());
        return ok();
    });
    add("zoom", "FROM TO [LOW HIGH] | reset", "The 2θ range in the plot (°), and the intensity range if given", "zoom 30 40", [this](const QStringList &a) {
        double v[4] = {0, 0, 0, 0};
        if (w_->scans_.isEmpty()) return no(u("No scans open"), {"open FILE"});
        if (a.value(0) == "reset") { w_->plot_->resetView(); return ok(); }
        bool good = a.size() == 2 || a.size() == 4;
        for (int i = 0; good && i < a.size(); ++i) good = number(a[i], &v[i]);
        if (!good || v[0] == v[1] || (a.size() == 4 && v[2] == v[3])) return no(u("From which to which 2θ (°)?"), {"zoom FROM TO", "zoom FROM TO LOW HIGH", "zoom reset"});
        w_->plot_->showX(std::min(v[0], v[1]), std::max(v[0], v[1]));
        if (a.size() == 4) w_->plot_->zoomTo(v[0], v[1], v[2], v[3]);
        return ok();
    });
    add("points", "on|off", "A marker at each measured point", "points on", [this](const QStringList &a) {
        if (a.value(0) != "on" && a.value(0) != "off") return no(u("On or off?"), {"on", "off"});
        for (QAction *x : w_->menuBar()->findChildren<QAction *>()) if (x->property("commands").toString() == "points" && x->isChecked() != (a[0] == "on")) x->trigger();
        return ok({{"points", a[0]}});
    });
    add("theme", "light|dark|system", "Appearance of the window", "theme light", [this](const QStringList &a) {
        for (QAction *x : w_->menuBar()->findChildren<QAction *>()) if (!a.isEmpty() && x->property("theme").toString() == a[0]) { x->trigger(); return ok({{"theme", a[0]}}); }
        return no(u("Which theme?"), {"light", "dark", "system"});
    });
    add("picture", "FILE.png [--replace]", "The window, or the dialog that is open, as a picture", "picture window.png", [this](const QStringList &a) {
        QString f, why;
        bool replace = false;
        if (const QJsonObject e = target(a, u("picture"), &f, &replace); !e.isEmpty()) return e;
        QWidget *shown = QApplication::activeModalWidget() ? QApplication::activeModalWidget() : w_;
        const QPixmap pic = shown->grab();
        if (!place(f, replace, [&pic](const QString &to) { return pic.save(to, "PNG"); }, &why))
            return why.endsWith('?') ? no(why, {u("picture ") + f + u(" --replace")}) : no(u("Not saved: ") + f);
        return ok({{"file", f}});
    });
    // the window closes without a question; here the work under way is asked about, as it would be lost
    add("quit", "[--anyway]", "Closes the program. While an analysis, refinement or search runs it asks first: --anyway closes all the same", "quit", [this](const QStringList &a) {
        if (running() && !a.contains(u("--anyway"))) return no(u("Work is under way and is lost when the program closes. Quit all the same?"), {"wait", "quit --anyway"});
        quitting_ = true, quitWhy_.clear();
        QTimer::singleShot(100, w_, [this] {
            quitting_ = false;
            if (QApplication::activeModalWidget() || busy()) { quitWhy_ = u("Not closed: a dialog was open."); return; }
            if (!w_->close()) { quitWhy_ = u("Not closed."); return; }
            QApplication::quit();
        });
        return ok({{"closing", true}});
    });
    bind();
    add("refine", "[tick N|NAME...]", "Page Phases: Rietveld refinement of the ticked phases of the scan shown (tick: rows of the table, from 1, or names, ticked as well); then wait and refinement", "refine tick 3", [this](const QStringList &a) {
        if (w_->busy_ || w_->rietBusy_) return no(u("An analysis or refinement runs."), {"wait"});
        if (w_->scan_->currentIndex() < 0 || w_->scan_->currentIndex() >= w_->results_.size()) return no(u("No scan analysed."), {"open", "example"});
        w_->modes_->setCurrentRow(0);
        if (a.value(0) == "tick") {
            for (const QString &x : a.mid(1)) {
                bool isN = false;
                const int n = x.toInt(&isN) - 1;
                for (int i = 0; i < w_->phases_->rowCount(); ++i)
                    if (auto *it = w_->phases_->item(i, 0); it && (isN ? i == n : it->text().contains(x, Qt::CaseInsensitive))) {
                        if (!(it->flags() & Qt::ItemIsUserCheckable)) return no(u("No crystal structure for ") + it->text() + u(": it cannot be refined."));
                        it->setCheckState(Qt::Checked);
                    }
            }
        } else if (!a.isEmpty()) return no(u("Tick what?"), {"refine tick 3"});
        w_->refine();
        if (!w_->rietBusy_) return ok({{"text", w_->rietText_->toPlainText()}});
        return ok({{"busy", true}, {"next", "wait"}});
    });
    add("tick", "on|off N|NAME...|all", "Page Phases: ticks (or unticks) phases in the table, the ones Refine refines; only phases with a crystal structure", "tick off 2", [this](const QStringList &a) {
        const int k = w_->scan_->currentIndex();
        if (k < 0 || k >= w_->results_.size()) return no(u("No scan analysed."), {"open FILE", "example"});
        if (w_->rietBusy_) return no(u("A refinement runs."), {"wait"});
        if ((a.value(0) != "on" && a.value(0) != "off") || a.size() < 2) return no(u("Tick on or off, which rows (from 1) or names?"), {"tick on 1", "tick off all"});
        auto *t = w_->phases_;
        QList<int> rows;
        for (const QString &x : a.mid(1)) {
            bool isN = false;
            const int n = x.toInt(&isN) - 1;
            bool hit = false;
            for (int i = 0; i < t->rowCount(); ++i)
                if (auto *it = t->item(i, 0); it && (x == "all" ? bool(it->flags() & Qt::ItemIsUserCheckable) : isN ? i == n : it->text().contains(x, Qt::CaseInsensitive))) {
                    if (x != "all" && !(it->flags() & Qt::ItemIsUserCheckable)) return no(u("No crystal structure for ") + it->text() + u(": it cannot be refined."));
                    rows << i, hit = true;
                }
            if (!hit && x != "all") {
                QStringList n;
                for (int i = 0; i < t->rowCount(); ++i) if (t->item(i, 0)) n << u("%1 (%2)").arg(i + 1).arg(t->item(i, 0)->text());
                return no(u("No phase ") + x + u(" in the table."), n);
            }
        }
        w_->modes_->setCurrentRow(0), w_->rietTabs_->setCurrentIndex(0);
        for (int i : rows) t->item(i, 0)->setCheckState(a[0] == "on" ? Qt::Checked : Qt::Unchecked);
        QJsonArray ticked;
        for (int i = 0; i < t->rowCount(); ++i) if (auto *it = t->item(i, 0); it && it->checkState() == Qt::Checked) ticked << it->text();
        return ok({{"ticked", ticked}});
    });
    add("refinement", "[found|result|details]", "The last Rietveld result: in words as shown, and the numbers (amounts, cells, Rwp, GOF, warnings); "
        "found, result or details shows that tab of page Phases", "refinement details", [this](const QStringList &a) {
        if (!a.isEmpty()) {
            const int tab = QStringList{"found", "result", "details"}.indexOf(a[0].toLower());
            if (tab < 0) return no(u("Which tab?"), {"refinement found", "refinement result", "refinement details"});
            if (tab > 0 && !w_->rietTabs_->isTabEnabled(tab)) return no(u("No refinement yet."), {"refine"});
            w_->modes_->setCurrentRow(0), w_->rietTabs_->setCurrentIndex(tab);
        }
        if (w_->rietScan_ < 0) return a.isEmpty() ? no(u("No refinement yet."), {"refine"}) : ok(state());
        return ok({{"text", w_->rietText_->toPlainText()}, {"details", w_->rietDetails_->toPlainText()},
                   {"numbers", QJsonDocument::fromJson(xrd::rietveldJson(w_->riet_).toUtf8()).object()}});
    });
    connect(w_, &MainWindow::analysed, this, &Remote::answerWaiting);
    connect(w_, &MainWindow::refined, this, &Remote::answerWaiting);
}

bool Remote::running() const {
    const auto *d = w_->findChild<CodDialog *>();
    return pending_ || w_->busy_ || w_->rietBusy_ || (d && d->reply_);
}
// a few scans: done at once. Many: the answer comes first, then the work
QJsonObject Remote::work(std::function<void()> f, bool opening) {
    if (!opening && w_->scans_.size() <= 3) { f(); return ok(state()); }
    pending_ = true;
    QTimer::singleShot(0, this, [this, f] { f(); pending_ = false; answerWaiting(); });
    return ok({{"busy", true}, {"next", "wait"}});
}

QJsonArray Remote::references() const {
    QJsonArray l;
    for (int i = 0; i < w_->refList_->count(); ++i) {
        const auto *it = w_->refList_->item(i);
        const QString file = it->data(Qt::UserRole + 1).toString();
        l << QJsonObject{{"number", i + 1}, {"name", it->text()}, {"source", it->toolTip()}, {"compared", it->checkState() == Qt::Checked}, {"file", file.isEmpty() ? u("built in") : file}};
    }
    return l;
}
QJsonObject Remote::state() const {
    QJsonObject o{{"busy", running()}, {"page", w_->modes_->currentItem()->text()}, {"message", w_->status_->text()}};
    if (quitting_) o["closing"] = true;
    if (!quitWhy_.isEmpty()) o["quit"] = quitWhy_;
    if (w_->rietBusy_) o["refining"] = true;
    if (w_->busy_) { o["analysing_scan"] = w_->busyAt_, o["scans_open"] = w_->scans_.size(); return o; }
    QJsonArray s;
    for (int i = 0; i < w_->results_.size(); ++i) s << QJsonObject{{"number", i + 1}, {"name", w_->scans_[i].name}, {"file", w_->paths_.value(i)}, {"result", w_->results_[i].answer()}};
    o["scans"] = s;
    if (const int k = w_->scan_->currentIndex(); k >= 0) {
        o["scan_shown"] = k + 1;
        if (k < w_->results_.size() && w_->results_[k].named) o["amounts"] = xrd::amountsObject(w_->results_[k]);
    }
    o["instrument_peak_width_deg_2theta"] = w_->instUsed_ > 0 ? QJsonValue(w_->instUsed_) : QJsonValue(u("not entered"));
    int used = 0;
    for (int i = 0; i < w_->refList_->count(); ++i) used += w_->refList_->item(i)->checkState() == Qt::Checked;
    o["references_compared"] = used, o["references_listed"] = w_->refList_->count();
    QJsonArray bad;
    for (auto i = w_->notOpened_.cbegin(); i != w_->notOpened_.cend(); ++i) bad << QJsonObject{{"reason", i.key()}, {"files", list(*i)}};
    if (!bad.isEmpty()) o["not_opened"] = bad;
    if (const QWidget *d = QApplication::activeModalWidget()) o["dialog"] = d->windowTitle();
    if (const auto *d = w_->findChild<CodDialog *>(); d && d->isVisible()) {
        QJsonArray rows;
        for (int i = 0; i < d->list_->rowCount(); ++i) {
            QJsonObject r{{"number", i + 1}, {"cod_id", d->list_->item(i, 0)->data(Qt::UserRole).toString()}};
            for (int j = 0; j < d->list_->columnCount(); ++j) r[d->list_->horizontalHeaderItem(j)->text()] = d->list_->item(i, j)->text();
            rows << r;
        }
        o["search"] = QJsonObject{{"message", d->status_->text()}, {"found", rows}};
    }
    return o;
}
QJsonObject Remote::answersNow() const {
    const int k = w_->scan_->currentIndex();
    if (k < 0 || k >= w_->results_.size()) return no(u("No scans open"), {"open FILE"});
    const xrd::Result &r = w_->results_[k];
    QStringList present, possible;
    for (const auto &m : r.matches) if (m.twinOf.isEmpty()) { if (m.verdict == xrd::Match::Present) present << m.cell.name; else if (m.verdict == xrd::Match::Possible) possible << m.cell.name; }
    QJsonArray f;
    for (const auto &x : r.findings) f << QJsonObject{{"level", x.level == xrd::Finding::Stop ? "stop" : x.level == xrd::Finding::Warning ? "warning" : "note"}, {"about", x.place()}, {"text", x.what}, {"what_to_do", x.todo}, {"changes_the_answer", !x.detail}};
    return ok({{"scan", r.pt.scan.name}, {"result", r.answer()}, {"phases_present", list(present)}, {"phases_possible", list(possible)}, {"findings", f}, {"summary", w_->summary_->toPlainText()}});
}
QJsonObject Remote::tableNow() const {
    if (w_->results_.isEmpty()) return no(u("No scans open"), {"open FILE"});
    const auto *t = w_->stack_->currentIndex() == 0 ? w_->phases_ : qobject_cast<QTableWidget *>(w_->stack_->currentWidget());
    QJsonArray rows;
    QJsonObject meaning;
    QStringList head;
    for (int j = 0; j < t->columnCount(); ++j) head << t->horizontalHeaderItem(j)->text().replace('\n', ' '), meaning[head.last()] = t->horizontalHeaderItem(j)->toolTip();
    QString text = head.join('\t') + '\n';
    for (int i = 0; i < t->rowCount(); ++i) {
        QStringList c;
        for (int j = 0; j < t->columnCount(); ++j) c << (t->item(i, j) ? t->item(i, j)->text().replace('\n', u(", ")) : QString());
        rows << list(c), text += c.join('\t') + '\n';
    }
    QJsonObject o{{"page", w_->modes_->currentItem()->text()}, {"columns", list(head)}, {"meaning", meaning}, {"rows", rows}, {"text", text}};
    if (w_->modes_->currentRow() != 4) o["scan"] = w_->scans_.value(w_->scan_->currentIndex()).name;
    return ok(o);
}

bool Remote::eventFilter(QObject *o, QEvent *e) {
    if (e->type() == QEvent::Show && o->isWidgetType()) {
        auto *d = static_cast<QWidget *>(o);
        if (d->isWindow() && d->isModal()) modal_ << qMakePair(QPointer<QWidget>(d), QThread::currentThread()->loopLevel());
    }
    return false;
}

bool Remote::busy() {
    // a modal dialog counts while it is shown, and after that while its event loop runs (exec has not returned)
    const int now = QThread::currentThread()->loopLevel();
    modal_.erase(std::remove_if(modal_.begin(), modal_.end(), [now](const auto &m) { return (!m.first || m.first->isHidden()) && now <= m.second; }), modal_.end());
    return !modal_.isEmpty();
}

QJsonObject Remote::handle(const QJsonObject &q) {
    const QString n = q["cmd"].toString().toLower();
    QStringList a, names;
    for (const auto &v : q["args"].toArray()) a << v.toVariant().toString();
    if (quitting_ && n != "state" && n != "help") return no(u("closing"));
    if (running() && !QStringList{"state", "help", "close", "wait", "quit"}.contains(n)) return no(u("Work is under way."), {"wait"});
    if ((pending_ || w_->busy_) && (n == "close" || (n == "help" && !a.isEmpty()))) return no(u("Work is under way."), {"wait"});
    const bool dialogToo = QStringList{"state", "help", "picture", "close", "search", "wait"}.contains(n);
    if (QApplication::activeModalWidget() && !dialogToo) return no(u("A dialog is open. Close it first."), {"close"});
    // a dialog closed, but the window action that showed it has not returned yet
    if (!dialogToo && busy()) return no(u("busy"), {"state"});
    if (depth_ > 0 && n != "state" && n != "help") return no(u("Another command is carried out. Try again."));
    for (const Command &c : commands_) {
        names << c.name;
        if (c.name != n) continue;
        const QString before = cwd_;
        cwd_ = q["cwd"].toString();
        const QPointer<Remote> self(this);
        ++depth_;
        QJsonObject o = c.run(a);
        if (self) --depth_, cwd_ = before;
        return o;
    }
    return no(n.isEmpty() ? u("Which command?") : u("No command ") + n, names);
}

static constexpr qint64 kLongest = 1 << 20;   // bytes of one command
static constexpr int kClients = 8;            // connections at once
static constexpr int kWaitMs = 10000;         // for a whole command: else the connection is dropped
static void send(QLocalSocket *s, const QJsonObject &o) { s->write(QJsonDocument(o).toJson(QJsonDocument::Compact) + '\n'), s->flush(); }

Remote::~Remote() {
    if (server_) server_->close();   // the socket goes before the lock is let go
}

bool Remote::listen(QString *why) {
    if (server_ && server_->isListening()) return true;
    const QString another = u("Commands (librexrd-cli --remote) go to the window opened first");
    const auto refuse = [&](const QString &e) {
        *why = e;
        lock_.reset();
        return false;
    };
    QString err;
    const QString name = xrdSocketName(&err, true);
    if (name.isEmpty()) return refuse(u("No commands from outside: ") + err);
    // one window per user: the lock first, before anything at the socket is touched. It is held as long as the window
    // lives, so a busy window is not taken for a crashed one
    if (!lock_) {
        auto lock = std::make_unique<QLockFile>(remoteLockPath(name));
        lock->setStaleLockTime(0);   // stale only when its program is gone
        if (!lock->tryLock(0))
            return refuse(lock->error() == QLockFile::LockFailedError ? another : u("No commands from outside: cannot lock ") + remoteLockPath(name));
        lock_ = std::move(lock);
    }
#ifdef Q_OS_UNIX
    // something at the socket's place while we hold the lock: removed only when it is our own socket and nobody answers
    // (left by a crash); a live one or anything else stays, and we refuse
    {
        const QByteArray at = QFile::encodeName(name);
        struct stat st;
        if (::lstat(at.constData(), &st) == 0) {
            if (!S_ISSOCK(st.st_mode) || st.st_uid != ::getuid()) return refuse(u("No commands from outside: %1 is in the way").arg(name));
            QLocalSocket other;
            other.connectToServer(name);
            if (other.waitForConnected(1000)) return refuse(another);
            if (other.error() != QLocalSocket::ConnectionRefusedError) return refuse(u("No commands from outside: %1: %2").arg(name, other.errorString()));
            QLocalServer::removeServer(name);
        }
    }
#else
    // whoever answers at the name already keeps it: Windows lets a second listener share a pipe name, so this is the check there
    {
        QLocalSocket other;
        other.connectToServer(name);
        if (other.waitForConnected(300)) return refuse(another);
        if (other.error() != QLocalSocket::ServerNotFoundError) return refuse(u("No commands from outside: %1: %2").arg(name, other.errorString()));
    }
#endif
    if (!server_) {
        server_ = new QLocalServer(this);
        connect(server_, &QLocalServer::newConnection, this, [this] {
            while (QLocalSocket *s = server_->nextPendingConnection()) {
                connect(s, &QLocalSocket::disconnected, s, &QObject::deleteLater);
                if (clients_ >= kClients) {
                    send(s, no(u("Too many connections at once. Try again.")));
                    s->disconnectFromServer();
                    continue;
                }
                ++clients_;
                s->setProperty("counted", true);
                const auto gone = [this, s] { if (s->property("counted").toBool()) s->setProperty("counted", false), --clients_; };
                connect(s, &QLocalSocket::disconnected, this, gone);
                connect(s, &QObject::destroyed, this, [this](QObject *x) { if (x->property("counted").toBool()) --clients_; });
                s->setReadBufferSize(kLongest);
                auto *wait = new QTimer(s);   // a command not complete in time: the connection goes
                wait->setObjectName(u("wait"));
                wait->setSingleShot(true);
                connect(wait, &QTimer::timeout, s, [s] { s->abort(); });
                wait->start(kWaitMs);
                connect(s, &QLocalSocket::readyRead, this, [this, s] { read(s); });
                read(s);
            }
        });
    }
#ifdef Q_OS_WIN
    server_->setSocketOptions(QLocalServer::UserAccessOption);   // the pipe: this user only
#else
    // the socket's folder is this user's alone (remotename.h); no options: Qt would put a new socket over an old one
    server_->setSocketOptions(QLocalServer::NoOptions);
#endif
    if (!server_->listen(name)) return refuse(u("No commands from outside: ") + server_->errorString());
    return true;
}

void Remote::read(QLocalSocket *s) {
    const QPointer<QLocalSocket> there = s;
    // too long: said once, the rest is read and dropped. Hanging up while the sender still writes loses the answer on macOS
    if (s->property("dropped").toBool()) { s->readAll(); return; }
    if (s->bytesAvailable() >= kLongest && !s->canReadLine()) { s->setProperty("dropped", true), s->readAll(), send(s, no(u("The command is too long."))); return; }
    auto *timer = s->findChild<QTimer *>(u("wait"));
    if (timer) timer->stop();   // not while a command is carried out
    bool waits = false;         // a wait is answered later: the connection stays as long as that
    while (there && s->canReadLine()) {
        QJsonParseError e;
        const auto d = QJsonDocument::fromJson(s->readLine(), &e);
        if (!d.isObject()) { send(s, no(u("No JSON object: ") + e.errorString())); continue; }
        const QJsonObject q = d.object();
        const auto a = q["args"].toArray();
        if (q["cmd"].toString().toLower() == "wait" && !quitting_) {
            double t = 600;
            if (!a.isEmpty() && (!number(a.at(0).toVariant().toString(), &t) || t < 0 || t > 86400)) { send(s, no(u("How many seconds?"), {"wait 600"})); continue; }
            if (running()) {
                waiting_ << Waiting{s, QDateTime::currentMSecsSinceEpoch() + qint64(t * 1000)};
                QTimer::singleShot(int(t * 1000) + 5, this, &Remote::answerWaiting);
                if (auto *c = w_->findChild<CodDialog *>()) connect(c, &CodDialog::idle, this, &Remote::answerWaiting, Qt::ConnectionType(Qt::QueuedConnection | Qt::UniqueConnection));
                waits = true;
                continue;
            }
        }
        const QJsonObject o = handle(q);
        if (there) send(s, o);
    }
    if (there && timer && !waits) timer->start(kWaitMs);   // the next command, or the rest of this one, in time
}
void Remote::answerWaiting() {
    const auto all = std::exchange(waiting_, {});
    const bool busy = running();
    for (const Waiting &x : all) {
        if (!x.socket) continue;
        const auto again = [&x] { if (auto *t = x.socket->findChild<QTimer *>(u("wait"))) t->start(kWaitMs); };   // answered: the connection's clock again
        if (!busy) send(x.socket, ok(state())), again();
        else if (QDateTime::currentMSecsSinceEpoch() < x.until) waiting_ << x;
        else { QJsonObject o = state(); o["ok"] = false, o["error"] = u("The work is still under way."), o["choices"] = list({"wait"}); send(x.socket, o), again(); }
    }
}

void Remote::bind() {
    MainWindow &w = *w_;
    name(w.modes_, "page"), name(w.refList_, "references"), name(w.addRef_, "references|search"), name(w.removeRef_, "references"), name(w.inst_, "width");
    name(w.scanTabs_, "scan"), name(w.scan_, "scan"), name(w.plot_, "zoom|peak"), name(w.open_, "open"), name(w.clear_, "clear"), name(w.again_, "analyse");
    name(w.summary_, "answers|details"), name(w.phases_, "table|tick"), name(w.peaks_, "table|peak"), name(w.cells_, "table"), name(w.layers_, "table"), name(w.compare_, "table|scan");
    name(w.refine_, "refine"), name(w.rietTabs_, "refinement"), name(w.rietTabs_->tabBar(), "refinement"), name(w.rietText_, "refinement"), name(w.rietDetails_, "refinement");
    const QMap<QString, const char *> menu{{u("Open scans…"), "open"}, {u("Table of all scans…"), "series"}, {u("Open folder…"), "open"}, {u("Add scans to compare…"), "add"}, {u("Add references…"), "references"}, {u("Save report…"), "save"}, {"Copy result", "copy"}, {"Quit", "quit"},
        {"Instructions", "help"}, {"Methods and references", "help"}, {"Open example scan", "example"}, {"About LibreXRD", "help"}, {u("Search the open database (COD)…"), "search"}, {u("From files…"), "references"}};
    for (QAction *a : w.menuBar()->findChildren<QAction *>() + w.addRef_->menu()->actions() + w.findChildren<QAction *>()) if (menu.contains(a->text())) name(a, menu[a->text()]);
}
QStringList Remote::uncovered() const {
    QStringList out, names;
    for (const Command &c : commands_) names << c.name;
    const auto look = [&](const QObject *o, const QString &what) {
        const QStringList mine = o->property("commands").toString().split('|', Qt::SkipEmptyParts);
        if (mine.isEmpty()) out << what + u(" has no command");
        for (const QString &m : mine) if (!names.contains(m)) out << what + u(": no command ") + m;
    };
    const std::function<void(const QList<QAction *> &)> menu = [&](const QList<QAction *> &l) {
        for (const QAction *a : l) if (a->menu()) menu(a->menu()->actions()); else if (!a->isSeparator()) look(a, u("Menu ") + a->text());
    };
    menu(w_->menuBar()->actions());
    menu(w_->addRef_->menu()->actions());
    QList<QWidget *> all = w_->centralWidget()->findChildren<QWidget *>();
    for (const QDialog *d : w_->findChildren<QDialog *>()) all += d->findChildren<QWidget *>();   // the dialogs that are open
    for (const QWidget *x : all) {
        const bool button = qobject_cast<const QAbstractButton *>(x), text = qobject_cast<const QTextBrowser *>(x);
        const bool other = qobject_cast<const QComboBox *>(x) || qobject_cast<const QLineEdit *>(x) || qobject_cast<const QAbstractSpinBox *>(x) || qobject_cast<const QTabBar *>(x) || qobject_cast<const QAbstractItemView *>(x) || qobject_cast<const Plot *>(x);
        if (!button && !text && !other) continue;
        bool inner = x->objectName().startsWith("qt_");   // the parts Qt makes of a box, a row of tabs or a table
        for (const QObject *p = x->parent(); p; p = p->parent()) inner = inner || qobject_cast<const QHeaderView *>(x) || qobject_cast<const QComboBox *>(p) || (button && (qobject_cast<const QTabBar *>(p) || (qobject_cast<const QTableView *>(p) && x->parent() == p)));
        if (!inner) look(x, QString::fromLatin1(x->metaObject()->className()) + ' ' + (button ? static_cast<const QAbstractButton *>(x)->text() : x->objectName() + x->toolTip()));
    }
    return out;
}
