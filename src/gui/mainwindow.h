#pragma once
#include <QTabWidget>
#include "core/report.h"
#include "core/rietveld.h"

#include <QMainWindow>

class Plot;
class QComboBox;
class QDoubleSpinBox;
class QLabel;
class QListWidget;
class QPushButton;
class QStackedWidget;
class QTableWidget;
class QTextBrowser;
class CodDialog;
class QTabBar;
class QAction;

class MainWindow : public QMainWindow {
    Q_OBJECT
public:
    MainWindow();
    void openFiles(const QStringList &paths, bool add = false);   // replaces what is open unless add (Add scans to compare)
    void openExample();

signals:
    void analysed();   // an analysis is done
    void refined();    // a Rietveld refinement is done

protected:
    void dragEnterEvent(QDragEnterEvent *e) override;
    void dropEvent(QDropEvent *e) override;
    void changeEvent(QEvent *e) override;   // a new theme: rebuild the plot and tables in its colours

private:
    friend class Remote;   // drives the window from outside (src/gui/remote.h)
    QTabBar *scanTabs_ = nullptr;
    QString plotted_;   // the scan on the plot (its zoom is kept while it stays)
    int selectAfter_ = -1;   // the scan to show after opening (the first new one)
    void analyse();        // every open scan against the references in use
    void clearAll();
    void showScan(int k);
    void fillSummary(int k);   // the right-hand Summary: the refined amounts once refined, else the peak-area ones
    void showMode();
    void fillPhases(const xrd::Result &r);
    void refine();           // Rietveld refinement of the ticked phases of the scan shown, off the GUI thread
    void showRefinement();   // its result in words under the table, the fit and the difference in the plot
    void fillPeaks(const xrd::Result &r);
    void fillCells(const xrd::Result &r);
    void fillLayers(const xrd::Result &r);
    void fillCompare();
    void plotScan(const xrd::Result &r);
    void addReferences(const QStringList &paths);
    void loadReferences();   // the user's references from the settings
    void refreshRefList();
    QVector<xrd::Phase> referencesInUse() const;
    void saveReport();
    bool saveReportTo(const QString &file, QString *why);
    QString report() const;    // of all open scans, with what holds for all of them
    void useReferences(const QList<int> &rows, bool on);   // ticks in the list, then one analysis
    CodDialog *openSearch();   // the search window; what it fetched becomes a reference when it closes
    void about();
    void help(bool methods);
    QTextBrowser *helpText_ = nullptr;
    bool busy_ = false;        // an analysis runs
    int busyAt_ = 0;           // the scan it is at (from 1)

    QListWidget *modes_ = nullptr, *refList_ = nullptr;
    QStackedWidget *stack_ = nullptr;
    Plot *plot_ = nullptr;
    QTableWidget *phases_ = nullptr, *peaks_ = nullptr, *cells_ = nullptr, *layers_ = nullptr, *compare_ = nullptr;
    QTextBrowser *findings_ = nullptr, *summary_ = nullptr;
    QPushButton *refine_ = nullptr;
    QTabWidget *rietTabs_ = nullptr;   // page Phases: Phases found | Refinement | Refinement details
    QTextBrowser *rietText_ = nullptr, *rietDetails_ = nullptr;
    xrd::Rietveld riet_;
    int rietScan_ = -1;      // the scan riet_ belongs to (-1: none)
    bool rietBusy_ = false;
    quint64 rietGen_ = 0;      // counts analyses, opens and clears: a refinement started under another one is dropped
    void dropRefinement();
    QComboBox *scan_ = nullptr;
    QPushButton *open_ = nullptr, *clear_ = nullptr, *again_ = nullptr, *addRef_ = nullptr, *removeRef_ = nullptr;
    QDoubleSpinBox *inst_ = nullptr;
    QComboBox *mono_ = nullptr;   // monochromator in the amounts: as the file says, fitted, none
    QLabel *verdict_ = nullptr, *status_ = nullptr;
    QAction *save_ = nullptr, *copy_ = nullptr;

    QStringList paths_;
    QVector<xrd::Scan> scans_;
    QVector<xrd::Result> results_;
    QVector<xrd::Phase> library_, own_;   // built-in, and the user's (files in refPaths_)
    QStringList refPaths_;                // canonical paths
    QStringList ownFile_;                 // the file each of own_ came from
    QString refKey(const xrd::Phase &p, const QString &file) const;
    bool notesOpen_ = false;   // Summary: the notes that change no answer are listed
    QSet<QString> off_;                   // references switched off (by source)
    QMap<QString, QStringList> notOpened_;   // reason -> files, of the last opening
    bool allNotOpened_ = false;              // all of them named
    QString refNote_;                     // references that could not be read (kept in the status line)
    double instUsed_ = 0;                 // the instrument width the results were computed with
    bool refreshPending_ = false;
};
