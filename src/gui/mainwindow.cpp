#include "gui/mainwindow.h"

#include "gui/coddialog.h"
#include "app/plot.h"
#include "app/theme.h"
#include "core/demo.h"
#include "core/scattering.h"

#include <QScreen>
#include <QApplication>
#include <QCheckBox>
#include <QClipboard>
#include <QComboBox>
#include <QDialog>
#include <QDialogButtonBox>
#include <QDirIterator>
#include <QRegularExpression>
#include <QScrollBar>
#include <QTabBar>
#include <QDoubleSpinBox>
#include <QDragEnterEvent>
#include <QFileDialog>
#include <QFileInfo>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QLocale>
#include <QListWidget>
#include <QMenu>
#include <QMenuBar>
#include <QMessageBox>
#include <QMimeData>
#include <QPushButton>
#include <QThread>
#include <memory>
#include <QSaveFile>
#include <QSettings>
#include <QSplitter>
#include <QStackedWidget>
#include <QStatusBar>
#include <QTableWidget>
#include <QTextBrowser>
#include <QTextStream>
#include <QTimer>
#include <QVBoxLayout>

namespace {
QLabel *section(const QString &t, QWidget *p) {
    auto *l = new QLabel(t.toUpper(), p);
    l->setProperty("role", "section");
    return l;
}
QString f(double v, int d) { return std::isfinite(v) ? QString::asprintf("%.*f", d, v) : QStringLiteral("–"); }
QString withErr(double v, double e, int d) {   // 10.3223(30)
    if (!std::isfinite(v)) return QStringLiteral("–");
    if (!(e > 0) || !std::isfinite(e)) return f(v, d);
    return f(v, d) + QStringLiteral("(%1)").arg(std::max(1LL, std::llround(e * std::pow(10, d))));
}
QString readable(QString s) {   // the Summary's colours are for the dark panel: darker ones on the light theme's white
    if (Theme::current().name == QLatin1String("light"))
        for (const auto &[dark, light] : {std::pair{"#e5534b", "#c0261f"}, {"#d4a72c", "#8a5a00"}, {"#3fb950", "#1f7a4f"}, {"#4493f8", "#1f64d6"}, {"#8b949e", "#5d6670"}})
            s.replace(QLatin1String(dark), QLatin1String(light));
    return s;
}
QString levelColour(xrd::Finding::Level l) {
    return l == xrd::Finding::Stop ? QStringLiteral("#e5534b") : l == xrd::Finding::Warning ? QStringLiteral("#d4a72c") : QStringLiteral("#8b949e");
}
QString levelWord(xrd::Finding::Level l) {
    return l == xrd::Finding::Stop ? QStringLiteral("Stop") : l == xrd::Finding::Warning ? QStringLiteral("Warning") : QStringLiteral("Note");
}
QString html(const QVector<xrd::Finding> &fs, bool all, const QString &extra = {}) {   // what changes the answer; the other notes (and extra) on request
    QString h;
    const int more = int(std::count_if(fs.cbegin(), fs.cend(), [](const xrd::Finding &x) { return x.detail; })) + (extra.isEmpty() ? 0 : 1);
    for (const auto &x : fs)
        if (!x.detail)
        h += QStringLiteral("<p style='margin:0 0 6px 0'><b style='color:%1'>%2</b> <b>%3:</b> %4<br><span style='color:#4493f8'>What to do:</span> %5</p>")
                 .arg(levelColour(x.level), levelWord(x.level), x.place().toHtmlEscaped(), x.what.toHtmlEscaped(), x.todo.toHtmlEscaped());
    if (more) h += QStringLiteral("<p style='margin:4px 0 6px 0'><a style='color:#4493f8' href='notes'>%1</a></p>")
                       .arg(all ? QStringLiteral("Hide the details") : QStringLiteral("Details (%1)").arg(more));
    if (all) h += extra;
    for (const auto &x : fs)
        if (x.detail && all)
        h += QStringLiteral("<p style='margin:0 0 6px 0'><b style='color:%1'>%2</b> <b>%3:</b> %4<br><span style='color:#4493f8'>What to do:</span> %5</p>")
                 .arg(levelColour(x.level), levelWord(x.level), x.place().toHtmlEscaped(), x.what.toHtmlEscaped(), x.todo.toHtmlEscaped());
    return h;
}
bool numeric(const QString &v) {   // "12", "-0.3", "≥ 59", "< 0.01 %", "12 of 51", "290.49(87)", "–"
    static const QRegularExpression re(QStringLiteral("^\\s*([≥≤<>~+−-]\\s*)?[0-9.]|^\\s*[–—-]\\s*$"));
    return re.match(v).hasMatch();
}
void setRow(QTableWidget *t, int r, const QStringList &v, const QColor &c = QColor()) {
    for (int j = 0; j < v.size(); ++j) {
        auto *it = new QTableWidgetItem(v[j]);
        it->setToolTip(v[j]);
        if (j && numeric(v[j])) it->setTextAlignment(Qt::AlignRight | Qt::AlignVCenter);
        else it->setTextAlignment(Qt::AlignLeft | Qt::AlignVCenter);
        if (r == 0 && t->horizontalHeaderItem(j)) t->horizontalHeaderItem(j)->setTextAlignment(it->textAlignment());
        if (c.isValid()) it->setForeground(c);
        t->setItem(r, j, it);
    }
}
class WholeRows : public QWidget {   // holds the tables at a height that ends on a row: no row is cut
public:
    WholeRows(QStackedWidget *s, QWidget *p) : QWidget(p), s_(s) { s->setParent(this); }
    QSize minimumSizeHint() const override { return s_->minimumSizeHint(); }
    QSize sizeHint() const override { return s_->sizeHint(); }

protected:
    void resizeEvent(QResizeEvent *) override { fit(); }
    void showEvent(QShowEvent *) override { fit(); }

private:
    void fit() {
        int h = height();
        if (auto *page = s_->currentWidget(); page && !qobject_cast<QTableWidget *>(page) && page->findChild<QTabWidget *>())   // a page with tabs: room for the names all the same
            if (auto *t = page->findChild<QTableWidget *>(); t && t->property("narrowHides").isValid()) t->setColumnHidden(t->property("narrowHides").toInt(), width() < 900);
        QWidget *page = s_->currentWidget();
        auto *t = qobject_cast<QTableWidget *>(page);
        int above = 0;   // a line over the table (the sizes' basis): whole rows below it
        if (!t && page && !page->findChild<QTabWidget *>())
            if ((t = page->findChild<QTableWidget *>()))
                if (auto *l = page->findChild<QLabel *>()) above = l->sizeHint().height() + (page->layout() ? page->layout()->spacing() : 0);
        if (t) {
            const int top = above + std::max(t->horizontalHeader()->height(), t->horizontalHeader()->sizeHint().height()) + 2 * t->frameWidth();
            if (t->property("narrowHides").isValid()) t->setColumnHidden(t->property("narrowHides").toInt(), width() < 900);   // room for the names
            const int row = t->verticalHeader()->defaultSectionSize();
            if (row > 0 && h > top + row) h = top + (h - top) / row * row;
        }
        s_->setGeometry(0, 0, width(), h);
    }
    QStackedWidget *s_;
};
QTableWidget *table(const QStringList &head, QWidget *p) {
    auto *t = new QTableWidget(0, head.size(), p);
    QStringList two = head;   // long titles on two lines, the unit under the name
    for (QString &h : two)
        if (const int at = h.size() > 11 ? int(h.lastIndexOf(QLatin1String(" ("))) : -1; at > 0) h[at] = QLatin1Char('\n');
        else if (h.size() > 9 && h.contains(QLatin1Char(' '))) h[h.lastIndexOf(QLatin1Char(' '))] = QLatin1Char('\n');
    t->setHorizontalHeaderLabels(two);
    for (int j = 0; j < head.size(); ++j)   // titles line up with their cells: text left, numbers right
        t->horizontalHeaderItem(j)->setTextAlignment((j ? Qt::AlignRight : Qt::AlignLeft) | Qt::AlignVCenter);
    t->verticalHeader()->hide();
    t->horizontalHeader()->setSectionResizeMode(0, QHeaderView::Stretch);
    for (int j = 1; j < head.size(); ++j) t->horizontalHeader()->setSectionResizeMode(j, QHeaderView::ResizeToContents);
    t->setEditTriggers(QAbstractItemView::NoEditTriggers);
    t->setSelectionBehavior(QAbstractItemView::SelectRows);
    return t;
}
QString amountsHtml(const xrd::Amounts &q) {   // how much of each phase and element: verdict, numbers, what they rest on
    if (q.phases.isEmpty()) return {};
    const bool good = q.verdict == xrd::Amounts::Report;
    QString h = QStringLiteral("<p style='margin:0 0 4px 0'><b style='color:%1'>%2</b>").arg(good ? QStringLiteral("#3fb950") : q.shown() ? QStringLiteral("#d4a72c") : QStringLiteral("#e5534b"),
                                                                                               q.shown() ? QStringLiteral("Amounts: ") + q.verdictText() : q.verdictText());
    if (!q.reasons.isEmpty())
        h += QStringLiteral(" <b>·</b> %1<br><span style='color:#4493f8'>What to do:</span> %2").arg(q.reasons.first().what.toHtmlEscaped(), q.reasons.first().todo.toHtmlEscaped());
    h += QStringLiteral("</p>");
    if (!q.shown()) return h;
    const auto cell = [](const QString &name, const QString &wt, const QString &mol) {
        return QStringLiteral("<tr><td>%1</td><td align='right' style='padding-left:8px; white-space:nowrap'><b>%2</b></td><td align='right' style='padding-left:8px; white-space:nowrap'>%3</td></tr>").arg(name.toHtmlEscaped(), wt, mol);
    };
    h += QStringLiteral("<table width='100%' cellspacing='0' cellpadding='1'><tr><td><b>Phases present</b></td><td align='right'>wt%</td><td align='right'>mol%</td></tr>");
    for (const auto &a : q.phases) h += cell(a.orElse.isEmpty() ? a.name : a.name + QStringLiteral(" or ") + a.orElse.join(QStringLiteral(" or ")), xrd::Amounts::number(a.wt, a.sWt) + a.mark(), xrd::Amounts::number(a.mol, a.sMol));
    h += QStringLiteral("</table>");
    QStringList e;
    for (const auto &a : q.elements) e << QStringLiteral("<span style='white-space:nowrap'>%1&nbsp;<b>%2</b></span>").arg(a.element, xrd::Amounts::number(a.at, a.sAt).replace(QLatin1Char(' '), QStringLiteral("&nbsp;")));
    h += QStringLiteral("<p style='margin:4px 0 4px 0'><b>Elements (at.%)</b><br>%1</p><p style='margin:0 0 6px 0'>%2</p>").arg(e.join(QStringLiteral(" · ")), q.statement());
    return h;
}
// mol% of the refined phases (formula units of the structure files; without a formula, the unit from the atom list: the
// cell content divided by the gcd of its atom counts). All NaN when a phase with an amount has no formula unit: a percentage
// of the others alone would be wrong for them too, and one cell as the unit would mix cells with formula units.
QVector<double> rietMol(const xrd::Rietveld &R) {
    QVector<double> mol(R.phases.size(), NAN);
    double msum = 0;
    for (int i = 0; i < R.phases.size(); ++i) {
        double fm = 0;
        const auto at = xrd::formulaAtoms(R.phases[i].formula);
        for (auto it = at.begin(); it != at.end(); ++it) fm += xrd::dispersion(it.key(), 1.540598).mass * it.value();
        if (!(fm > 0)) fm = R.phases[i].unitMass;
        if (!std::isfinite(R.phases[i].wt)) return QVector<double>(R.phases.size(), NAN);
        if (!(fm > 0)) { if (R.phases[i].wt > 0) return QVector<double>(R.phases.size(), NAN); continue; }
        mol[i] = R.phases[i].wt / fm, msum += mol[i];
    }
    for (double &m : mol) m = msum > 0 && std::isfinite(m) ? 100 * m / msum : NAN;
    return mol;
}
QString rietAmountsHtml(const xrd::Rietveld &R) {   // the Summary after a refinement: the refined amounts, the realistic ±
    const bool good = R.converged && R.gof < 2.5 && R.warnings.isEmpty();
    QString h = QStringLiteral("<p style='margin:0 0 4px 0'><b style='color:%1'>Amounts: Rietveld refinement</b>%2</p>")
                    .arg(good ? QStringLiteral("#3fb950") : QStringLiteral("#d4a72c"),
                         good ? QString() : QStringLiteral(" <b>·</b> read the remarks under Refinement"));
    const QVector<double> mol = rietMol(R);
    h += QStringLiteral("<table width='100%' cellspacing='0' cellpadding='1'><tr><td><b>Phases refined</b></td><td align='right'>wt%</td><td align='right'>mol%</td></tr>");
    for (int i = 0; i < R.phases.size(); ++i)
        h += QStringLiteral("<tr><td>%1</td><td align='right' style='padding-left:8px; white-space:nowrap'><b>%2</b></td><td align='right' style='padding-left:8px; white-space:nowrap'>%3</td></tr>")
                 .arg(R.phases[i].name.toHtmlEscaped(), xrd::Amounts::number(R.phases[i].wt, R.phases[i].uWt), std::isfinite(mol[i]) ? QString::number(mol[i], 'f', 1) : QStringLiteral("–"));
    h += QStringLiteral("</table><p style='margin:4px 0 6px 0'>Of the phases refined; amorphous material is not included. "
                        "± (1 σ) includes sample and structure errors (Help).</p>");
    return h;
}
}  // namespace

MainWindow::MainWindow() {
    setWindowTitle(QStringLiteral("LibreXRD · powder XRD analysis (analysis only)"));
    setAcceptDrops(true);
    auto *root = new QWidget(this);
    auto *rl = new QVBoxLayout(root);
    rl->setContentsMargins(0, 0, 0, 0);
    rl->setSpacing(0);
    auto *bar = new QFrame(root);
    bar->setObjectName(QStringLiteral("header"));
    auto *hl = new QHBoxLayout(bar);
    hl->setContentsMargins(16, 8, 16, 8);
    auto *brand = new QLabel(QStringLiteral("LibreXRD"), bar);
    brand->setProperty("role", "brand");
    auto *sub = new QLabel(QStringLiteral("Powder X-ray diffraction · analysis only"), bar);
    sub->setProperty("role", "muted");
    hl->addWidget(brand);
    hl->addSpacing(10);
    hl->addWidget(sub);
    hl->addStretch(1);
    rl->addWidget(bar);

    auto *body = new QHBoxLayout;
    body->setContentsMargins(0, 0, 0, 0);
    body->setSpacing(0);
    rl->addLayout(body, 1);
    // left: mode, then the analysis settings (references, instrument width)
    auto *left = new QFrame(root);
    left->setObjectName(QStringLiteral("sidePanel"));
    left->setFixedWidth(250);
    auto *lv = new QVBoxLayout(left);
    lv->setContentsMargins(12, 12, 12, 12);
    lv->addWidget(section(QStringLiteral("Mode"), left));
    modes_ = new QListWidget(left);
    modes_->addItems({QStringLiteral("Phases"), QStringLiteral("Peaks"), QStringLiteral("Cell and size"), QStringLiteral("Layer spacing"), QStringLiteral("Compare scans")});
    modes_->setCurrentRow(0);
    modes_->setFixedHeight(5 * modes_->sizeHintForRow(0) + 2 * modes_->frameWidth() + 4);
    lv->addWidget(modes_);
    lv->addSpacing(10);
    // the analysis settings: which references, and the instrument's own width
    lv->addWidget(section(QStringLiteral("References"), left));
    refList_ = new QListWidget(left);
    refList_->setMinimumHeight(150);
    refList_->setToolTip(QStringLiteral("Ticked references are compared with the scans"));
    lv->addWidget(refList_, 3);
    auto *rrow = new QHBoxLayout;
    addRef_ = new QPushButton(QStringLiteral("Add…"), left);
    removeRef_ = new QPushButton(QStringLiteral("Remove"), left);
    removeRef_->setEnabled(false);
    rrow->addWidget(addRef_);
    rrow->addWidget(removeRef_);
    lv->addLayout(rrow);
    inst_ = new QDoubleSpinBox(left);
    inst_->setRange(0, 1);
    inst_->setDecimals(3);
    inst_->setSingleStep(0.005);
    inst_->setSpecialValueText(QStringLiteral("not entered"));
    inst_->setToolTip(QStringLiteral("Width at half height (FWHM) of a peak of a standard (LaB₆, Si) measured with the same optics. It is taken off the peak widths before sizes are calculated; not entered: sizes are lower limits"));
    inst_->setValue(QSettings().value("instFwhm", 0.0).toDouble());
    lv->addSpacing(10);
    lv->addWidget(section(QStringLiteral("Instrument peak width (° 2θ)"), left));
    lv->addWidget(inst_);
    mono_ = new QComboBox(left);
    mono_->addItems({QStringLiteral("As the file says"), QStringLiteral("Fitted"), QStringLiteral("None")});   // the order of xrd::Options::Mono
    mono_->setToolTip(QStringLiteral("A crystal monochromator (graphite) polarises the beam once more: lines near 90° 2θ come out up to about 11 % stronger against those at low angles (Cu). "
                                     "The amounts from peak areas allow for it when it is fitted. Set it here when the file does not say, or says it wrongly."));
    mono_->setCurrentIndex(std::clamp(QSettings().value("monochromator", 0).toInt(), 0, 2));
    lv->addSpacing(10);
    lv->addWidget(section(QStringLiteral("Monochromator"), left));
    lv->addWidget(mono_);

    body->addWidget(left);
    // centre: the pattern, then the mode's table
    auto *centre = new QWidget(root);
    auto *cv = new QVBoxLayout(centre);
    cv->setContentsMargins(10, 10, 10, 10);
    scanTabs_ = new QTabBar(centre);   // one tab per open scan: every scan in view, one click away
    scanTabs_->setExpanding(false);
    scanTabs_->setDocumentMode(true);
    scanTabs_->setElideMode(Qt::ElideRight);
    cv->addWidget(scanTabs_);
    plot_ = new Plot(centre);
    plot_->setLabels(QStringLiteral("2θ (°)"), QStringLiteral("Intensity (counts, as in the file)"));
    plot_->setPlaceholder(QStringLiteral("Open diffraction scans (.brml, .raw, .xrdml, .xy) or Help ▸ Open example scan."));
    stack_ = new QStackedWidget(centre);
    phases_ = table({QStringLiteral("Phase"), QStringLiteral("Verdict"), QStringLiteral("Amount (wt%)"), QStringLiteral("Amount (mol%)"), QStringLiteral("Lines found on peaks"), QStringLiteral("Evidence"), QStringLiteral("Line shift (° 2θ)"), QStringLiteral("Source")}, stack_);
    const auto tips = [](QTableWidget *t, const QStringList &l) { for (int j = 0; j < l.size(); ++j) t->horizontalHeaderItem(j)->setToolTip(l[j]); };
    tips(phases_, {QStringLiteral("The reference compared with the scan"),
                   QStringLiteral("Present: found. Possible: not confirmed. Not decidable: a phase found has the same lines. Not found: no better than chance; an amount below the detection limit is still possible."),
                   QStringLiteral("% by weight of the crystalline phases found, ± 1 σ. With <: not found, and more than this would have been seen. Not decidable: no upper limit"),
                   QStringLiteral("% of the formula units of the crystalline phases found, ± 1 σ. The formula unit is that of the structure file, e.g. Al2O3"),
                   QStringLiteral("Lines of the reference that fall on a measured peak, of its lines in the range of the scan"), QString(),
                   QStringLiteral("Measured minus reference 2θ, one value for all lines of the phase (sample height, zero error or a different cell)"),
                   QStringLiteral("Where the reference comes from")});
    phases_->setProperty("narrowHides", 7);   // Source: also in the tooltip of the phase
    phases_->horizontalHeaderItem(5)->setToolTip(QStringLiteral("Is the phase there? Strong / Some: found. Weak: possible, not confirmed. "
                                                                "None: no support. Lines shared: its lines are those of a phase already found. Hover a cell for the numbers."));
    peaks_ = table({QStringLiteral("Phase"), QStringLiteral("2θ of Kα1 (°)"), QStringLiteral("d (Å)"), QStringLiteral("FWHM (° 2θ)"), QStringLiteral("Lorentz share η"), QStringLiteral("Height (counts)"), QStringLiteral("Area (counts·°)"), QStringLiteral("Scherrer size (nm)")}, stack_);
    cells_ = table({QStringLiteral("Phase"), QStringLiteral("Refined cell (Å, °)"), QStringLiteral("Cell volume (Å³)"),
                    QStringLiteral("Lines used"), QStringLiteral("Misfit, rms (° 2θ)"), QStringLiteral("Scherrer size (nm)"), QStringLiteral("W–H size (nm)"), QStringLiteral("W–H strain (%)")}, stack_);
    layers_ = table({QStringLiteral("Layer series (00l)"), QStringLiteral("d001 (Å)"), QStringLiteral("Orders l found"), QStringLiteral("Scatter of d001 (CV, %)"), QStringLiteral("Reduced χ² of d001")}, stack_);
    compare_ = table({QStringLiteral("Scan"), QStringLiteral("Peak intensity explained"), QStringLiteral("Phases present"), QStringLiteral("Peaks no phase explains (2θ)")}, stack_);
    tips(peaks_, {QStringLiteral("The phase and its reflections hkl that fall on this peak"), QStringLiteral("Position of the Kα1 line, from the fit; as measured, no zero correction"),
                  QStringLiteral("Lattice spacing from this position and the Kα1 wavelength of the scan (written at the 2θ axis)"),
                  QStringLiteral("Width of the Kα1 line at half its height, as measured: the instrument's width is included"),
                  QStringLiteral("Shape of the peak: 0 = Gauss, 1 = Lorentz"), QStringLiteral("Height of the Kα1 line above the background"), QStringLiteral("Area of the Kα1 line above the background"),
                  QStringLiteral("Crystallite size from the integral breadth of this one peak (Scherrer, K = 1.0). ≥: instrument peak width not entered, so not taken off")});
    tips(cells_, {QStringLiteral("Phases present or possible"), QStringLiteral("Refined on the lines of this phase together with a zero shift; with too few lines the shift is held at the matched one and the error leaves it out. In brackets: standard error (1 σ) of the last digits"),
                  QStringLiteral("Volume of the unit cell; in brackets the standard error (1 σ) of the last digits"), QStringLiteral("Reflections used to refine the cell"),
                  QStringLiteral("Root mean square of measured minus calculated 2θ after the refinement. Good: well under the peak width"),
                  QStringLiteral("Crystallite size: Scherrer, K = 1.0 with the integral breadth, mean over the lines no other phase shares. ≥: instrument peak width not entered, so not taken off"),
                  QStringLiteral("Crystallite size by Williamson–Hall (size and strain apart; K = 1.0 with the integral breadth). Needs the instrument peak width, 3 lines, and a straight line with R² above 0.8"),
                  QStringLiteral("Microstrain ε by Williamson–Hall, under the same conditions")});
    tips(layers_, {QStringLiteral("Reflections 00l of one layer stacking"), QStringLiteral("Mean of l × d over the orders; in brackets the standard error (1 σ) of the last digits"), QStringLiteral("The l of the reflections found"),
                   QStringLiteral("Standard deviation of l × d over the orders, in % of d001"),
                   QStringLiteral("Scatter of l × d compared with the errors of the positions. About 1: one repeat distance; well above 1: none")});
    tips(compare_, {QStringLiteral("Click a row to show that scan"), QStringLiteral("Share of the summed Kα1 peak areas on peaks of the phases present. It is not an amount"), QStringLiteral("Phases with the verdict Present"),
                    QStringLiteral("Positions of the peaks that belong to no phase found and to no line of the X-ray tube")});
    compare_->horizontalHeader()->setSectionResizeMode(0, QHeaderView::ResizeToContents);
    for (int j = 0; j < cells_->columnCount(); ++j) cells_->horizontalHeader()->setSectionResizeMode(j, QHeaderView::ResizeToContents);
    cells_->horizontalHeader()->setSectionResizeMode(1, QHeaderView::Stretch);   // the cell takes the room left
    compare_->horizontalHeader()->setSectionResizeMode(2, QHeaderView::Stretch);
    compare_->horizontalHeader()->setSectionResizeMode(3, QHeaderView::Interactive);
    compare_->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    phases_->horizontalHeader()->setSectionResizeMode(7, QHeaderView::Interactive);   // names whole; a long source is read on hover
    phases_->setColumnWidth(7, 128);
    // page Phases: tabs for the table, the refinement in words and its details; Refine at the right of the tabs
    auto *phasesPage = new QWidget(stack_);
    auto *pv = new QVBoxLayout(phasesPage);
    pv->setContentsMargins(0, 0, 0, 0);
    rietTabs_ = new QTabWidget(phasesPage);
    rietTabs_->setDocumentMode(true);
    rietTabs_->addTab(phases_, QStringLiteral("Phases found"));
    rietText_ = new QTextBrowser(rietTabs_);
    rietText_->setPlaceholderText(QStringLiteral("Tick the phases in the table, then Refine."));
    rietTabs_->addTab(rietText_, QStringLiteral("Refinement"));
    rietDetails_ = new QTextBrowser(rietTabs_);
    rietTabs_->addTab(rietDetails_, QStringLiteral("Refinement details"));
    rietTabs_->setTabEnabled(1, false), rietTabs_->setTabEnabled(2, false);
    refine_ = new QPushButton(QStringLiteral("Refine ticked phases"), this);   // placed with the run controls, top right
    refine_->setToolTip(QStringLiteral("Rietveld refinement of the ticked phases over the whole scan: amounts, cells and how well they describe the scan. "
                                       "Tick a phase in the table to add it, e.g. a minor phase the search missed"));
    refine_->setEnabled(false);
    pv->addWidget(rietTabs_);
    connect(refine_, &QPushButton::clicked, this, &MainWindow::refine);
    stack_->addWidget(phasesPage);
    const auto withBasis = [this](QTableWidget *t) {   // the sizes' basis once, above the table (report and exports: beside each size)
        auto *page = new QWidget(stack_);
        auto *v = new QVBoxLayout(page);
        v->setContentsMargins(0, 0, 0, 0), v->setSpacing(2);
        auto *l = new QLabel(QStringLiteral("Sizes: Scherrer and Williamson–Hall, ") + xrd::scherrerBasis() + QStringLiteral("."), page);
        l->setToolTip(QStringLiteral("K = 1.0 belongs to the integral breadth that LibreXRD measures; 0.9 belongs to the width at half height"));
        v->addWidget(l), v->addWidget(t, 1);
        return page;
    };
    stack_->addWidget(withBasis(peaks_)), stack_->addWidget(withBasis(cells_));
    for (auto *t : {layers_, compare_}) stack_->addWidget(t);
    auto *split = new QSplitter(Qt::Vertical, centre);
    split->addWidget(plot_);
    split->addWidget(new WholeRows(stack_, split));
    split->setSizes({470, 260});
    cv->addWidget(split, 1);
    body->addWidget(centre, 1);
    // right: open/clear, then the results (summary)
    auto *right = new QFrame(root);
    right->setObjectName(QStringLiteral("sidePanel"));
    right->setFixedWidth(330);
    auto *rv = new QVBoxLayout(right);
    rv->setContentsMargins(16, 14, 16, 14);
    rv->setSpacing(6);
    scan_ = new QComboBox(right);   // the model behind the tabs (kept for the code that reads the picked scan)
    scan_->setVisible(false);
    open_ = new QPushButton(QStringLiteral("Open scans…"), right);
    open_->setObjectName(QStringLiteral("measure"));
    rv->addWidget(open_);
    auto *row = new QHBoxLayout;
    clear_ = new QPushButton(QStringLiteral("Close all scans"), right);
    clear_->setObjectName(QStringLiteral("clear"));
    again_ = new QPushButton(QStringLiteral("Analyse again"), right);
    again_->setObjectName(QStringLiteral("clear"));
    row->addWidget(clear_);
    row->addWidget(again_);
    rv->addLayout(row);
    refine_->setParent(right);
    refine_->setObjectName(QStringLiteral("clear"));
    rv->addWidget(refine_);
    rv->addSpacing(8);
    rv->addSpacing(8);
    rv->addWidget(section(QStringLiteral("Summary"), right));
    verdict_ = new QLabel(right);
    verdict_->setProperty("role", "title");
    verdict_->setWordWrap(true);
    summary_ = new QTextBrowser(right);
    summary_->setFrameShape(QFrame::NoFrame);
    summary_->viewport()->setAutoFillBackground(false);
    summary_->setStyleSheet(QStringLiteral("background: transparent"));
    summary_->setOpenLinks(false);
    connect(summary_, &QTextBrowser::anchorClicked, this, [this](const QUrl &u) {
        bool &open = u.path() == QLatin1String("files") ? allNotOpened_ : notesOpen_;
        open = !open;
        const int at = summary_->verticalScrollBar()->value();
        if (scan_->currentIndex() >= 0) fillSummary(scan_->currentIndex());
        else showScan(-1);
        summary_->verticalScrollBar()->setValue(at);
    });
    rv->addWidget(verdict_);
    rv->addWidget(summary_, 3);
    body->addWidget(right);
    findings_ = summary_;
    setCentralWidget(root);
    status_ = new QLabel(this);
    statusBar()->addWidget(status_, 1);

    auto *file = menuBar()->addMenu(QStringLiteral("&File"));
    file->addAction(QStringLiteral("Open scans…"), QKeySequence::Open, this, [this] { open_->click(); });
    file->addAction(QStringLiteral("Open folder…"), this, [this] {
        const QString d = QFileDialog::getExistingDirectory(this, QStringLiteral("Open folder"), QSettings().value("dir").toString());
        if (!d.isEmpty()) openFiles({d});
    });
    file->addAction(QStringLiteral("Add scans to compare…"), this, [this] {
        const QStringList fs = QFileDialog::getOpenFileNames(this, QStringLiteral("Add scans to compare"), QSettings().value("dir").toString(),
                                                             xrd::scanFilters().join(QStringLiteral(";;")));
        if (!fs.isEmpty()) openFiles(fs, true);
    });
    file->addSeparator();
    file->addAction(QStringLiteral("Add references…"), this, [this] { addRef_->showMenu(); });
    file->addSeparator();
    file->addAction(QStringLiteral("Table of all scans…"), this, [this] {   // one row per scan, as librexrd-cli --series
        const QStringList rows = xrd::seriesTable(results_, false).split(QLatin1Char('\n'), Qt::SkipEmptyParts);
        auto *d = new QDialog(this);
        d->setAttribute(Qt::WA_DeleteOnClose);
        d->setWindowTitle(QStringLiteral("All scans"));
        const QStringList head = rows.value(0).split(QLatin1Char('\t'));
        auto *t = new QTableWidget(int(rows.size()) - 1, int(head.size()), d);
        t->setHorizontalHeaderLabels(head), t->setEditTriggers(QAbstractItemView::NoEditTriggers), t->verticalHeader()->hide();
        for (int i = 1; i < rows.size(); ++i) { const QStringList c = rows[i].split(QLatin1Char('\t')); for (int k = 0; k < c.size(); ++k) t->setItem(i - 1, k, new QTableWidgetItem(c[k])); }
        t->resizeColumnsToContents();
        auto *box = new QVBoxLayout(d);
        box->addWidget(t);
        // as large as the table, within the screen
        int w = t->verticalHeader()->isVisible() ? t->verticalHeader()->width() : 0, h = t->horizontalHeader()->height();
        for (int k = 0; k < t->columnCount(); ++k) w += t->columnWidth(k);
        for (int k = 0; k < t->rowCount(); ++k) h += t->rowHeight(k);
        const QRect room = screen() ? screen()->availableGeometry() : QRect(0, 0, 1366, 768);
        const QMargins m = box->contentsMargins();
        d->resize(std::min(w + 2 * t->frameWidth() + m.left() + m.right() + 24, room.width() - 40), std::min(h + 2 * t->frameWidth() + m.top() + m.bottom() + 24, room.height() - 80));
        d->show();
    });
    save_ = file->addAction(QStringLiteral("Save report…"), QKeySequence::Save, this, &MainWindow::saveReport);
    copy_ = file->addAction(QStringLiteral("Copy result"), QKeySequence(QStringLiteral("Ctrl+Shift+C")), this, [this] {
        QApplication::clipboard()->setText(report());
    });
    file->addSeparator();
    file->addAction(QStringLiteral("Quit"), QKeySequence::Quit, this, &QWidget::close);
    Theme::addAppearanceMenu(menuBar(), this);
    auto *help = menuBar()->addMenu(QStringLiteral("&Help"));
    help->addAction(QStringLiteral("Instructions"), this, [this] { this->help(false); });
    help->addAction(QStringLiteral("Methods and references"), this, [this] { this->help(true); });
    help->addAction(QStringLiteral("Open example scan"), this, &MainWindow::openExample);
    help->addSeparator();
    help->addAction(QStringLiteral("About LibreXRD"), this, &MainWindow::about);

    connect(open_, &QPushButton::clicked, this, [this] {
        const QStringList fs = QFileDialog::getOpenFileNames(this, QStringLiteral("Open scans"), QSettings().value("dir").toString(), xrd::scanFilters().join(QStringLiteral(";;")));
        if (!fs.isEmpty()) openFiles(fs);
    });
    connect(clear_, &QPushButton::clicked, this, &MainWindow::clearAll);
    connect(again_, &QPushButton::clicked, this, &MainWindow::analyse);
    connect(scan_, &QComboBox::currentIndexChanged, this, &MainWindow::showScan);
    connect(scan_, &QComboBox::currentIndexChanged, this, [this](int k) {
        const QSignalBlocker b(scanTabs_);
        scanTabs_->setCurrentIndex(k);
    });
    connect(scanTabs_, &QTabBar::currentChanged, this, [this](int k) { if (k >= 0) scan_->setCurrentIndex(k); });
    connect(modes_, &QListWidget::currentRowChanged, this, &MainWindow::showMode);
    // Peaks table and plot point at each other: a row marks its peak; a click near a peak picks its row
    peaks_->setSelectionMode(QAbstractItemView::SingleSelection);
    connect(peaks_, &QTableWidget::itemSelectionChanged, this, [this] {
        const int k = scan_->currentIndex(), row = peaks_->selectionModel()->hasSelection() ? peaks_->currentRow() : -1;
        if (k < 0 || k >= results_.size() || row < 0 || row >= results_[k].pt.peaks.size() || !peaks_->item(row, 0)) {
            plot_->setMark(NAN, QString());
            return;
        }
        plot_->setMark(results_[k].pt.peaks[row].tth, QStringLiteral("%1° · %2").arg(f(results_[k].pt.peaks[row].tth, 2), peaks_->item(row, 0)->text()));
    });
    connect(plot_, &Plot::clicked, this, [this](double x) {
        const int k = scan_->currentIndex();
        if (k < 0 || k >= results_.size() || modes_->currentRow() == 4) return;
        const auto &pk = results_[k].pt.peaks;
        int best = -1;
        for (int i = 0; i < pk.size(); ++i)
            if (best < 0 || std::abs(pk[i].tth - x) < std::abs(pk[best].tth - x)) best = i;
        if (best < 0 || std::abs(pk[best].tth - x) > 0.6) { plot_->setMark(NAN, QString()); peaks_->clearSelection(); return; }
        if (modes_->currentRow() != 1) modes_->setCurrentRow(1);   // the Peaks list, with that peak picked
        peaks_->selectRow(best);
        peaks_->scrollToItem(peaks_->item(best, 0));
    });
    connect(compare_, &QTableWidget::cellClicked, this, [this](int row, int) {   // a row picks that scan
        if (row >= 0 && row < scan_->count()) scan_->setCurrentIndex(row);
    });
    auto *addMenu = new QMenu(addRef_);
    addMenu->addAction(QStringLiteral("Search the open database (COD)…"), this, [this] {
        openSearch();
    });
    connect(addMenu->addAction(QStringLiteral("From files…")), &QAction::triggered, this, [this] {
        const QStringList fs = QFileDialog::getOpenFileNames(this, QStringLiteral("Add references"), QSettings().value("refDir").toString(),
                                                             QStringLiteral("Structures and cards (*.cif *.txt *.csv *.dif);;All files (*)"));
        if (fs.isEmpty()) return;
        QSettings().setValue("refDir", QFileInfo(fs.first()).path());
        addReferences(fs);
    });
    addRef_->setMenu(addMenu);
    connect(removeRef_, &QPushButton::clicked, this, [this] {
        auto *it = refList_->currentItem();
        if (!it || it->data(Qt::UserRole + 1).toString().isEmpty()) return;
        refPaths_.removeAll(it->data(Qt::UserRole + 1).toString());
        QSettings().setValue("refs", refPaths_);
        loadReferences();
        analyse();
    });
    connect(refList_, &QListWidget::currentItemChanged, this, [this](QListWidgetItem *it) {
        removeRef_->setEnabled(it && !it->data(Qt::UserRole + 1).toString().isEmpty());
    });
    connect(refList_, &QListWidget::itemChanged, this, [this](QListWidgetItem *it) {
        const QString key = it->data(Qt::UserRole).toString();
        if (it->checkState() == Qt::Checked) off_.remove(key);
        else off_.insert(key);
        QSettings().setValue("refsOff", QStringList(off_.cbegin(), off_.cend()));
        analyse();
    });
    connect(inst_, &QDoubleSpinBox::editingFinished, this, [this] {
        QSettings().setValue("instFwhm", inst_->value());
        analyse();
    });
    connect(mono_, &QComboBox::activated, this, [this](int k) {
        QSettings().setValue("monochromator", k);
        analyse();
    });
    library_ = xrd::builtInPhases();
    refPaths_ = QSettings().value("refs").toStringList();
    const QStringList off = QSettings().value("refsOff").toStringList();
    for (QString k : off) {   // the metals were listed with their names until 0.1.3
        for (const char *was : {"Al (aluminium)", "Cu (copper)", "Si (silicon)", "Ni (nickel)", "α-Fe (iron)"})
            if (k.startsWith(QLatin1Char('|')) && k.contains(QString::fromUtf8(was))) k.replace(QString::fromUtf8(was), QString::fromUtf8(was).section(QLatin1Char(' '), 0, 0));
        off_ << k;
    }
    loadReferences();
    clearAll();
}

void MainWindow::loadReferences() {
    own_.clear();
    ownFile_.clear();
    QStringList bad;
    for (const QString &p : refPaths_) {
        QString e;
        if (!xrd::readReference(p, &own_, &e)) bad << QFileInfo(p).fileName();
        while (ownFile_.size() < own_.size()) ownFile_ << p;
    }
    refreshRefList();
    refNote_ = bad.isEmpty() ? QString() : QStringLiteral("References not read: ") + bad.join(QStringLiteral(", "));
}

void MainWindow::addReferences(const QStringList &paths) {
    if (busy_) return;
    QStringList bad;
    for (const QString &p : paths) {
        QVector<xrd::Phase> test;
        QString e;
        if (!xrd::readReference(p, &test, &e)) {
            bad << QStringLiteral("%1 (%2)").arg(QFileInfo(p).fileName(), e);
            continue;
        }
        const QFileInfo fi(p);
        const QString canon = fi.canonicalFilePath().isEmpty() ? fi.absoluteFilePath() : fi.canonicalFilePath();
        if (!refPaths_.contains(canon)) refPaths_ << canon;
    }
    QSettings().setValue("refs", refPaths_);
    loadReferences();
    analyse();
    if (!bad.isEmpty()) status_->setText(QStringLiteral("Not read: ") + bad.join(QStringLiteral("; ")));   // after analyse(), which sets the status
}

// a reference's identity: its file (none for the built-in ones), source and name, and its place among equals in that file
QString MainWindow::refKey(const xrd::Phase &p, const QString &file) const {
    const QString base = file + QLatin1Char('|') + p.source + QLatin1Char('|') + p.name;
    int n = 0;
    const QVector<xrd::Phase> &set = file.isEmpty() ? library_ : own_;
    for (int i = 0; i < set.size() && &set[i] != &p; ++i)
        if ((file.isEmpty() || ownFile_.value(i) == file) && set[i].source == p.source && set[i].name == p.name) ++n;
    return n ? base + QLatin1Char('|') + QString::number(n) : base;
}

void MainWindow::refreshRefList() {
    const QSignalBlocker b(refList_);
    refList_->clear();
    removeRef_->setEnabled(false);   // no selection after a rebuild (currentItemChanged is blocked)
    auto add = [&](const xrd::Phase &p, const QString &file) {
        auto *it = new QListWidgetItem(p.name, refList_);
        const QString key = refKey(p, file);
        it->setData(Qt::UserRole, key);
        it->setData(Qt::UserRole + 1, file);
        it->setToolTip(p.source + (p.formula.isEmpty() ? QString() : QStringLiteral(" · ") + p.formula));
        it->setFlags(it->flags() | Qt::ItemIsUserCheckable);
        it->setCheckState(off_.contains(key) ? Qt::Unchecked : Qt::Checked);
    };
    for (int i = 0; i < own_.size(); ++i) add(own_[i], ownFile_.value(i));
    for (const auto &p : library_) add(p, QString());
}

QVector<xrd::Phase> MainWindow::referencesInUse() const {
    QVector<xrd::Phase> v;
    for (int i = 0; i < own_.size(); ++i)
        if (!off_.contains(refKey(own_[i], ownFile_.value(i)))) v << own_[i];
    for (const auto &p : library_)
        if (!off_.contains(refKey(p, QString()))) v << p;
    return v;
}

void MainWindow::openFiles(const QStringList &paths, bool add) {
    if (busy_) return;
    QStringList files;
    for (const QString &p : paths) {
        const QFileInfo fi(p);
        QSettings().setValue("dir", fi.isDir() ? fi.filePath() : fi.path());
        if (!fi.isDir()) {
            files << fi.absoluteFilePath();
            continue;
        }
        QDirIterator it(p, {"*.brml", "*.raw", "*.xrdml", "*.xy", "*.xye", "*.csv", "*.txt", "*.dat", "*.rd", "*.cpi", "*.xda", "*.gss", "*.gsa"}, QDir::Files, QDirIterator::Subdirectories);
        while (it.hasNext()) files << it.next();
    }
    QMap<QString, QStringList> bad;   // reason -> files
    QStringList newPaths;
    QVector<xrd::Scan> newScans;
    for (const QString &p : files) {   // read first: a file that cannot be read never clears what is open
        if ((add && paths_.contains(p)) || newPaths.contains(p)) continue;
        xrd::Scan s;
        QString e;
        if (!xrd::readScan(p, &s, &e)) {
            bad[e] << QFileInfo(p).fileName();
            continue;
        }
        newPaths << p;
        newScans << s;
    }
    if (!newScans.isEmpty()) dropRefinement();
    if (!add && !newScans.isEmpty()) paths_.clear(), scans_.clear(), plotted_.clear();   // Open starts afresh; Add scans to compare keeps them
    const int before = scans_.size();
    paths_ += newPaths;
    scans_ += newScans;
    selectAfter_ = scans_.size() > before ? before : -1;   // show what was just opened
    allNotOpened_ = false;
    notOpened_ = bad;   // said where the result is, not only in the status bar
    analyse();
}

void MainWindow::openExample() {
    if (busy_) return;
    if (!paths_.contains(QStringLiteral("example"))) {
        paths_ << QStringLiteral("example");
        scans_ << xrd::demoScan();
    }
    selectAfter_ = int(paths_.indexOf(QStringLiteral("example")));   // show it
    analyse();
}

// a refinement still running no longer belongs to what is shown: its result will be dropped, and Refine is free again
void MainWindow::dropRefinement() {
    ++rietGen_;
    if (rietBusy_) rietBusy_ = false, refine_->setText(QStringLiteral("Refine ticked phases"));
}

void MainWindow::analyse() {
    if (busy_) return;
    busy_ = true;
    dropRefinement();   // before the results are rebuilt (events are handled meanwhile)
    const int keep = scan_->currentIndex();
    QApplication::setOverrideCursor(Qt::WaitCursor);
    xrd::Options o;
    instUsed_ = inst_->value();
    o.instFwhm = instUsed_ > 0 ? instUsed_ : NAN;
    o.mono = xrd::Options::Mono(mono_->currentIndex());
    const QVector<xrd::Phase> refs = referencesInUse();
    results_.clear();
    for (busyAt_ = 1; busyAt_ <= scans_.size(); ++busyAt_) {
        if (scans_.size() > 1) {   // says where it is; the mouse and keys wait, commands from outside are answered ("busy")
            status_->setText(QStringLiteral("Analysing scan %1 of %2…").arg(busyAt_).arg(scans_.size()));
            QApplication::processEvents(QEventLoop::ExcludeUserInputEvents);
        }
        results_ << xrd::analyseScan(scans_[busyAt_ - 1], refs, o);
    }
    busy_ = false;
    rietScan_ = -1, riet_ = xrd::Rietveld();   // a new analysis: an old refinement no longer belongs to it
    if (rietTabs_) rietText_->clear(), rietDetails_->clear(), rietTabs_->setTabEnabled(1, false), rietTabs_->setTabEnabled(2, false), rietTabs_->setCurrentIndex(0);
    QApplication::restoreOverrideCursor();
    {
        const QSignalBlocker b(scan_);
        scan_->clear();
        for (const auto &s : scans_) scan_->addItem(s.name);
        const QSignalBlocker bt(scanTabs_);
        while (scanTabs_->count()) scanTabs_->removeTab(0);
        for (int i = 0; i < scans_.size(); ++i) {
            const int t = scanTabs_->addTab(scans_[i].name);
            scanTabs_->setTabToolTip(t, paths_.value(i));
        }
        scanTabs_->setVisible(!scans_.isEmpty());
        scan_->setEnabled(!scans_.isEmpty());
    }
    clear_->setEnabled(!scans_.isEmpty());
    again_->setEnabled(!scans_.isEmpty());
    save_->setEnabled(!scans_.isEmpty());
    copy_->setEnabled(!scans_.isEmpty());
    status_->setText(scans_.isEmpty() ? QStringLiteral("No scans open")
                                      : QStringLiteral("Scans open: %1 · references compared: %2").arg(scans_.size()).arg(refs.size()));
    if (!refNote_.isEmpty()) status_->setText(status_->text() + QStringLiteral(" · ") + refNote_);
    qsizetype refused = 0;
    for (const QStringList &f : notOpened_) refused += f.size();
    if (refused) status_->setText(status_->text() + QStringLiteral(" · files not opened: %1").arg(refused));
    int k = keep >= 0 && keep < scans_.size() ? keep : scans_.isEmpty() ? -1 : 0;
    if (selectAfter_ >= 0 && selectAfter_ < scans_.size()) k = selectAfter_;
    selectAfter_ = -1;
    {
        const QSignalBlocker b(scan_);
        scan_->setCurrentIndex(k);
    }
    {
        const QSignalBlocker b(scanTabs_);
        scanTabs_->setCurrentIndex(k);
    }
    showScan(k);
    emit analysed();
}

void MainWindow::clearAll() {
    if (busy_) return;
    dropRefinement();
    plotted_.clear();
    paths_.clear();
    scans_.clear();
    results_.clear();
    notOpened_.clear();
    analyse();
}

void MainWindow::plotScan(const xrd::Result &r) {
    const Theme &th = Theme::current();
    const xrd::Scan &s = r.pt.scan;
    QVector<Plot::Series> ser;
    Plot::Series data, bg;
    double ymax = 0;
    for (int i = 0; i < s.tth.size(); ++i) {
        data.pts << QPointF(s.tth[i], s.counts[i]), ymax = std::max(ymax, s.counts[i]);
        if (i < r.pt.bg.size()) bg.pts << QPointF(s.tth[i], r.pt.bg[i]);
    }
    data.color = th.text, data.line = true, data.markers = false, data.label = QStringLiteral("Measured");
    bg.color = th.muted, bg.line = true, bg.markers = false, bg.label = QStringLiteral("Background (estimated)");
    // each measured peak: a short tick just above its top, in the colour of the phase that explains it
    // (red: none; amber: much stronger than its phase predicts; grey: a line of the X-ray tube);
    // the phases' calculated lines in bands under the pattern, in the same colours
    QVector<int> owner(r.pt.peaks.size(), -1);
    QVector<const xrd::Match *> shown;
    for (const auto &m : r.matches)
        if (m.verdict != xrd::Match::Absent && m.twinOf.isEmpty()) shown << &m;
    for (int q = 0; q < shown.size(); ++q)
        for (int k : shown[q]->explains)
            if (k >= 0 && k < owner.size() && owner[k] < 0) owner[k] = q;
    const struct { int cls; QColor color; QString label; } other[] = {
        {xrd::Result::Unexplained, r.named ? th.bad : th.muted, r.named ? QStringLiteral("Peak no phase explains") : QStringLiteral("Peak (no reference found)")},
        {xrd::Result::TooStrong, th.warn, QStringLiteral("Peak stronger than its phase predicts")},
        {xrd::Result::TubeLine, th.muted, QStringLiteral("Line of the X-ray tube (Kβ, W)")}};
    QVector<Plot::Series> ticks(shown.size() + 3);
    const double lift = 0.025 * ymax, len = 0.05 * ymax;
    for (int k = 0; k < r.pt.peaks.size(); ++k) {
        const auto &p = r.pt.peaks[k];
        const double half = std::max(0.05, p.fwhm / 2);
        double top = 0;
        for (int i = 0; i < s.tth.size(); ++i)
            if (std::abs(s.tth[i] - p.tth) <= half) top = std::max(top, s.counts[i]);
        const int cls = k < r.peakClass.size() ? r.peakClass[k] : xrd::Result::Unexplained;
        if (owner[k] < 0 && (cls == xrd::Result::ByPhase || cls == xrd::Result::ByPossible)) {   // a weak peak on a weak line: the phase with the nearest line, as in the Summary
            double best = 1e9;
            for (int q = 0; q < shown.size(); ++q)
                if (cls == xrd::Result::ByPossible || shown[q]->verdict == xrd::Match::Present)
                    for (const auto &x : shown[q]->refl)
                        if (const double d = std::abs(x.tth + shown[q]->shift - p.tth); d < best) best = d, owner[k] = q;
        }
        int in = owner[k] < 0 ? shown.size() : owner[k];
        for (int j = 0; j < 3; ++j) if (cls == other[j].cls) in = shown.size() + j;
        Plot::Series &t = ticks[in];
        t.pts << QPointF(p.tth, top + lift) << QPointF(p.tth, top + lift + len) << QPointF(NAN, NAN);
    }
    ser << data << bg;
    for (int q = 0; q < ticks.size(); ++q) {
        Plot::Series &t = ticks[q];
        if (t.pts.isEmpty()) continue;
        t.color = q < shown.size() ? th.series(2 + q % 6) : other[q - shown.size()].color;
        t.line = true, t.markers = false;
        t.label = q < shown.size() ? QString() : other[q - shown.size()].label;
        ser << t;
    }
    for (int q = 0; q < shown.size(); ++q) {   // each phase's lines in its own band under the pattern (fixed height, not zoomed)
        const xrd::Match &m = *shown[q];
        Plot::Series st;
        st.band = q;
        for (const auto &x : m.refl) {
            if (x.intensity < 1) continue;
            const double t = x.tth + m.shift;
            st.pts << QPointF(t, 0) << QPointF(t, x.intensity / 100) << QPointF(NAN, NAN);
        }
        st.color = th.series(2 + q % 6), st.line = true, st.markers = false;
        st.label = m.cell.name + (m.verdict == xrd::Match::Possible ? QStringLiteral(" (possible)") : QString());
        ser << st;
    }
    if (plotted_ != r.pt.scan.path) plot_->resetView();   // another scan: the whole of it; the same scan in another mode keeps the zoom
    plotted_ = r.pt.scan.path;
    plot_->setLabels(QStringLiteral("2θ (°), wavelength Kα1 %1 Å").arg(f(r.pt.l1, 5)), QStringLiteral("Intensity (counts, as in the file)"));
    if (rietScan_ >= 0 && rietScan_ < results_.size() && &results_[rietScan_] == &r && riet_.ok) {   // the refinement: fit, and obs - calc below
        Plot::Series fit, diff;
        double lo = 0;
        for (int i = 0; i < riet_.tth.size(); ++i) fit.pts << QPointF(riet_.tth[i], riet_.calc[i]);
        for (int i = 0; i < riet_.tth.size(); ++i) lo = std::min(lo, riet_.obs[i] - riet_.calc[i]);
        const double off = -0.08 * ymax + lo;   // the difference curve under the pattern
        for (int i = 0; i < riet_.tth.size(); ++i) diff.pts << QPointF(riet_.tth[i], off + riet_.obs[i] - riet_.calc[i]);
        fit.color = th.series(1), fit.line = true, fit.markers = false, fit.label = QStringLiteral("Refined fit");
        diff.color = th.muted, diff.line = true, diff.markers = false, diff.label = QStringLiteral("Measured − fit");
        ser << fit << diff;
    }
    plot_->setSeries(ser);
}

static QString notOpenedHtml(const QMap<QString, QStringList> &why, bool all) {   // by reason, each said once
    if (why.isEmpty()) return {};
    qsizetype n = 0;
    bool more = false;
    QString t;
    for (auto it = why.cbegin(); it != why.cend(); ++it) {
        n += it->size();
        more |= it->size() > 3;
        QString names = (all ? *it : it->mid(0, 3)).join(QStringLiteral(", ")).toHtmlEscaped();
        if (!all && it->size() > 3) names += QStringLiteral(" and %1 more").arg(it->size() - 3);
        QString reason = it.key();
        if (!reason.isEmpty()) reason[0] = reason[0].toUpper();
        t += QStringLiteral("<p style='margin:0 0 4px 0'>") + names + QStringLiteral("<br><span style='color:#8b949e'>") + reason.toHtmlEscaped() + QStringLiteral("</span></p>");
    }
    if (more) t += QStringLiteral("<p style='margin:0 0 4px 0'><a style='color:#4493f8' href='files'>%1</a></p>").arg(all ? QStringLiteral("Show fewer") : QStringLiteral("Show all %1").arg(n));
    return QStringLiteral("<p style='margin:0 0 2px 0'><b style='color:#d4a72c'>Not opened (%1)</b></p>").arg(n) + t + QStringLiteral("<p></p>");
}

void MainWindow::showScan(int k) {
    plot_->setMark(NAN, QString());
    for (auto *t : {phases_, peaks_, cells_, layers_}) t->setRowCount(0);
    if (k < 0 || k >= results_.size()) {
        plot_->clear();
        verdict_->clear();
        summary_->setHtml(readable(notOpenedHtml(notOpened_, allNotOpened_) + QStringLiteral("<span style='color:#8b949e'>Open scans to analyse them.</span>")));
        fillCompare();
        if (modes_->currentRow() == 4) showMode();
        return;
    }
    fillSummary(k);
    const xrd::Result &r = results_[k];
    if (modes_->currentRow() == 4) showMode();   // the comparison follows the scans open
    else plotScan(r);
    fillPhases(r);
    fillPeaks(r);
    fillCells(r);
    fillLayers(r);
    fillCompare();
}

void MainWindow::fillSummary(int k) {
    if (k < 0 || k >= results_.size()) return;
    const xrd::Result &r = results_[k];
    const bool refined = k == rietScan_ && riet_.ok;
    const QString v = r.verdict();
    verdict_->setText(r.answer());
    verdict_->setStyleSheet(readable(QStringLiteral("color:%1").arg(v.startsWith(QLatin1String("Not")) || v == QLatin1String("Phases not identified") ? "#e5534b" : v != QLatin1String("Usable") ? "#d4a72c" : "#3fb950")));
    QString top;   // the phases found first, then the findings
    const bool amounts = r.amounts.shown();
    if (!refined && (r.amounts.phases.isEmpty() || !amounts)) for (const auto &m : r.matches)
        if (m.verdict == xrd::Match::Present) top += QStringLiteral("<b style='color:#3fb950'>Present</b> %1<br>").arg(m.cell.name.toHtmlEscaped());
    top += refined ? rietAmountsHtml(riet_) : amountsHtml(r.amounts);
    if (r.named && !r.pt.peaks.isEmpty()) {   // what accounts for each peak (one classification: Summary, plot, Peaks, Compare)
        QMap<int, QStringList> at;
        for (int k = 0; k < r.pt.peaks.size() && k < r.peakClass.size(); ++k) at[r.peakClass[k]] << f(r.pt.peaks[k].tth, 2) + QStringLiteral("°");
        const int ok = int(at.value(xrd::Result::ByPhase).size());
        QStringList rest;
        if (at.contains(xrd::Result::ByPossible)) rest << QStringLiteral("explained by possible phases only: ") + at[xrd::Result::ByPossible].join(QStringLiteral(", "));
        if (at.contains(xrd::Result::TubeLine)) rest << QStringLiteral("tube lines: ") + at[xrd::Result::TubeLine].join(QStringLiteral(", "));
        if (at.contains(xrd::Result::TooStrong)) rest << QStringLiteral("stronger than predicted: ") + at[xrd::Result::TooStrong].join(QStringLiteral(", "));
        if (at.contains(xrd::Result::Unexplained)) rest << QStringLiteral("explained by no phase: ") + at[xrd::Result::Unexplained].join(QStringLiteral(", "));
        top += rest.isEmpty() ? QStringLiteral("<b>Peaks explained by phases present</b> all %1<br>").arg(r.pt.peaks.size())
                              : QStringLiteral("<b>Peaks explained by phases present</b> %1 of %2 · <span style='color:#d4a72c'>%3</span><br>")
                                    .arg(ok).arg(r.pt.peaks.size()).arg(rest.join(QStringLiteral("; ")));
    }
    for (const auto &b : r.basal)
        top += QStringLiteral("<b>Layer spacing</b> %1 Å%2<br>").arg(f(b.d001, 2), b.rational ? QString() : QStringLiteral(" (mean; no single repeat distance)"));
    // the scan picked under Scan, named, in every mode
    summary_->setHtml(readable(notOpenedHtml(notOpened_, allNotOpened_) + QStringLiteral("<p style='margin:0 0 6px 0'><b>%1</b></p>").arg(r.pt.scan.name.toHtmlEscaped())
                      + (top.isEmpty() ? QString() : QStringLiteral("<p>") + top + QStringLiteral("</p>"))
                      + html(r.findings, notesOpen_, refined && r.amounts.shown() ? QStringLiteral("<p style='margin:4px 0 2px 0'><b>Before the refinement</b> (from peak areas)</p>") + amountsHtml(r.amounts) : QString())));
}

void MainWindow::showMode() {
    const int m = modes_->currentRow();
    stack_->setCurrentIndex(m);
    const int k = scan_->currentIndex();
    if (m == 4) {   // all scans, normalised and stacked
        const Theme &th = Theme::current();
        QVector<Plot::Series> ser;
        for (int i = 0; i < scans_.size(); ++i) {
            Plot::Series s;
            double mx = 0;
            for (double c : scans_[i].counts) mx = std::max(mx, c);
            for (int j = 0; j < scans_[i].tth.size(); ++j) s.pts << QPointF(scans_[i].tth[j], i + scans_[i].counts[j] / std::max(mx, 1.0));
            s.color = th.series(i % 8), s.line = true, s.markers = false, s.label = scans_[i].name;
            ser << s;
        }
        plot_->setLabels(QStringLiteral("2θ (°), each scan at its own wavelength"), QStringLiteral("Intensity (each scan ÷ its highest point, stacked)"));
        const QString key = QStringLiteral(":compare:") + paths_.join(QLatin1Char('|'));
        if (plotted_ != key) plot_->resetView();   // the same scans: the zoom stays while another row or tab is picked
        plotted_ = key;
        plot_->setMark(NAN, QString());   // a peak mark belongs to one scan
        peaks_->clearSelection();
        plot_->setSeries(ser);
    } else {
        plot_->setLabels(QStringLiteral("2θ (°)"), QStringLiteral("Intensity (counts, as in the file)"));
        if (k >= 0 && k < results_.size()) plotScan(results_[k]);
    }
}

void MainWindow::fillPhases(const xrd::Result &r) {
    refine_->setEnabled(!rietBusy_ && !r.matches.isEmpty());
    phases_->setRowCount(r.matches.size());
    for (int c : {2, 3}) phases_->horizontalHeaderItem(c)->setTextAlignment(Qt::AlignRight | Qt::AlignVCenter);
    const QColor muted = Theme::current().muted;
    for (int i = 0; i < r.matches.size(); ++i) {
        const auto &m = r.matches[i];
        const QString verdict = m.verdict == xrd::Match::Present ? QStringLiteral("Present")
                              : !m.twinOf.isEmpty() ? QStringLiteral("Not decidable")
                              : m.verdict == xrd::Match::Possible ? QStringLiteral("Possible") : QStringLiteral("Not found");
        // Evidence: one answer to "is it there?", from everything the verdict uses; never at odds with it. The chance of
        // the line positions is corrected for the number of references tried (one of many fits well by luck more often)
        const double pc = std::min(1.0, m.chance * std::max<qsizetype>(1, r.matches.size()));
        const QString evidence = !m.twinOf.isEmpty() ? QStringLiteral("Lines shared")
                               : m.verdict == xrd::Match::Present ? (pc < 1e-3 ? QStringLiteral("Strong") : QStringLiteral("Some"))
                               : m.verdict == xrd::Match::Possible ? QStringLiteral("Weak") : QStringLiteral("None");
        const QString odds = pc >= 0.5 ? QStringLiteral("easily by chance")
                           : pc < 1e-6 ? QStringLiteral("less than 1 in a million by chance")
                                       : QStringLiteral("about 1 in %1 by chance").arg(QLocale().toString(qRound64(1 / pc)));
        QString tip = QStringLiteral("Lines on peaks: %1 of %2 (%3, allowing for the %4 references tried). Intensities: %5 of %6 lines agree.")
                          .arg(m.found).arg(m.lines).arg(odds).arg(r.matches.size()).arg(m.consistent).arg(m.peaksHit);
        if (!m.twinOf.isEmpty()) tip += QStringLiteral(" Its lines are those of %1, which explains them: it can be neither shown nor ruled out.").arg(m.twinOf);
        QString why, whyMol;
        const QString amount = r.amounts.cell(i, &why), mol = r.amounts.molCell(i, &whyMol);
        setRow(phases_, i, {m.cell.name, verdict, amount, mol, QStringLiteral("%1 of %2").arg(m.found).arg(m.lines),
                            evidence, QString::asprintf("%+.2f", m.shift), m.cell.source},
               m.verdict == xrd::Match::Present ? QColor() : muted);
        if (!m.cell.atoms.isEmpty()) {   // a structure: it can be refined; the phases found are ticked
            phases_->item(i, 0)->setFlags(phases_->item(i, 0)->flags() | Qt::ItemIsUserCheckable);
            phases_->item(i, 0)->setCheckState(m.verdict == xrd::Match::Present && m.twinOf.isEmpty() ? Qt::Checked : Qt::Unchecked);
        } else phases_->item(i, 0)->setFlags(phases_->item(i, 0)->flags() & ~Qt::ItemIsUserCheckable);   // (a new item is checkable)
        phases_->item(i, 0)->setToolTip(m.why + QStringLiteral("\nSource: ") + m.cell.source);
        phases_->item(i, 1)->setToolTip(m.why);
        phases_->item(i, 5)->setToolTip(tip);
        phases_->item(i, 3)->setToolTip(whyMol);
        phases_->item(i, 3)->setTextAlignment(Qt::AlignRight | Qt::AlignVCenter);
        phases_->item(i, 2)->setToolTip(why);
        phases_->item(i, 2)->setTextAlignment(Qt::AlignRight | Qt::AlignVCenter);
    }
}

void MainWindow::fillPeaks(const xrd::Result &r) {
    xrd::Options o;
    o.instFwhm = instUsed_ > 0 ? instUsed_ : NAN;
    QVector<QStringList> who(r.pt.peaks.size());
    for (const auto &m : r.matches)
        if (m.verdict != xrd::Match::Absent && m.twinOf.isEmpty())
            for (int i = 0; i < m.refl.size(); ++i)
                if (m.peakOf.value(i, -1) >= 0 && m.refl[i].intensity >= 2) {   // "NaCl (halite) 111, 200"
                    QStringList &w = who[m.peakOf[i]];
                    const QString hkl = QStringLiteral("%1%2%3").arg(m.refl[i].h).arg(m.refl[i].k).arg(m.refl[i].l);
                    const QString who0 = m.cell.name + (m.verdict == xrd::Match::Possible ? QStringLiteral(" (possible)") : QString());
                    if (!w.isEmpty() && w.last().startsWith(who0 + QLatin1Char(' '))) w.last() += QStringLiteral(", ") + hkl;
                    else w << who0 + QLatin1Char(' ') + hkl;
                }
    peaks_->setRowCount(r.pt.peaks.size());
    for (int i = 0; i < r.pt.peaks.size(); ++i) {
        const auto &p = r.pt.peaks[i];
        const auto z = xrd::scherrer(p, r.pt.l1, o.instFwhm);
        const int cls = i < r.peakClass.size() ? r.peakClass[i] : xrd::Result::Unexplained;
        const QString what = cls == xrd::Result::TubeLine ? QStringLiteral("tube line")
                           : who[i].isEmpty() ? cls == xrd::Result::TooStrong ? QStringLiteral("stronger than predicted") : (r.named ? QStringLiteral("not explained") : QStringLiteral("no references compared"))
                           : who[i].join(QStringLiteral("; ")) + (cls == xrd::Result::TooStrong ? QStringLiteral(" — stronger than predicted") : QString());
        setRow(peaks_, i, {what, f(p.tth, 3), f(p.d, 4), f(p.fwhm, 3), f(p.eta, 2),
                           f(p.height, 0), f(p.area, 0), std::isfinite(z.nm) ? (z.lowerLimit ? QStringLiteral("≥ ") : QString()) + f(z.nm, 0) : QStringLiteral("–")});
    }
}

void MainWindow::fillCells(const xrd::Result &r) {
    int n = 0;
    cells_->setRowCount(0);
    for (int i = 0; i < r.matches.size(); ++i) {
        const auto &m = r.matches[i];
        if (m.verdict == xrd::Match::Absent || !m.twinOf.isEmpty()) continue;
        const auto &c = r.cells[i];
        const auto &z = r.sizes[i];
        cells_->setRowCount(n + 1);
        // only the parameters the crystal system leaves free
        QString cell = QStringLiteral("–");
        if (c.ok) {
            const QString sys = m.cell.system;
            QStringList p{QStringLiteral("a ") + withErr(c.a, c.sa, 4)};
            if (sys == QLatin1String("orthorhombic") || sys == QLatin1String("monoclinic") || sys == QLatin1String("triclinic"))
                p << QStringLiteral("b ") + withErr(c.b, c.sb, 4);
            if (sys != QLatin1String("cubic") && sys != QLatin1String("rhombohedral")) p << QStringLiteral("c ") + withErr(c.c, c.sc, 4);
            if (sys == QLatin1String("rhombohedral") || sys == QLatin1String("triclinic")) p << QStringLiteral("α ") + f(c.alpha, 2);
            if (sys == QLatin1String("monoclinic")) {   // the one free angle: as in the refinement, from the reference
                const auto &rc = m.cell;
                if (std::abs(rc.alpha - 90) > 1e-3) p << QStringLiteral("α ") + f(c.alpha, 2);
                else if (std::abs(rc.gamma - 90) > 1e-3) p << QStringLiteral("γ ") + f(c.gamma, 2);
                else p << QStringLiteral("β ") + f(c.beta, 2);
            }
            if (sys == QLatin1String("triclinic")) p << QStringLiteral("β ") + f(c.beta, 2);
            if (sys == QLatin1String("triclinic")) p << QStringLiteral("γ ") + f(c.gamma, 2);
            for (int k = 0; p.size() > 3 && k + 3 < p.size(); ) p[k] += QStringLiteral(", ") + p.takeAt(3), ++k;   // three lines at most
            cell = p.join(QLatin1Char('\n'));
        }
        setRow(cells_, n, {m.cell.name, cell, c.ok ? withErr(c.volume, c.svolume, 2) : QStringLiteral("–"),
                           QString::number(c.used), f(c.rms, 4),
                           std::isfinite(z.scherrerNm) ? (z.lowerLimit ? QStringLiteral("≥ ") : QString()) + f(z.scherrerNm, 0) : QStringLiteral("–"),
                           z.whR2 > 0.8 ? f(z.whNm, 0) : QStringLiteral("–"), z.whR2 > 0.8 ? f(100 * z.whStrain, 3) : QStringLiteral("–")});
        cells_->setRowHeight(n, cells_->verticalHeader()->defaultSectionSize() * (cell.contains(QLatin1Char('\n')) ? 2 : 1));   // a, b and c under each other
        if (!c.ok) cells_->item(n, 1)->setToolTip(c.why);
        cells_->item(n, 1)->setTextAlignment(Qt::AlignLeft | Qt::AlignVCenter);
        cells_->horizontalHeaderItem(1)->setTextAlignment(Qt::AlignLeft | Qt::AlignVCenter);
        ++n;
    }
}

void MainWindow::fillLayers(const xrd::Result &r) {
    layers_->clearSpans();
    if (r.basal.isEmpty()) {   // say so rather than show an empty table
        layers_->setRowCount(1);
        setRow(layers_, 0, {QStringLiteral("No layer series (00l) beyond the lines of the phases found"), QString(), QString(), QString(), QString()});
        layers_->setSpan(0, 0, 1, layers_->columnCount());
        layers_->item(0, 0)->setForeground(palette().color(QPalette::PlaceholderText));
        return;
    }
    layers_->setRowCount(r.basal.size());
    for (int i = 0; i < r.basal.size(); ++i) {
        const auto &b = r.basal[i];
        QStringList o;
        for (int l : b.orders) o << QString::number(l);
        setRow(layers_, i, {b.rational ? QStringLiteral("One repeat distance (rational)") : QStringLiteral("No single repeat distance (not rational): mixed layers, or a line that does not belong"),
                            withErr(b.d001, b.sigma, 3), o.join(QStringLiteral(", ")), f(b.cv, 2), f(b.chi2, 1)});
    }
}

void MainWindow::fillCompare() {
    compare_->setRowCount(results_.size());
    for (int i = 0; i < results_.size(); ++i) {
        QStringList present;
        for (const auto &m : results_[i].matches) if (m.verdict == xrd::Match::Present) present << m.cell.name;
        QStringList at, strong;   // where, not how many
        const auto &R = results_[i];
        for (int k = 0; k < R.pt.peaks.size() && k < R.peakClass.size(); ++k)
            if (R.peakClass[k] == xrd::Result::Unexplained) at << f(R.pt.peaks[k].tth, 2) + QStringLiteral("°");
            else if (R.peakClass[k] == xrd::Result::TooStrong) strong << f(R.pt.peaks[k].tth, 2) + QStringLiteral("°");
        QString left = !R.named ? QStringLiteral("no references compared") : at.isEmpty() ? QStringLiteral("none") : at.join(QStringLiteral(", "));
        if (!strong.isEmpty()) left += QStringLiteral("; stronger than predicted: ") + strong.join(QStringLiteral(", "));
        const QString v = R.verdict();
        const bool counted = R.named && std::isfinite(R.assigned) && v != QLatin1String("Not reportable") && v != QLatin1String("Phases not identified");
        const QString share = !counted ? R.answer() : f(100 * R.assigned, 0) + (v == QLatin1String("Usable, with care") ? QStringLiteral(" %; read the warnings") : QStringLiteral(" %"));
        setRow(compare_, i, {results_[i].pt.scan.name, share, present.join(QStringLiteral(", ")),
                             left});
    }
    compare_->resizeColumnToContents(3);
    compare_->setColumnWidth(3, std::min(compare_->columnWidth(3), 230));   // long lists: the rest on hover
    if (scan_->currentIndex() >= 0 && scan_->currentIndex() < compare_->rowCount()) {   // the picked scan's row stays marked
        const QSignalBlocker b(compare_);
        compare_->selectRow(scan_->currentIndex());
    }
}

void MainWindow::saveReport() {
    const QString fn = QFileDialog::getSaveFileName(this, QStringLiteral("Save report"), QSettings().value("dir").toString() + QStringLiteral("/xrd-report.txt"),
                                                    QStringLiteral("Text (*.txt)"));
    if (fn.isEmpty()) return;
    QString why;
    status_->setText(saveReportTo(fn, &why) ? QStringLiteral("Report saved: ") + fn : QStringLiteral("Not saved: ") + why);
}

QString MainWindow::report() const {
    xrd::Options o;   // the width the results were computed with, not one typed since
    o.instFwhm = instUsed_ > 0 ? instUsed_ : NAN;
    return xrd::reportHead(o) + xrd::reportText(results_, o);
}

bool MainWindow::saveReportTo(const QString &file, QString *why) {
    QSaveFile out(file);
    if (out.open(QIODevice::WriteOnly | QIODevice::Text)) {
        const QByteArray t = report().toUtf8();
        if (out.write(t) == t.size() && out.commit()) return true;
    }
    *why = out.errorString();
    return false;
}

void MainWindow::useReferences(const QList<int> &rows, bool on) {
    {
        const QSignalBlocker b(refList_);
        for (int k : rows) {
            auto *it = refList_->item(k);
            it->setCheckState(on ? Qt::Checked : Qt::Unchecked);
            const QString key = it->data(Qt::UserRole).toString();
            if (on) off_.remove(key); else off_.insert(key);
        }
    }
    QSettings().setValue("refsOff", QStringList(off_.cbegin(), off_.cend()));
    analyse();
}

CodDialog *MainWindow::openSearch() {
    auto *d = new CodDialog(this);
    d->setAttribute(Qt::WA_DeleteOnClose);
    connect(d, &QDialog::accepted, this, [this, d] { addReferences(d->files()); });
    d->open();
    return d;
}

void MainWindow::help(bool methods) {
    auto *dialog = new QDialog(this);   // open(), not exec(): the window goes on answering commands
    QDialog &d = *dialog;
    d.setAttribute(Qt::WA_DeleteOnClose);
    d.setWindowTitle(methods ? QStringLiteral("Methods and references") : QStringLiteral("Instructions"));
    d.resize(760, 620);
    auto *l = new QVBoxLayout(&d);
    auto *t = new QTextBrowser(&d);
    t->setOpenExternalLinks(true);
    t->setProperty("commands", "help");
    helpText_ = t;
    QFile h(methods ? QStringLiteral(":/help/methods.html") : QStringLiteral(":/help/instructions.html"));
    t->setHtml(h.open(QIODevice::ReadOnly) ? QString::fromUtf8(h.readAll()) : QString());
    l->addWidget(t);
    auto *bb = new QDialogButtonBox(QDialogButtonBox::Close, &d);
    connect(bb, &QDialogButtonBox::rejected, &d, &QDialog::reject);
    bb->button(QDialogButtonBox::Close)->setProperty("commands", "close");
    l->addWidget(bb);
    d.open();
}

void MainWindow::about() {
    auto *box = new QMessageBox(QMessageBox::NoIcon, QStringLiteral("About LibreXRD"),
                       QStringLiteral("<h3>LibreXRD %1</h3><p>Powder X-ray diffraction: analysis only, no instrument control.</p>"
                                      "<p>Reads diffraction scans (.brml, .raw, .xrdml, .xy) and finds the phases, cells, crystallite sizes and "
                                      "layer spacings, with a plain verdict and what to do.</p>"
                                      "<p>Built-in structures from the Crystallography Open Database (CC0).</p>"
                                      "<p>C. André Ohlin, Umeå University</p><p>MIT licence · github.com/ohlincha/librexrd</p>")
                           .arg(QStringLiteral(LIBREXRD_VERSION)), QMessageBox::Ok, this);
    box->setAttribute(Qt::WA_DeleteOnClose);
    box->setIconPixmap(windowIcon().pixmap(64, 64));
    box->button(QMessageBox::Ok)->setProperty("commands", "close");
    box->open();
}

void MainWindow::changeEvent(QEvent *e) {
    QMainWindow::changeEvent(e);
    // the plot and tables carry colours of the theme they were drawn in; one rebuild per theme change
    if ((e->type() == QEvent::PaletteChange || e->type() == QEvent::StyleChange) && scan_ && !refreshPending_) {
        refreshPending_ = true;
        QTimer::singleShot(0, this, [this] {
            refreshPending_ = false;
            if (!busy_) showScan(scan_->currentIndex());   // else the analysis shows it when done
        });
    }
}

void MainWindow::dragEnterEvent(QDragEnterEvent *e) {
    if (e->mimeData()->hasUrls()) e->acceptProposedAction();
}

void MainWindow::dropEvent(QDropEvent *e) {
    QStringList scans, refs;
    for (const QUrl &u : e->mimeData()->urls()) {
        const QString p = u.toLocalFile();
        (p.endsWith(QLatin1String(".cif"), Qt::CaseInsensitive) || p.endsWith(QLatin1String(".dif"), Qt::CaseInsensitive) ? refs : scans) << p;
    }
    if (!refs.isEmpty()) addReferences(refs);
    if (!scans.isEmpty()) openFiles(scans);
}

void MainWindow::refine() {
    const int k = scan_->currentIndex();
    if (rietBusy_ || k < 0 || k >= results_.size()) return;
    const xrd::Result &r = results_[k];
    QVector<xrd::Phase> ph, others;
    double zero = 0;
    QStringList foil;
    QVector<xrd::Phase> reference;   // the structure files as read: the cell range is measured from them
    const QVector<xrd::Phase> inUse = referencesInUse();
    for (int i = 0; i < r.matches.size() && i < phases_->rowCount(); ++i)
        if (phases_->item(i, 0) && phases_->item(i, 0)->checkState() == Qt::Checked && !r.matches[i].cell.atoms.isEmpty()) {
            ph << r.matches[i].cell;
            reference << r.matches[i].cell;
            for (const xrd::Phase &q : inUse)
                if (q.name == r.matches[i].cell.name && q.source == r.matches[i].cell.source) { reference.last() = q; break; }
            if (r.matches[i].texFamily == 4) foil << r.matches[i].cell.name;
            if (r.matches[i].verdict == xrd::Match::Present) zero = r.matches[i].shift;
        } else if (!r.matches[i].cell.atoms.isEmpty()) others << r.matches[i].cell;
    if (ph.isEmpty()) {   // nothing to refine: an earlier result is no longer the answer to what is ticked
        const bool shown = rietScan_ == k;
        rietScan_ = -1, riet_ = xrd::Rietveld();
        rietDetails_->clear(), rietTabs_->setTabEnabled(2, false);
        rietText_->setHtml(QStringLiteral("<p>Tick at least one phase with a crystal structure in the table.</p>"));
        rietTabs_->setTabEnabled(1, true), rietTabs_->setCurrentIndex(1);
        if (shown) plotScan(r), fillSummary(k);
        return;
    }
    xrd::RietveldOptions o;
    o.zero = zero, o.foil = foil, o.reference = reference;
    {   // the same monochromator as the amounts from peak areas
        xrd::Options a;
        a.mono = xrd::Options::Mono(mono_->currentIndex());
        o.monochromator = xrd::monochromatorUsed(a, r.pt.scan, r.pt.l1, &o.monochromatorNote);
    }
    rietBusy_ = true;
    refine_->setEnabled(false);
    refine_->setText(QStringLiteral("Refining…"));
    auto res = std::make_shared<xrd::Rietveld>();
    const xrd::Pattern pt = r.pt;
    const quint64 gen = rietGen_;
    const QString path = paths_.value(k);
    QThread *t = QThread::create([res, pt, ph, others, o] { *res = xrd::refineRietveld(pt, ph, o); xrd::rietveldMissing(res.get(), pt, others, o.monochromator); });
    connect(t, &QThread::finished, this, [this, res, k, t, gen, path] {
        t->deleteLater();
        // only into the analysis and scan it was started on: a new analysis, or another scan at this place, drops it; a
        // dropped worker leaves the busy state and the button to the window (and to a newer worker)
        if (gen != rietGen_) return;
        rietBusy_ = false;
        refine_->setText(QStringLiteral("Refine ticked phases"));
        const int now = scan_->currentIndex();
        refine_->setEnabled(now >= 0 && now < results_.size() && !results_[now].matches.isEmpty());
        if (k >= results_.size() || paths_.value(k) != path) return;
        riet_ = *res, rietScan_ = k;
        showRefinement();
        emit refined();
    });
    t->start();
}

void MainWindow::showRefinement() {
    const xrd::Rietveld &R = riet_;
    const auto num = [](double v, double e) {   // value ± error, both to the error's first significant digit (two when it starts with 1)
        if (!std::isfinite(v)) return QStringLiteral("n/a");
        if (!std::isfinite(e)) return QLocale().toString(v, 'f', 2) + QStringLiteral(" (no ±)");   // no uncertainty available
        if (e <= 0) return QLocale().toString(v, 'f', 2);
        const int d = std::clamp(int(std::ceil(-std::log10(e))) + (e * std::pow(10, std::ceil(-std::log10(e))) < 2 ? 1 : 0), 0, 6);
        return QStringLiteral("%1 ± %2").arg(QLocale().toString(v, 'f', d), QLocale().toString(e, 'f', d));
    };
    QString h;
    if (!R.ok) h = QStringLiteral("<p><b>No refinement.</b> %1</p>").arg(R.error.toHtmlEscaped());
    else {   // short enough to fit without scrolling: the table, the fit in words, the remarks; R values under Refinement details
        const QVector<double> mol = rietMol(R);
        h += QStringLiteral("<table cellspacing='0' cellpadding='2'>"
                            "<tr><td><b>Phase</b></td><td align='right'><b>wt%</b></td><td align='right'><b>mol%</b></td><td>&nbsp;&nbsp;<b>Cell (Å)</b></td></tr>");
        for (int i = 0; i < R.phases.size(); ++i) {
            const auto &p = R.phases[i];
            QString cell = QStringLiteral("a %1").arg(num(p.a, p.sa));
            if (std::abs(p.c - p.a) > 1e-6) cell += QStringLiteral(", c %1").arg(num(p.c, p.sc));
            if (std::abs(p.b - p.a) > 1e-6) cell = QStringLiteral("a %1, b %2, c %3").arg(num(p.a, p.sa), num(p.b, p.sb), num(p.c, p.sc));
            h += QStringLiteral("<tr><td>%1</td><td align='right'>%2</td><td align='right'>%3</td><td>&nbsp;&nbsp;%4</td></tr>")
                     .arg(p.name.toHtmlEscaped(), num(p.wt, p.uWt), std::isfinite(mol[i]) ? QLocale().toString(mol[i], 'f', 1) : QStringLiteral("–"), cell);
        }
        h += QStringLiteral("</table>");
        const QString fit = !R.converged ? QStringLiteral("The fit did not settle: treat the numbers as rough.")
                          : R.gof < 1.5 ? QStringLiteral("The fit describes the scan (differences close to the counting noise).")
                          : R.gof < 2.5 ? QStringLiteral("Small systematic differences (curve under the plot).")
                                        : QStringLiteral("Part of the scan is missed: see the curve under the plot (a phase not ticked, texture, an amorphous hump).");
        h += QStringLiteral("<p style='margin:4px 0 2px 0'>%1 Amounts: wt% of the phases refined; ± (1 σ) includes sample and structure errors.%2</p>")
                 .arg(fit, R.monochromator.isEmpty() ? QString() : QLatin1Char(' ') + R.monochromator.toHtmlEscaped());
        for (const auto &w : R.warnings)
            h += QStringLiteral("<p style='margin:2px 0 0 0; color:#d4a72c'>%1%2 <i>%3</i></p>")
                     .arg(w.phase.isEmpty() || w.what.startsWith(w.phase) ? QString() : w.phase.toHtmlEscaped() + QStringLiteral(": "), w.what.toHtmlEscaped(), w.todo.toHtmlEscaped());
        if (!R.skipped.isEmpty()) h += QStringLiteral("<p style='margin:2px 0 0 0'>Not refined: %1</p>").arg(R.skipped.join(QStringLiteral("; ")).toHtmlEscaped());
    }
    rietText_->setHtml(h);
    rietTabs_->setTabEnabled(1, true), rietTabs_->setCurrentIndex(1);
    QString d = R.ok ? QStringLiteral("<p><b>Fit</b> Rwp %1 %, Rexp %2 %, GOF %3 (%4 points, %5 parameters)</p>").arg(R.rwp, 0, 'f', 2).arg(R.rexp, 0, 'f', 2).arg(R.gof, 0, 'f', 2).arg(R.points).arg(R.parameters) : QString();
    if (R.ok) {
        d += QStringLiteral("<p><b>Amounts</b> wt% ± realistic (± counting statistics alone): ");
        QStringList a;
        for (const auto &p : R.phases) a << QStringLiteral("%1 %2 (± %3)").arg(p.name.toHtmlEscaped(), std::isfinite(p.wt) ? QString::number(p.wt, 'f', 2) : QStringLiteral("n/a"),
                                                                    std::isfinite(p.sWt) ? QString::number(p.sWt, 'f', 2) : QStringLiteral("n/a"));
        d += a.join(QStringLiteral("; ")) + QStringLiteral(". Realistic = √(statistical² + %1²).</p>").arg(xrd::kAmountFloor, 0, 'f', 1);
    }
    d += QStringLiteral("<p><b>Steps</b></p><ol>");
    for (const auto &st : R.steps) d += QStringLiteral("<li>%1</li>").arg(st.toHtmlEscaped());
    d += QStringLiteral("</ol><p><b>Parameters</b> (refined: value ± error; fixed: value)</p><table cellspacing='0' cellpadding='1'>");
    for (const auto &p : R.params)
        d += QStringLiteral("<tr><td>%1</td><td align='right'>%2</td><td>%3</td></tr>").arg(p.name.toHtmlEscaped(),
                 p.refined ? num(p.value, p.esd) : QString::number(p.value, 'g', 6), p.atBound ? QStringLiteral("at its limit") : p.refined ? QString() : QStringLiteral("fixed"));
    d += QStringLiteral("</table><p>Atomic positions, occupancies and B are those of the structure files (not refined). "
                        "ESDs multiplied by %1 (Bérar &amp; Lelann).</p>").arg(R.esdFactor, 0, 'f', 2);
    rietDetails_->setHtml(d);
    rietTabs_->setTabEnabled(2, R.ok);
    const int k = scan_->currentIndex();
    if (k == rietScan_ && k >= 0 && k < results_.size()) plotScan(results_[k]), fillSummary(k);
}
