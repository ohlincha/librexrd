#include "gui/coddialog.h"

#include "core/cod.h"
#include "core/phase.h"

#include <QCoreApplication>
#include <QDialogButtonBox>
#include <QDir>
#include <QFile>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QLineEdit>
#include <QNetworkAccessManager>
#include <QNetworkReply>
#include <QNetworkRequest>
#include <QPushButton>
#include <QSaveFile>
#include <QTableWidget>
#include <QVBoxLayout>
#include <cmath>
#include <memory>

namespace {
constexpr qint64 kMaxList = 40 << 20, kMaxCif = 20 << 20;
constexpr int kMaxRows = 500, kMaxAdd = 50;

QNetworkRequest request(const QString &url) {
    QNetworkRequest r{QUrl(url)};
    r.setHeader(QNetworkRequest::UserAgentHeader, QStringLiteral("LibreXRD"));
    r.setAttribute(QNetworkRequest::RedirectPolicyAttribute, QNetworkRequest::NoLessSafeRedirectPolicy);
    r.setTransferTimeout(15000);
    return r;
}

// the answer as it comes in, never more than max bytes
std::shared_ptr<QByteArray> collect(QNetworkReply *r, qint64 max) {
    auto body = std::make_shared<QByteArray>();
    r->setReadBufferSize(1 << 20);
    auto take = [r, body, max] {
        *body += r->read(max + 1 - body->size());
        if (body->size() > max) r->abort();
    };
    QObject::connect(r, &QNetworkReply::readyRead, r, take);
    QObject::connect(r, &QNetworkReply::finished, r, [r, take] { if (r->error() == QNetworkReply::NoError) take(); });
    return body;
}

// is this CIF the entry asked for?
bool isEntry(const QByteArray &cif, const QString &id, QString *error) {
    QVector<xrd::Phase> p;
    if (!xrd::parseCif(QString::fromUtf8(cif), &p, error)) return false;
    for (const auto &x : p) if (x.source == QStringLiteral("COD ") + id) return true;
    if (error) *error = QStringLiteral("another entry came back");
    return false;
}

QString cell(const xrd::CodEntry &e) {
    auto n = [](double v) { return QString::number(v, 'f', 3); };
    const bool ab = std::abs(e.b - e.a) <= 1e-4, ac = std::abs(e.c - e.a) <= 1e-4;   // equal axes once, by name
    QStringList l{(ab && ac ? QStringLiteral("a = b = c ") : ab ? QStringLiteral("a = b ") : ac ? QStringLiteral("a = c ") : QStringLiteral("a ")) + n(e.a)};
    if (!ab) l << QStringLiteral("b ") + n(e.b);
    if (!ac) l << QStringLiteral("c ") + n(e.c);
    QString s = l.join(QStringLiteral(", "));
    QStringList ang;
    for (const auto &x : {qMakePair(QStringLiteral("α"), e.alpha), qMakePair(QStringLiteral("β"), e.beta), qMakePair(QStringLiteral("γ"), e.gamma)})
        if (x.second > 0 && std::abs(x.second - 90) > 1e-3) ang << x.first + QLatin1Char(' ') + QString::number(x.second, 'f', std::abs(x.second - 120) < 1e-3 ? 0 : 1);
    return ang.isEmpty() ? s : s + QStringLiteral("; ") + ang.join(QStringLiteral(", "));
}
}  // namespace

CodDialog::CodDialog(QWidget *parent) : QDialog(parent), net_(new QNetworkAccessManager(this)) {
    setWindowTitle(QStringLiteral("Search the Crystallography Open Database (COD)"));
    auto *v = new QVBoxLayout(this);
    auto *row = new QHBoxLayout;
    text_ = new QLineEdit(this);
    text_->setPlaceholderText(QStringLiteral("LiFePO4, or elements: Li Ni Mn Co O, or a name: hematite"));
    find_ = new QPushButton(QStringLiteral("Search"), this);
    find_->setDefault(true);
    row->addWidget(text_, 1);
    row->addWidget(find_);
    v->addLayout(row);
    list_ = new QTableWidget(0, 5, this);
    list_->setHorizontalHeaderLabels({QStringLiteral("Formula"), QStringLiteral("Name"), QStringLiteral("Space group"), QStringLiteral("Cell (Å; angles °)"), QStringLiteral("Published in")});
    list_->setSelectionBehavior(QAbstractItemView::SelectRows);
    list_->setSelectionMode(QAbstractItemView::ExtendedSelection);
    list_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    list_->verticalHeader()->setVisible(false);
    list_->setShowGrid(false);
    list_->setWordWrap(false);
    list_->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    list_->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);
    list_->horizontalHeader()->setSectionResizeMode(2, QHeaderView::ResizeToContents);
    v->addWidget(list_, 1);
    status_ = new QLabel(QStringLiteral("Search asks crystallography.net over the internet; nothing is sent before you press it."), this);
    status_->setWordWrap(true);
    v->addWidget(status_);
    auto *bb = new QDialogButtonBox(QDialogButtonBox::Close, this);
    add_ = bb->addButton(QStringLiteral("Add as references"), QDialogButtonBox::ActionRole);
    add_->setAutoDefault(false);
    add_->setEnabled(false);
    v->addWidget(bb);
    for (QObject *o : {static_cast<QObject *>(text_), static_cast<QObject *>(find_), static_cast<QObject *>(list_), static_cast<QObject *>(add_)}) o->setProperty("commands", "search");
    bb->button(QDialogButtonBox::Close)->setProperty("commands", "close");
    connect(bb, &QDialogButtonBox::rejected, this, &QDialog::reject);
    connect(find_, &QPushButton::clicked, this, &CodDialog::search);
    connect(list_, &QTableWidget::itemSelectionChanged, this, [this] { add_->setEnabled(!reply_ && !list_->selectionModel()->selectedRows().isEmpty()); });
    auto take = [this] {
        QStringList ids;
        for (const auto &i : list_->selectionModel()->selectedRows()) ids << list_->item(i.row(), 0)->data(Qt::UserRole).toString();
        fetch(ids);
    };
    connect(add_, &QPushButton::clicked, this, take);
    connect(list_, &QTableWidget::cellDoubleClicked, this, take);
    resize(900, 520);
}

CodDialog::~CodDialog() {
    if (reply_) {
        reply_->disconnect(this);
        reply_->abort();
    }
}

void CodDialog::searchFor(const QString &text) {
    text_->setText(text);
    search();
}

void CodDialog::done(int r) {
    if (reply_) {   // closed while something was under way
        reply_->disconnect(this);
        reply_->abort();
        reply_->deleteLater();
        reply_ = nullptr;
    }
    if (r == QDialog::Rejected && !files_.isEmpty()) r = QDialog::Accepted;   // what was fetched is used
    emit idle();
    QDialog::done(r);
}

void CodDialog::busy(bool on, const QString &text) {
    find_->setEnabled(!on);
    text_->setEnabled(!on);
    add_->setEnabled(!on && !list_->selectionModel()->selectedRows().isEmpty());
    status_->setText(text);
    if (!on) emit idle();
}

void CodDialog::search() {
    if (reply_) return;
    QString why;
    query_ = xrd::codQuery(text_->text(), &why);
    if (query_.isEmpty()) return status_->setText(why);
    list_->setRowCount(0);
    ask(0);
}

void CodDialog::ask(int server) {
    busy(true, server ? QStringLiteral("The main server does not answer; trying the other…") : QStringLiteral("Searching…"));
    QNetworkReply *r = reply_ = net_->get(request(xrd::codServers()[server] + QStringLiteral("result.php?") + query_));
    auto body = collect(r, kMaxList);
    connect(r, &QNetworkReply::finished, this, [this, r, server, body] {
        reply_ = nullptr;
        r->deleteLater();
        QVector<xrd::CodEntry> found;
        QString err = body->size() > kMaxList ? QStringLiteral("the answer is too large") : r->error() == QNetworkReply::NoError ? QString() : r->errorString();
        if (!err.isEmpty() || !xrd::parseCodList(*body, &found, &err)) {
            if (server + 1 < xrd::codServers().size()) return ask(server + 1);
            return busy(false, QStringLiteral("The database could not be reached: %1").arg(err));
        }
        showFound(found);
    });
}

void CodDialog::showFound(const QVector<xrd::CodEntry> &found) {
    const int n = std::min(int(found.size()), kMaxRows);
    list_->setRowCount(n);
    for (int i = 0; i < n; ++i) {
        const xrd::CodEntry &e = found[i];
        const QStringList c{e.formula, e.name, e.spaceGroup, cell(e), e.reference + (e.temperature > 0 && std::abs(e.temperature - 295) > 15 ? QStringLiteral(", measured at %1 K").arg(e.temperature, 0, 'f', 0) : QString())
                                                                                + (e.flagged ? QStringLiteral(" · marked as faulty by the COD") : QString())};
        for (int j = 0; j < c.size(); ++j) {
            auto *it = new QTableWidgetItem(c[j]);
            it->setToolTip(c[j] + QStringLiteral("\nCOD ") + e.id);
            if (e.flagged) it->setForeground(palette().placeholderText());
            list_->setItem(i, j, it);
        }
        list_->item(i, 0)->setData(Qt::UserRole, e.id);
    }
    busy(false, found.isEmpty() ? QStringLiteral("Nothing found.")
                : found.size() > n ? QStringLiteral("%1 found, the first %2 shown: add an element to narrow the search.").arg(found.size()).arg(n)
                                   : QStringLiteral("%1 found. Pick one or more (Ctrl-click).").arg(n));
}

void CodDialog::fetch(const QStringList &ids) {
    if (reply_ || ids.isEmpty()) return;
    if (ids.size() > kMaxAdd) return status_->setText(QStringLiteral("At most %1 at a time.").arg(kMaxAdd));
    queue_ = ids;
    failed_.clear();
    fetchNext(0);
}

void CodDialog::fetchNext(int server) {
    if (queue_.isEmpty()) {
        if (failed_.isEmpty()) return accept();
        return busy(false, QStringLiteral("Not added: %1").arg(failed_.join(QStringLiteral("; "))));
    }
    const QString id = queue_.first(), to = xrd::codFolder() + QLatin1Char('/') + id + QStringLiteral(".cif");
    if (!xrd::codIdValid(id)) {
        queue_.removeFirst();
        return fetchNext(0);
    }
    if (QFile old(to); old.open(QIODevice::ReadOnly) && isEntry(old.read(kMaxCif), id, nullptr)) {   // fetched before
        files_ << to;
        queue_.removeFirst();
        return fetchNext(0);
    }
    busy(true, QStringLiteral("Fetching %1…").arg(id));
    QNetworkReply *r = reply_ = net_->get(request(xrd::codServers()[server] + id + QStringLiteral(".cif")));
    auto body = collect(r, kMaxCif);
    connect(r, &QNetworkReply::finished, this, [this, r, server, id, to, body] {
        reply_ = nullptr;
        r->deleteLater();
        const QByteArray data = *body;
        QString err = body->size() > kMaxCif ? QStringLiteral("the file is too large") : r->error() == QNetworkReply::NoError ? QString() : r->errorString();
        const bool got = err.isEmpty();
        if (got && isEntry(data, id, &err)) {
            QDir().mkpath(xrd::codFolder());
            QSaveFile f(to);
            if (f.open(QIODevice::WriteOnly) && f.write(data) == data.size() && f.commit()) files_ << to, err.clear();
            else err = f.errorString();
        } else if (!got && server + 1 < xrd::codServers().size()) {
            return fetchNext(server + 1);
        } else if (err.isEmpty()) {
            err = QStringLiteral("no structure in the file");
        }
        if (!err.isEmpty()) failed_ << QStringLiteral("%1 (%2)").arg(id, err);
        queue_.removeFirst();
        fetchNext(0);
    });
}
