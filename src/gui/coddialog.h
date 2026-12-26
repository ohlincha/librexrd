#pragma once
// Find structures in the Crystallography Open Database and fetch the chosen ones as CIFs. Shared with LibreMaterials.
#include "core/cod.h"

#include <QDialog>
#include <QStringList>

class QLabel;
class QLineEdit;
class QNetworkAccessManager;
class QNetworkReply;
class QPushButton;
class QTableWidget;

class CodDialog : public QDialog {
    Q_OBJECT
public:
    explicit CodDialog(QWidget *parent = nullptr);
    ~CodDialog() override;
    QStringList files() const { return files_; }   // the CIFs fetched (accepted dialog)
    void searchFor(const QString &text);

    void showFound(const QVector<xrd::CodEntry> &found);   // the list, as after a search

signals:
    void idle();   // the database answered, or gave none

private:
    friend class Remote;
    void search();
    void ask(int server);
    void fetch(const QStringList &ids);
    void fetchNext(int server);
    void busy(bool on, const QString &text);
    void done(int r) override;

    QNetworkAccessManager *net_;
    QNetworkReply *reply_ = nullptr;
    QLineEdit *text_;
    QPushButton *find_, *add_;
    QTableWidget *list_;
    QLabel *status_;
    QString query_;
    QStringList queue_, files_, failed_;
};
