#include <QApplication>
#include <QListWidget>
#include <QMimeData>
#include <QDrag>
#include <QMouseEvent>
#include <QUrl>
#include <QStringList>
#include <QVBoxLayout>
#include <QLabel>
#include <QFileInfo>

class DragList : public QListWidget {
 public:
    explicit DragList(QWidget* parent = nullptr) : QListWidget(parent) {}
    QPoint press_pos_;
    bool dragging_started_ = false;
 protected:
    void mousePressEvent(QMouseEvent* e) override {
        press_pos_ = e->pos();
        dragging_started_ = false;
        QListWidget::mousePressEvent(e);
    }
    void mouseMoveEvent(QMouseEvent* e) override {
        if (!(e->buttons() & Qt::LeftButton)) return;
        if ((e->pos() - press_pos_).manhattanLength() < 12) return;
        if (dragging_started_) return;
        dragging_started_ = true;
        QMimeData* mime = new QMimeData();
        QList<QUrl> urls;
        QList<QListWidgetItem*> items = selectedItems();
        if (items.isEmpty()) items = findItems(QStringLiteral("*"), Qt::MatchWildcard);
        for (QListWidgetItem* item : items) {
            urls << QUrl(QStringLiteral("file://") + item->data(Qt::UserRole).toString());
        }
        QStringList texts;
        for (const QUrl& u : urls) texts << u.toString();
        mime->setUrls(urls);
        mime->setText(texts.join(QChar(10)));
        QDrag* drag = new QDrag(this);
        drag->setMimeData(mime);
        drag->exec(Qt::CopyAction);
    }
};

int main(int argc, char** argv) {
    QApplication app(argc, argv);
    QWidget w;
    w.setWindowTitle(QStringLiteral("drag-source"));
    QVBoxLayout* lay = new QVBoxLayout(&w);
    QLabel* hint = new QLabel(QStringLiteral("Перетащите файл(ы) в окно xrdtoolkit; если ничего не выбрано — перетаскивается всё."), &w);
    hint->setWordWrap(true);
    lay->addWidget(hint);
    DragList* list = new DragList(&w);
    list->setSelectionMode(QAbstractItemView::ExtendedSelection);
    lay->addWidget(list);
    for (int i = 1; i < argc; ++i) {
        QFileInfo info(QString::fromLocal8Bit(argv[i]));
        QListWidgetItem* item = new QListWidgetItem(info.fileName(), list);
        item->setData(Qt::UserRole, info.absoluteFilePath());
    }
    list->resize(460, 340);
    w.show();
    return app.exec();
}