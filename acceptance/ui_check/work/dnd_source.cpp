// Тестовый помощник для проверки перетаскивания файлов в окно xrdtoolkit.
// Это НЕ часть проекта: маленькое окно со списком файлов, из которого
// файлы перетаскиваются в другое окно обычным жестом мыши (XDND).
//
// Сборка:
//   g++ -fPIC -std=c++17 dnd_source.cpp -o dnd_source $(pkg-config --cflags --libs Qt5Widgets)
//
// Запуск:
//   ./dnd_source <файл1> <файл2> ...
//
// Окно показывает список файлов. Щелчок по элементу выбирает его,
// перетаскивание (press + move) запускает перенос выбранных файлов.

#include <QApplication>
#include <QDrag>
#include <QFileInfo>
#include <QLabel>
#include <QListWidget>
#include <QMimeData>
#include <QMouseEvent>
#include <QPoint>
#include <QStringList>
#include <QUrl>
#include <QVBoxLayout>
#include <QWidget>

namespace {

class ListWidget : public QListWidget {
 public:
  explicit ListWidget(QWidget* parent = nullptr) : QListWidget(parent) {
    setSelectionMode(QAbstractItemView::ExtendedSelection);
    setDragEnabled(true);
    setDragDropMode(QAbstractItemView::DragOnly);
  }

  void mousePressEvent(QMouseEvent* event) override {
    QListWidget::mousePressEvent(event);
    press_pos_ = event->pos();
    dragging_ = false;
  }

  void mouseMoveEvent(QMouseEvent* event) override {
    if (!(event->buttons() & Qt::LeftButton)) return;
    if (!dragging_ && (event->pos() - press_pos_).manhattanLength() > 12) {
      dragging_ = true;
      startDrag();
    }
  }

 private:
  void startDrag() {
    QList<QString> files;
    for (QListWidgetItem* item : selectedItems()) {
      files << item->data(Qt::UserRole).toString();
    }
    if (files.isEmpty()) {
      QListWidgetItem* item = itemAt(press_pos_);
      if (item != nullptr) files << item->data(Qt::UserRole).toString();
    }
    if (files.isEmpty()) return;
    QMimeData* mime = new QMimeData();
    QList<QUrl> urls;
    for (const QString& file : files) urls << QUrl::fromLocalFile(file);
    mime->setUrls(urls);
    QDrag* drag = new QDrag(this);
    drag->setMimeData(mime);
    drag->setPixmap(QPixmap(180, 24));
    drag->setHotSpot(QPoint(40, 12));
    drag->exec(Qt::CopyAction);
  }

  QPoint press_pos_;
  bool dragging_ = false;
};

}  // namespace

int main(int argc, char** argv) {
  QApplication app(argc, argv);
  QWidget window;
  window.setWindowTitle(QStringLiteral("dnd-source (тестовый помощник)"));
  window.resize(520, 360);
  QVBoxLayout* layout = new QVBoxLayout(&window);
  layout->addWidget(new QLabel(QStringLiteral("Файлы для перетаскивания:"), &window));
  ListWidget* list = new ListWidget(&window);
  for (int i = 1; i < argc; ++i) {
    const QString path = QString::fromLocal8Bit(argv[i]);
    QListWidgetItem* item = new QListWidgetItem(QFileInfo(path).fileName(), list);
    item->setData(Qt::UserRole, path);
    item->setToolTip(path);
  }
  list->setCurrentRow(0);
  layout->addWidget(list);
  window.show();
  return app.exec();
}