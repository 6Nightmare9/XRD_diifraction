/**
 * @file groups_screenshot.cpp
 * @brief Приёмочный прогон окна: маршрут «импорт → фон → сглаживание → пики →
 *        совместная подгонка по всей кривой → группы» со снимками экрана.
 *
 * Прогон идёт по настоящему окну приложения (MainWindow): кнопки нажимаются
 * так же, как это делает пользователь, а фоновая задача дожидается своего
 * завершения. Снимки сохраняются в PNG.
 *
 * Запуск (нужен дисплей; в песочнице — xvfb-run):
 *     xrdtoolkit-qt-groups-screenshot <профиль> <каталог для PNG>
 */

#include <filesystem>
#include <iostream>
#include <string>

#include <QApplication>
#include <QEventLoop>
#include <QGroupBox>
#include <QPushButton>
#include <QTreeWidget>
#include <QTreeWidgetItem>
#include <QTimer>
#include <QWidget>

#include "mainwindow.hpp"
#include "panels/groups_panel.hpp"

namespace {

/// Кнопка с указанным текстом (первая найденная).
QPushButton* findButton(const QString& text) {
    const QWidgetList widgets = QApplication::allWidgets();
    for (QWidget* widget : widgets) {
        QPushButton* button = qobject_cast<QPushButton*>(widget);
        if (button == nullptr) continue;
        if (button->text() == text) return button;
    }
    return nullptr;
}

/// Группа с указанным заголовком (первая найденная).
QGroupBox* findGroup(const QString& title) {
    const QWidgetList widgets = QApplication::allWidgets();
    for (QWidget* widget : widgets) {
        QGroupBox* box = qobject_cast<QGroupBox*>(widget);
        if (box == nullptr) continue;
        if (box->title() == title) return box;
    }
    return nullptr;
}

/// Дать окну отрисоваться.
void settle(int rounds = 6) {
    for (int i = 0; i < rounds; ++i) {
        QApplication::processEvents(QEventLoop::AllEvents, 50);
    }
}

/// Сохранить снимок виджета.
bool saveShot(QWidget* widget, const std::filesystem::path& path) {
    if (widget == nullptr) return false;
    const QPixmap pixmap = widget->grab();
    if (pixmap.isNull()) return false;
    return pixmap.save(QString::fromStdString(path.string()), "PNG");
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "использование: " << argv[0] << " <профиль> <каталог>\n";
        return 2;
    }
    QApplication app(argc, argv);
    // Путь к профилю — абсолютный: проект хранит ссылку на измерение, и
    // относительный путь вне каталога проекта не восстанавливается.
    const std::filesystem::path profile =
        std::filesystem::absolute(std::filesystem::path(argv[1]));
    const std::filesystem::path out_dir = argv[2];
    std::filesystem::create_directories(out_dir);

    xrdqt::MainWindow window;
    window.resize(1440, 900);
    window.show();
    settle();

    // --- 1. Импорт профиля --------------------------------------------------
    if (!window.openProfile(QString::fromStdString(profile.string()))) {
        std::cerr << "профиль не открыт\n";
        return 1;
    }
    settle();
    saveShot(&window, out_dir / "01_import.png");

    // --- 2. Фон -------------------------------------------------------------
    QPushButton* background_button = findButton(QStringLiteral("Определить фон"));
    if (background_button != nullptr) {
        background_button->click();
        settle();
        saveShot(&window, out_dir / "02_background.png");
    }

    // --- 3. Сглаживание -----------------------------------------------------
    QPushButton* apply_button = findButton(QStringLiteral("Применить"));
    if (apply_button != nullptr) {
        apply_button->click();
        settle();
        saveShot(&window, out_dir / "03_smoothing.png");
    }

    // --- 4. Совместная подгонка по всей кривой (фоновая задача) --------------
    QPushButton* curve_button =
        findButton(QStringLiteral("Совместная подгонка по всей кривой"));
    if (curve_button == nullptr) {
        std::cerr << "кнопка совместной подгонки не найдена\n";
        return 1;
    }
    {
        QEventLoop loop;
        bool finished = false;
        QObject::connect(&window, &xrdqt::MainWindow::backgroundTaskFinished,
                         [&loop, &finished](bool) {
                             finished = true;
                             loop.quit();
                         });
        curve_button->click();
        // Ждём окончания фоновой задачи (с предельным временем).
        QTimer timer;
        timer.setSingleShot(true);
        QObject::connect(&timer, &QTimer::timeout, &loop, &QEventLoop::quit);
        timer.start(120000);
        if (!finished) loop.exec();
        settle();
    }
    saveShot(&window, out_dir / "04_whole_curve_fit.png");

    // --- 5. Панель наблюдаемых групп ----------------------------------------
    QGroupBox* groups_box = findGroup(QStringLiteral("Наблюдаемые группы"));
    QTreeWidget* groups_tree = nullptr;
    if (groups_box != nullptr) {
        const QList<QTreeWidget*> trees = groups_box->findChildren<QTreeWidget*>();
        if (!trees.isEmpty()) groups_tree = trees.front();
        saveShot(groups_box, out_dir / "05_groups_panel.png");
    }
    xrdqt::GroupsPanel* groups_panel = nullptr;
    for (QWidget* widget : QApplication::allWidgets()) {
        xrdqt::GroupsPanel* panel = qobject_cast<xrdqt::GroupsPanel*>(widget);
        if (panel != nullptr) {
            groups_panel = panel;
            break;
        }
    }
    if (groups_tree != nullptr && groups_tree->topLevelItemCount() > 0) {
        groups_tree->setCurrentItem(groups_tree->topLevelItem(0));
        settle();
        saveShot(&window, out_dir / "06_group_selected.png");
    }
    // Группа, описанная несколькими компонентами: она видна отдельно —
        // по ней видно, чем простая и расширенная модель отличаются.
    if (groups_tree != nullptr && groups_tree->topLevelItemCount() > 0) {
        int extended = -1;
        for (int i = 0; i < groups_tree->topLevelItemCount(); ++i) {
            QTreeWidgetItem* item = groups_tree->topLevelItem(i);
            if (item->text(5).toInt() > 1) {
                extended = i;
                break;
            }
        }
        if (extended >= 0) {
            QTreeWidgetItem* item = groups_tree->topLevelItem(extended);
            groups_tree->setCurrentItem(item);
            item->setExpanded(true);
            settle();
            saveShot(groups_box, out_dir / "08_group_extended.png");
            saveShot(&window, out_dir / "09_group_extended_window.png");
            // Карточка подробностей группы: снимается и закрывается по
            // таймеру, чтобы модальное окно не блокировало прогон.
            if (groups_panel != nullptr) {
                QTimer* timer = new QTimer();
                QObject::connect(timer, &QTimer::timeout, [out_dir]() {
                    QWidget* modal = QApplication::activeModalWidget();
                    if (modal == nullptr) return;
                    saveShot(modal, out_dir / "10_group_details.png");
                    modal->close();
                });
                timer->start(700);
                emit groups_panel->groupDetailsRequested(extended);
                settle();
                timer->stop();
            }
        }
    }

    // --- 6. Сохранение проекта и повторное открытие --------------------------
    const std::filesystem::path project_path = out_dir / "groups_acceptance.json";
    if (window.saveProjectTo(QString::fromStdString(project_path.string()))) {
        settle();
        if (window.loadProjectFrom(QString::fromStdString(project_path.string()))) {
            settle();
            saveShot(&window, out_dir / "07_project_reopened.png");
        } else {
            std::cerr << "проект не открыт повторно\n";
        }
    }
    // Проект — побочный файл прогона: он большой (полные массивы), поэтому
    // в каталог приёмки не попадает.
    std::error_code remove_error;
    std::filesystem::remove(project_path, remove_error);

    std::cout << "снимки сохранены в " << out_dir.string() << "\n";
    return 0;
}