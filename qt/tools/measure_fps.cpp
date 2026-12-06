// Измерение отзывчивости графика окна: частота кадров при масштабировании
// и при перетаскивании маркеров.
//
// Это отдельная цель сборки, а не окно приложения: она поднимает те же
// классы, что и окно (PlotPanel над мостом ядра), и прогоняет синтетические
// действия пользователя, считая реальные перерисовки.
//
// Запуск:
//     xrdtoolkit-qt-fps [--profile файл] [--points N] [--size WxH] [--steps N]
//                       [--mode zoom|drag|both] [--decimation] [--cif файл]
//
// Измерение проводится в той же среде, в которой запущена программа:
// в Linux-песочнице это программная отрисовка под Xvfb, а не аппаратное
// ускорение на рабочей станции.

#include <QApplication>
#include <QChart>
#include <QChartView>
#include <QElapsedTimer>
#include <QEvent>
#include <QFile>
#include <QMainWindow>
#include <QPixmap>
#include <QMouseEvent>
#include <QSplitter>
#include <QTemporaryDir>
#include <QVBoxLayout>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "core_bridge.hpp"
#include "plotpanel.hpp"

namespace {

/// Счётчик перерисовок области графика.
class PaintCounter : public QObject {
public:
    int count = 0;

protected:
    bool eventFilter(QObject* watched, QEvent* event) override {
        if (event->type() == QEvent::Paint) ++count;
        return QObject::eventFilter(watched, event);
    }
};

/// Разобранные аргументы командной строки.
struct Options {
    std::string profile;
    std::string cif;
    int points = 7000;
    int width = 1280;
    int height = 860;
    int steps = 60;
    std::string mode = "both";
    bool decimation = false;
    bool refine = false;
    bool curve = false;
    bool no_antialias = false;
    std::string screenshot;
};

Options parseArguments(int argc, char** argv) {
    Options options;
    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        const auto next = [&](const char* name) -> std::string {
            if (i + 1 >= argc) {
                std::cerr << "ошибка: " << name << " требует значения\n";
                return std::string();
            }
            return argv[++i];
        };
        if (argument == "--profile") {
            options.profile = next("--profile");
        } else if (argument == "--cif") {
            options.cif = next("--cif");
            options.refine = true;
        } else if (argument == "--points") {
            options.points = std::atoi(next("--points").c_str());
        } else if (argument == "--size") {
            const std::string value = next("--size");
            const std::size_t cross = value.find('x');
            if (cross != std::string::npos) {
                options.width = std::atoi(value.substr(0, cross).c_str());
                options.height = std::atoi(value.substr(cross + 1).c_str());
            }
        } else if (argument == "--steps") {
            options.steps = std::atoi(next("--steps").c_str());
        } else if (argument == "--mode") {
            options.mode = next("--mode");
        } else if (argument == "--decimation") {
            options.decimation = true;
        } else if (argument == "--refine") {
            options.refine = true;
        } else if (argument == "--curve") {
            options.curve = true;
        } else if (argument == "--no-antialias") {
            options.no_antialias = true;
        } else if (argument == "--screenshot") {
            options.screenshot = next("--screenshot");
        }
    }
    return options;
}

/// Пик гауссовой формы.
struct Peak {
    double center = 0.0;
    double height = 0.0;
    double fwhm = 0.0;
};

/// Пишет синтетический профиль (две колонки) для измерения отзывчивости.
bool writeSyntheticProfile(const std::string& path, int points) {
    std::ofstream stream(path);
    if (!stream) return false;
    const std::vector<Peak> peaks = {{18.4, 4200.0, 0.16}, {24.9, 950.0, 0.14},
                                     {31.2, 2600.0, 0.18}, {37.8, 700.0, 0.13},
                                     {43.6, 1800.0, 0.17}, {50.2, 1200.0, 0.15},
                                     {58.4, 2400.0, 0.19}, {66.9, 900.0, 0.14},
                                     {73.1, 1500.0, 0.16}};
    const double min_deg = 5.0;
    const double max_deg = 80.0;
    const int count = std::max(2, points);
    stream << "2theta intensity\n";
    for (int i = 0; i < count; ++i) {
        const double x = min_deg + (max_deg - min_deg) * i / (count - 1);
        double y = 120.0 + 80.0 * std::exp(-std::pow((x - 45.0) / 25.0, 2.0));
        for (const Peak& peak : peaks) {
            const double sigma = peak.fwhm / 2.3548;
            const double delta = (x - peak.center) / sigma;
            y += peak.height * std::exp(-0.5 * delta * delta);
        }
        stream << x << " " << y << "\n";
    }
    return stream.good();
}

/// Переводит точку графика в координаты области просмотра.
QPoint chartToViewport(QChartView* view, const QPointF& position) {
    QChart* chart = view->chart();
    QPoint result = position.toPoint();
    if (chart == nullptr) return result;
    QObject* parent = chart->parent();
    if (parent == view) {
        result += chart->pos().toPoint() - view->viewport()->pos();
    } else if (parent == view->viewport()) {
        result += chart->pos().toPoint();
    }
    return result;
}

/// Отправляет событие мыши в область просмотра графика.
void sendMouse(QWidget* viewport, QEvent::Type type, const QPoint& position,
               Qt::MouseButton button, Qt::MouseButtons buttons) {
    QMouseEvent event(type, QPointF(position), QPointF(position), button, buttons,
                      Qt::NoModifier);
    QCoreApplication::sendEvent(viewport, &event);
}

/// Среднее и максимум по массиву времён кадра, мс.
void printTimes(const std::string& label, const std::vector<double>& times) {
    if (times.empty()) return;
    double sum = 0.0;
    double worst = 0.0;
    for (const double value : times) {
        sum += value;
        worst = std::max(worst, value);
    }
    const double mean = sum / static_cast<double>(times.size());
    std::cout << label << ": среднее " << mean << " мс, худший " << worst
              << " мс, кадров " << times.size() << "\n";
}

}  // namespace

int main(int argc, char** argv) {
    const Options options = parseArguments(argc, argv);
    QApplication app(argc, argv);

    // --- профиль ---
    QTemporaryDir temporary;
    std::string profile_path = options.profile;
    if (profile_path.empty()) {
        if (temporary.isValid() == false) {
            std::cerr << "ошибка: не удалось создать временный каталог\n";
            return 1;
        }
        profile_path = temporary.filePath("synthetic.xy").toStdString();
        if (!writeSyntheticProfile(profile_path, options.points)) {
            std::cerr << "ошибка: не удалось записать синтетический профиль\n";
            return 1;
        }
    }

    xrdqt::Bridge bridge;
    std::string error;
    if (!bridge.loadProfile(profile_path, error)) {
        std::cerr << "ошибка: профиль не прочитан: " << error << "\n";
        return 1;
    }
    if (options.refine && !options.cif.empty()) {
        xrdqt::PhaseModel model;
        if (xrdqt::Bridge::loadCifReference(options.cif, model, error)) {
            bridge.sample.active.push_back(model);
            if (!bridge.refine(bridge.sample.radiation.components(), error)) {
                std::cerr << "предупреждение: уточнение не выполнено: " << error << "\n";
            }
        } else {
            std::cerr << "предупреждение: CIF не прочитан: " << error << "\n";
        }
    }

    if (options.curve) {
        // Совместная подгонка по всей кривой: на графике появляются расчётная
        // кривая, оба остатка и серии групп — измеряется отзывчивость именно
        // этого состояния.
        xrdqt::TaskRequest request;
        if (!bridge.prepareCurve(request, error)) {
            std::cerr << "предупреждение: подгонка не подготовлена: " << error << "\n";
        } else {
            const xrd::ProfileComputation computation = bridge.computeCurve(request);
            if (!computation.ok()) {
                std::cerr << "предупреждение: подгонка не выполнена: "
                          << computation.error << "\n";
            } else if (!bridge.applyCurve(request, computation, error)) {
                std::cerr << "предупреждение: результат не применён: " << error << "\n";
            } else {
                std::cout << "групп: " << bridge.sample.groups.size() << "\n";
            }
        }
    }

    // --- окно с графиком ---
    xrdqt::PlotPanel panel;
    QSplitter* splitter = new QSplitter(Qt::Vertical);
    splitter->addWidget(panel.widget());
    splitter->addWidget(panel.differenceWidget());
    splitter->setStretchFactor(0, 4);
    splitter->setStretchFactor(1, 1);
    QMainWindow window;
    window.setCentralWidget(splitter);
    window.resize(options.width, options.height);
    window.show();

    QObject::connect(&panel, &xrdqt::PlotPanel::peaksChanged, &panel,
                     [&panel, &bridge]() { panel.refresh(bridge); });
    QObject::connect(&panel, &xrdqt::PlotPanel::anchorsChanged, &panel,
                     [&panel, &bridge]() { panel.refresh(bridge); });

    if (options.decimation) panel.setDecimationEnabled(true);
    panel.refresh(bridge);
    panel.setResidualVisible(bridge.sample.has_refinement);

    QChartView* view = qobject_cast<QChartView*>(panel.widget());
    if (view == nullptr) {
        std::cerr << "ошибка: не удалось получить область графика\n";
        return 1;
    }
    QWidget* viewport = view->viewport();
    if (options.no_antialias) {
        // Диагностика: стоимость сглаживания при программной отрисовке.
        view->setRenderHint(QPainter::Antialiasing, false);
    }

    PaintCounter counter;
    viewport->installEventFilter(&counter);
    for (int i = 0; i < 5; ++i) {
        QCoreApplication::processEvents();
    }
    counter.count = 0;

    const std::size_t profile_points = bridge.sample.x.size();
    std::cout << "профиль: " << profile_path << "\n";
    std::cout << "точек в профиле: " << profile_points << "\n";
    std::cout << "точек на экране: " << panel.displayedPointCount() << "\n";
    std::cout << "окно: " << options.width << "x" << options.height << "\n";
    std::cout << "прореживание: " << (options.decimation ? "включено" : "выключено") << "\n";

    const bool do_zoom = options.mode == "zoom" || options.mode == "both";
    const bool do_drag = options.mode == "drag" || options.mode == "both";

    // --- масштабирование резиновой лентой ---
    std::vector<double> zoom_times;
    int zoom_paints = 0;
    if (do_zoom) {
        const QRect area = viewport->rect();
        for (int step = 0; step < options.steps; ++step) {
            const int before = counter.count;
            QElapsedTimer timer;
            timer.start();
            const int x0 = area.left() + area.width() / 4;
            const int y0 = area.top() + area.height() / 4;
            const int x1 = area.left() + (3 * area.width()) / 4;
            const int y1 = area.top() + (3 * area.height()) / 4;
            sendMouse(viewport, QEvent::MouseButtonPress, QPoint(x0, y0),
                      Qt::LeftButton, Qt::LeftButton);
            for (int part = 1; part <= 4; ++part) {
                const QPoint position(x0 + (x1 - x0) * part / 4,
                                     y0 + (y1 - y0) * part / 4);
                sendMouse(viewport, QEvent::MouseMove, position, Qt::NoButton,
                          Qt::LeftButton);
            }
            sendMouse(viewport, QEvent::MouseButtonRelease, QPoint(x1, y1),
                      Qt::LeftButton, Qt::NoButton);
            QCoreApplication::processEvents();
            zoom_times.push_back(timer.nsecsElapsed() / 1.0e6);
            zoom_paints += counter.count - before;
            view->chart()->zoomReset();
            QCoreApplication::processEvents();
        }
    }

    // --- перетаскивание маркера пика ---
    std::vector<double> drag_times;
    int drag_paints = 0;
    int dragged = 0;
    if (do_drag) {
        panel.setEditMode(xrdqt::EditMode::Peaks);
        for (int step = 0; step < options.steps; ++step) {
            const int before = counter.count;
            // Пики перечитываются на каждом шаге: перетащенный маркер смещается.
            const std::vector<xrd::Peak> peaks = bridge.effectivePeaks();
            if (peaks.empty()) break;
            const xrd::Peak& peak = peaks[static_cast<std::size_t>(step) % peaks.size()];
            const QPointF position =
                view->chart()->mapToPosition(QPointF(peak.two_theta_deg, peak.intensity));
            const QPoint pixel = chartToViewport(view, position);
            const std::size_t manual_before = bridge.sample.manual_peaks.size();
            QElapsedTimer timer;
            timer.start();
            sendMouse(viewport, QEvent::MouseButtonPress, pixel, Qt::LeftButton,
                      Qt::LeftButton);
            if (bridge.sample.manual_peaks.size() > manual_before) {
                // промах: снять добавленный вручную пик и пропустить шаг
                bridge.sample.manual_peaks.pop_back();
                sendMouse(viewport, QEvent::MouseButtonRelease, pixel, Qt::LeftButton,
                          Qt::NoButton);
                continue;
            }
            for (int part = 1; part <= 4; ++part) {
                const QPoint moved(pixel.x() + part * 3, pixel.y());
                sendMouse(viewport, QEvent::MouseMove, moved, Qt::NoButton,
                          Qt::LeftButton);
            }
            sendMouse(viewport, QEvent::MouseButtonRelease,
                      QPoint(pixel.x() + 12, pixel.y()), Qt::LeftButton, Qt::NoButton);
            QCoreApplication::processEvents();
            drag_times.push_back(timer.nsecsElapsed() / 1.0e6);
            drag_paints += counter.count - before;
            dragged += 1;
        }
        panel.setEditMode(xrdqt::EditMode::None);
    }

    // --- итоги ---
    const double total_frames =
        static_cast<double>(zoom_paints + drag_paints);
    std::cout << "шагов масштабирования: " << zoom_times.size()
        << ", перерисовок: " << zoom_paints << "\n";
    std::cout << "шагов перетаскивания: " << drag_times.size()
        << ", перерисовок: " << drag_paints << ", перетащено маркеров: "
        << dragged << "\n";
    printTimes("время шага масштабирования", zoom_times);
    printTimes("время шага перетаскивания", drag_times);

    // Частота кадров по времени обработки шага: сколько кадров в секунду
    // укладывается в среднее время одного кадра.
    auto fps = [](const std::vector<double>& times) -> double {
        if (times.empty()) return 0.0;
        double sum = 0.0;
        for (const double value : times) sum += value;
        const double mean_ms = sum / static_cast<double>(times.size());
        if (mean_ms <= 0.0) return 0.0;
        return 1000.0 / mean_ms;
    };
    std::vector<double> all_times = zoom_times;
    all_times.insert(all_times.end(), drag_times.begin(), drag_times.end());
    // Лучший кадр — оценка частоты без помех от других процессов:
    // в общей песочнице медиана занижена из-за нагрузки на ЦП.
    auto best_fps = [](const std::vector<double>& times) -> double {
        if (times.empty()) return 0.0;
        double fastest = times.front();
        for (const double value : times) fastest = std::min(fastest, value);
        return fastest > 0.0 ? 1000.0 / fastest : 0.0;
    };
    std::cout << "fps_zoom: " << fps(zoom_times) << "\n";
    std::cout << "fps_drag: " << fps(drag_times) << "\n";
    std::cout << "fps_total: " << fps(all_times) << "\n";
    std::cout << "fps_zoom_best: " << best_fps(zoom_times) << "\n";
    std::cout << "fps_drag_best: " << best_fps(drag_times) << "\n";
    std::cout << "fps_total_best: " << best_fps(all_times) << "\n";
    std::cout << "frames_total: " << total_frames << "\n";
    std::cout << "points_total: " << profile_points << "\n";
    if (!options.screenshot.empty()) {
        // Снимок окна с графиком — для проверки остатка ΔI и прореживания.
        const QPixmap shot = window.grab();
        const bool saved =
            shot.save(QString::fromStdString(options.screenshot));
        std::cout << "снимок: " << options.screenshot << " — "
                  << (saved ? "записан" : "не удалось записать") << "\n";
    }
    std::cout.flush();
    return 0;
}
