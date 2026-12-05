#include <QApplication>
#include <QString>
#include <QPixmap>
#include <QTimer>

#include <iostream>
#include <string>
#include <vector>

#include "core_bridge.hpp"
#include "version.hpp"
#include "xrd/args.hpp"
#include "mainwindow.hpp"

// Нативное окно xrdtoolkit на Qt5 поверх вычислительного ядра C++.
//
// Запуск:
//     xrdtoolkit-qt [файл.mdi | файл.xy]
//     xrdtoolkit-qt --self-test файл.mdi [--model модель.json] [--cif структура.cif]
//                  [--report отчёт.json]
//
// Файл можно и передать аргументом, и перетащить в окно. Режим самопроверки
// выполняет весь сценарий без дисплея: профиль → фон → пики → уточнение →
// оценка кандидатов → экспорт отчёта.

namespace {

/// Разобранные аргументы командной строки.
struct Options {
    bool self_test = false;
    std::string profile;
    std::string model;
    std::string cif;
    std::string report;
    std::string screenshot;
};

Options parseArguments(int argc, char** argv) {
    Options options;
    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        if (argument == "--self-test") {
            options.self_test = true;
        } else if (argument == "--model" && i + 1 < argc) {
            options.model = argv[++i];
        } else if (argument == "--cif" && i + 1 < argc) {
            options.cif = argv[++i];
        } else if (argument == "--report" && i + 1 < argc) {
            options.report = argv[++i];
        } else if (argument == "--screenshot" && i + 1 < argc) {
            options.screenshot = argv[++i];
        } else if (!argument.empty() && argument[0] != '-' && options.profile.empty()) {
            options.profile = argument;
        }
    }
    return options;
}

/// Прогон сценария без окна: возвращает 0 при успехе.
int selfTest(const Options& options) {
    xrdqt::Bridge bridge;
    std::string error;
    if (!bridge.loadProfile(options.profile, error)) {
        std::cerr << "ошибка: не удалось прочитать профиль: " << error << "\n";
        return 1;
    }
    std::cout << "профиль: " << options.profile << ", точек "
              << bridge.sample.x.size() << ", пиков " << bridge.sample.peaks.size()
              << "\n";

    if (!options.model.empty()) {
        std::vector<xrdqt::PhaseModel> phases;
        std::vector<std::string> model_warnings;
        if (!xrdqt::Bridge::loadPhaseModel(options.model, phases, error,
                                           &model_warnings)) {
            std::cerr << "ошибка: модель фаз: " << error << "\n";
            return 1;
        }
        for (const std::string& warning : model_warnings) {
            std::cerr << "предупреждение: модель фаз: " << warning << "\n";
        }
        bridge.sample.active = phases;
        if (!bridge.refine(bridge.sample.radiation.components(), error)) {
            std::cerr << "ошибка: уточнение: " << error << "\n";
            return 1;
        }
        std::cout << "уточнение: Rp = " << bridge.sample.refinement.metrics.Rp
                  << ", Rwp = " << bridge.sample.refinement.metrics.Rwp
                  << ", RMSE = " << bridge.sample.refinement.metrics.RMSE << "\n";
        if (!bridge.sample.refinement.metrics.chi2_reason.empty()) {
            // Причина уже начинается со слова «Недоступно» — так она выглядит
            // и в отчёте, и в окне.
            std::cout << "χ²: " << bridge.sample.refinement.metrics.chi2_reason << "\n";
        }
        // Массовые доли (Хилл–Хоуард по коэффициенту рассеяния I/Ic).
        if (bridge.sample.has_quantification) {
            std::cout << "количественный анализ: " << bridge.sample.quantification.mode
                      << ", база нормировки: " << bridge.sample.quantification.rir_basis
                      << "\n";
            for (const xrd::PhaseQuantity& quantity :
                 bridge.sample.quantification.phases) {
                if (quantity.has_w) {
                    std::cout << "  " << quantity.phase_id << ": w = "
                              << quantity.w_percent << " %, S = " << quantity.scale
                              << ", I/Ic = " << quantity.rir;
                    if (!quantity.rir_source.empty()) {
                        std::cout << ", источник: " << quantity.rir_source;
                    }
                    std::cout << "\n";
                } else {
                    std::cout << "  " << quantity.phase_id
                              << ": доля недоступна — " << quantity.reason << "\n";
                }
            }
        }
    }

    if (!options.cif.empty()) {
        // Структура из CIF становится кандидатом: тем же путём, что и при
        // перетаскивании файла в окно.
        xrdqt::PhaseModel model;
        if (!xrdqt::Bridge::loadCifReference(options.cif, model, error)) {
            std::cerr << "ошибка: CIF: " << error << "\n";
            return 1;
        }
        bridge.sample.candidates_pool.push_back(model);
        std::cout << "CIF: " << options.cif << ", фаза " << model.phase.phase_id
                  << ", отражений " << model.phase.hkl.size();
        if (model.phase.has_rir) {
            std::cout << ", I/Ic = " << model.phase.rir;
        }
        std::cout << "\n";
    }

    if (!options.report.empty()) {
        std::string csv = options.report;
        if (csv.size() > 5 && csv.compare(csv.size() - 5, 5, ".json") == 0) {
            csv = csv.substr(0, csv.size() - 5) + "_report.csv";
        } else {
            csv += "_report.csv";
        }
        if (!xrdqt::exportReport(bridge.sample, options.report, csv, error)) {
            std::cerr << "ошибка: экспорт отчёта: " << error << "\n";
            return 1;
        }
        std::cout << "отчёт: " << options.report << " и " << csv << "\n";
    }
    std::cout << "самопроверка пройдена\n";
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    // Аргументы в UTF-8: на Windows main() получает их в ANSI-кодовой странице.
    std::vector<std::string> utf8 = xrd::utf8Arguments(argc, argv);
    std::vector<char*> pointers = xrd::argumentPointers(utf8);
    const Options options = parseArguments(static_cast<int>(utf8.size()), pointers.data());
    if (options.self_test) {
        if (options.profile.empty()) {
            std::cerr << "ошибка: нужен файл профиля\n";
            return 2;
        }
        return selfTest(options);
    }

    QApplication app(argc, argv);
    QCoreApplication::setOrganizationName(QStringLiteral("xrdtoolkit"));
    QCoreApplication::setApplicationName(QStringLiteral("xrdtoolkit-qt"));
    QCoreApplication::setApplicationVersion(QString::fromLatin1(XRD_APP_VERSION));

    xrdqt::MainWindow window;
    window.show();

    if (!options.screenshot.empty()) {
        // Снимок окна для документации: ждём окончания фоновой задачи
        // (уточнение образца) — к этому моменту в окне есть и результаты
        // уточнения, и массовые доли.
        QObject::connect(&window, &xrdqt::MainWindow::backgroundTaskFinished, &window,
                         [&window, &options](bool ok) {
                             Q_UNUSED(ok);
                             const QPixmap shot = window.grab();
                             shot.save(QString::fromStdString(options.screenshot));
                             qApp->quit();
                         });
        // Страховка: если фоновых задач не было, снимок снимается по таймеру.
        QTimer::singleShot(120000, [&window, &options]() {
            const QPixmap shot = window.grab();
            shot.save(QString::fromStdString(options.screenshot));
            qApp->quit();
        });
    }

    if (!options.profile.empty()) {
        window.openProfile(QString::fromStdString(options.profile));
    }
    if (!options.model.empty()) {
        window.openPhaseModelFile(QString::fromStdString(options.model));
    }
    return app.exec();
}
