// Самопроверка модулей окна без дисплея.
//
// Цель xrdtoolkit-qt-selftest проверяет два модуля окна:
//
//   * dragdrop — импорт файлов и каталогов: поддерживаемые форматы,
//     классификация, дубликаты, ошибки чтения;
//   * worker — фоновые задачи: прогресс, отмена и счётчик поколений.
//
// Проверка идёт без графической оболочки: достаточно QCoreApplication.
// Запуск:
//     xrdtoolkit-qt-selftest [--keep каталог]
//
// Возвращает 0, если все проверки пройдены, иначе — число неудачных проверок.

#include <QCoreApplication>
#include <QDir>
#include <QElapsedTimer>
#include <QFileInfo>
#include <QEventLoop>
#include <QTemporaryDir>
#include <QTimer>

#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

#include "core_bridge.hpp"
#include "dragdrop.hpp"
#include "worker.hpp"

namespace {

int g_failures = 0;

/// Проверка с печатью результата.
void check(bool condition, const std::string& what) {
    if (condition) {
        std::cout << "  [ок]    " << what << "\n";
    } else {
        std::cout << "  [СБОЙ]  " << what << "\n";
        ++g_failures;
    }
}

/// Пишет текстовый профиль из двух колонок.
bool writeProfile(const std::string& path, int points, double shift) {
    std::ofstream stream(path);
    if (!stream) return false;
    stream << "2theta intensity\n";
    for (int i = 0; i < points; ++i) {
        const double x = 10.0 + 0.02 * i;
        const double y = 100.0 + 50.0 * std::sin((x + shift) * 0.2) +
                         400.0 * std::exp(-std::pow((x - 30.0 - shift) / 0.2, 2.0));
        stream << x << " " << y << "\n";
    }
    return stream.good();
}

/// Пишет минимальный корректный CIF.
bool writeCif(const std::string& path, const std::string& name) {
    std::ofstream stream(path);
    if (!stream) return false;
    stream << "data_" << name << "\n";
    stream << "_chemical_formula_sum 'Cu'\n";
    stream << "_cell_length_a 3.615\n";
    stream << "_cell_length_b 3.615\n";
    stream << "_cell_length_c 3.615\n";
    stream << "_cell_angle_alpha 90\n";
    stream << "_cell_angle_beta 90\n";
    stream << "_cell_angle_gamma 90\n";
    stream << "_cell_formula_units_Z 1\n";
    stream << "_symmetry_space_group_name_H-M 'P 1'\n";
    stream << "_symmetry_Int_Tables_number 1\n";
    stream << "loop_\n";
    stream << "_atom_site_label\n";
    stream << "_atom_site_type_symbol\n";
    stream << "_atom_site_fract_x\n";
    stream << "_atom_site_fract_y\n";
    stream << "_atom_site_fract_z\n";
    stream << "_atom_site_occupancy\n";
    stream << "Cu1 Cu 0.0 0.0 0.0 1.0\n";
    return stream.good();
}

/// Ждёт выполнения условия, обрабатывая события очереди.
bool waitFor(const std::function<bool()>& predicate, int timeout_ms = 20000) {
    QElapsedTimer timer;
    timer.start();
    while (!predicate() && timer.elapsed() < timeout_ms) {
        QCoreApplication::processEvents(QEventLoop::AllEvents, 5);
    }
    QCoreApplication::processEvents(QEventLoop::AllEvents, 5);
    return predicate();
}

/// Итог по фоновым задачам.
struct WorkerStats {
    int progress = 0;
    int last_percent = -1;
    int finished = 0;
    int ok_finished = 0;
    std::vector<quint64> generations;
    std::vector<bool> ok_flags;
    std::vector<std::string> errors;
};

}  // namespace

int main(int argc, char** argv) {
    QCoreApplication app(argc, argv);

    std::cout << "=== Самопроверка модулей окна (dragdrop, worker) ===\n\n";

    // --- подготовка данных ---
    QTemporaryDir temporary;
    if (!temporary.isValid()) {
        std::cerr << "ошибка: не удалось создать временный каталог\n";
        return 1;
    }
    const QDir root(temporary.path());
    const std::string profile_a = root.filePath("profile_a.xy").toStdString();
    const std::string profile_b = root.filePath("profile_b.xy").toStdString();
    const std::string broken = root.filePath("broken.xy").toStdString();
    const std::string unknown = root.filePath("notes.xyz").toStdString();
    const std::string cif = root.filePath("cif1/reference.cif").toStdString();
    const std::string cif_copy = root.filePath("cif2/reference.cif").toStdString();
    const std::string dir1 = root.filePath("dir1").toStdString();
    const std::string dir2 = root.filePath("dir2").toStdString();

    QDir().mkpath(QString::fromStdString(dir1));
    QDir().mkpath(QString::fromStdString(dir2));
    QDir().mkpath(root.filePath("cif1"));
    QDir().mkpath(root.filePath("cif2"));
    writeProfile(profile_a, 400, 0.0);
    writeProfile(profile_b, 400, 1.5);
    writeProfile(root.filePath("dir1/sample.xy").toStdString(), 300, 0.0);
    writeProfile(root.filePath("dir2/sample.xy").toStdString(), 300, 0.0);
    {
        std::ofstream stream(broken);
        stream << "2theta intensity\n";
        stream << "мусор вместо чисел\n";
        stream << "ещё мусор\n";
    }
    {
        std::ofstream stream(unknown);
        stream << "просто текст\n";
    }
    writeCif(cif, "selftest");
    writeCif(cif_copy, "selftest");

    // --- 1. Поддерживаемые форматы ---
    std::cout << "[1] Поддерживаемые форматы\n";
    xrdqt::ImportKind kind = xrdqt::ImportKind::Measurement;
    check(xrdqt::Importer::measurementExtensions().size() == 4,
          "расширений измерений: 4 (ожидается .mdi .xy .dat .csv), получено " +
              std::to_string(xrdqt::Importer::measurementExtensions().size()));
    check(xrdqt::Importer::referenceExtensions().size() == 1,
          "расширений эталонов: 1 (ожидается .cif), получено " +
              std::to_string(xrdqt::Importer::referenceExtensions().size()));
    check(xrdqt::Importer::classify("profile.mdi", kind) &&
              kind == xrdqt::ImportKind::Measurement,
          "файл .mdi классифицирован как измерение");
    check(xrdqt::Importer::classify("phase.CIF", kind) &&
              kind == xrdqt::ImportKind::Reference,
          "файл .CIF классифицирован как эталон (регистр не важен)");
    check(!xrdqt::Importer::classify("notes.txt", kind),
          "файл .txt не поддерживается (как и указано в контракте)");
    check(xrdqt::Importer::dialogFilter(xrdqt::ImportKind::Measurement)
                  .contains(QStringLiteral("*.mdi")),
          "фильтр диалога измерений содержит *.mdi");
    check(xrdqt::Importer::dialogFilter(xrdqt::ImportKind::Reference)
                  .contains(QStringLiteral("*.cif")),
          "фильтр диалога эталонов содержит *.cif");

    // --- 2. Импорт ---
    std::cout << "\n[2] Импорт файлов и каталогов\n";
    xrdqt::Bridge bridge;
    xrdqt::Importer importer(bridge);
    const std::vector<std::string> paths = {profile_a,  broken,   dir1,
                                            dir2,     cif,      profile_a,
                                            unknown,  cif_copy};
    const xrdqt::ImportSummary summary = importer.importPaths(paths, true);
    std::cout << "  файлов в сводке: " << summary.results.size() << "\n";
    std::cout << "  измерений: " << summary.measurements
              << ", эталонов: " << summary.references
              << ", ошибок: " << summary.errors
              << ", дубликатов: " << summary.duplicates << "\n";
    for (const xrdqt::ImportResult& result : summary.results) {
        std::cout << "    " << (result.ok ? "+ " : (result.duplicate ? "= " : "- "))
                  << (result.kind == xrdqt::ImportKind::Reference ? "эталон " : "измер. ")
                  << QFileInfo(QString::fromStdString(result.path)).fileName().toStdString()
                  << " — " << result.message << "\n";
    }
    check(summary.measurements == 3,
          "принято измерений: 3 (profile_a + два sample.xy из разных папок), получено " +
              std::to_string(summary.measurements));
    check(summary.references == 2,
          "принято эталонов: 2 (два CIF с одинаковым именем фазы), получено " +
              std::to_string(summary.references));
    check(summary.errors == 2,
          "ошибок: 2 (повреждённый broken.xy и неподдерживаемый notes.xyz), получено " +
              std::to_string(summary.errors));
    check(summary.duplicates == 1,
          "дубликатов: 1 (повторный profile_a), получено " +
              std::to_string(summary.duplicates));
    check(importer.measurementQueue().size() == 3,
          "в очереди измерений: 3 профиля, получено " +
              std::to_string(importer.measurementQueue().size()));
    check(importer.referenceLibrary().size() == 1,
          "в библиотеке эталонов: 1 фаза (второй CIF с тем же идентификатором "
          "заменил первый), получено " +
              std::to_string(importer.referenceLibrary().size()));
    bool same_name_kept = false;
    for (const std::string& queued : importer.measurementQueue()) {
        if (queued.find("sample.xy") != std::string::npos) same_name_kept = true;
    }
    check(same_name_kept,
          "два одноимённых файла из разных папок приняты как разные файлы");
    bool broken_reported = false;
    bool unknown_reported = false;
    for (const xrdqt::ImportResult& result : summary.results) {
        if (result.path == broken && !result.ok && !result.message.empty()) {
            broken_reported = true;
        }
        if (result.path == unknown && !result.ok &&
            result.message.find("неподдерживаемый") != std::string::npos) {
            unknown_reported = true;
        }
    }
    check(broken_reported, "для повреждённого файла указана причина ошибки");
    check(unknown_reported, "для неподдерживаемого формата указана причина");
    check(importer.referenceLibrary().front().phase.phase_id == "reference",
          "фаза из CIF записана в библиотеку под идентификатором reference, получено " +
              importer.referenceLibrary().front().phase.phase_id);

    // повторный импорт того же файла — дубликат
    const xrdqt::ImportSummary again = importer.importPaths({profile_a}, false);
    check(again.duplicates == 1 && again.errors == 0 && again.measurements == 0,
          "повторный импорт того же файла помечен как дубликат");
    importer.clear();
    check(importer.measurementQueue().empty() && importer.referenceLibrary().empty(),
          "clear() очищает очередь и библиотеку");

    // --- 3. Фоновые задачи ---
    std::cout << "\n[3] Фоновые задачи: прогресс, отмена, поколения\n";
    xrdqt::TaskRunner runner;
    WorkerStats stats;
    QObject::connect(&runner, &xrdqt::TaskRunner::progress, &runner,
                     [&stats](int percent, const QString& message) {
                         Q_UNUSED(message)
                         ++stats.progress;
                         stats.last_percent = percent;
                     });
    QObject::connect(&runner, &xrdqt::TaskRunner::finished, &runner,
                     [&stats](quint64 generation, bool ok, const QString& error) {
                         ++stats.finished;
                         stats.ok_finished += ok ? 1 : 0;
                         stats.generations.push_back(generation);
                         stats.ok_flags.push_back(ok);
                         stats.errors.push_back(error.toStdString());
                     });

    // задача с прогрессом, завершается успешно
    const quint64 generation_a = runner.start([](xrdqt::ProgressSink& sink) {
        for (int step = 0; step <= 10; ++step) {
            if (sink.cancelled()) return;
            sink.report(step * 10, "шаг " + std::to_string(step));
        }
    });
    waitFor([&stats]() { return stats.finished >= 1; });
    std::cout << "  задача A: поколение " << generation_a
              << ", сообщений о прогрессе: " << stats.progress
              << ", последний процент: " << stats.last_percent
              << ", завершена: " << (stats.ok_finished == 1 ? "успешно" : "с ошибкой")
              << "\n";
    check(stats.progress == 11,
          "получено 11 сообщений о прогрессе (0…100 %), получено " +
              std::to_string(stats.progress));
    check(stats.last_percent == 100, "последний процент равен 100");
    check(stats.ok_finished == 1, "задача A завершилась успешно");
    check(runner.generation() == generation_a,
          "счётчик поколений вырос до " + std::to_string(generation_a));

    // задача с отменой
    const int progress_before = stats.progress;
    const quint64 generation_b = runner.start([](xrdqt::ProgressSink& sink) {
        for (int step = 0; step < 10000; ++step) {
            if (sink.cancelled()) return;
            sink.report(step % 100, "долгая задача");
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
        }
    });
    waitFor([&stats, progress_before]() { return stats.progress > progress_before; });
    runner.cancel();
    waitFor([&stats]() { return stats.finished >= 2; });
    std::cout << "  задача B: поколение " << generation_b
              << ", сообщений о прогрессе: " << (stats.progress - progress_before)
              << ", итог: " << (stats.ok_flags.back() ? "успешно" : "отменена")
              << " (" << stats.errors.back() << ")\n";
    check(stats.ok_flags.size() >= 2 && !stats.ok_flags.back(),
          "отменённая задача завершилась с ok = false");
    check(stats.errors.back().find("отмен") != std::string::npos,
          "в сообщении об отмене указана причина: " + stats.errors.back());

    // две задачи подряд: старая не должна затереть новую
    const int finished_before = stats.finished;
    const int progress_c = stats.progress;
    const quint64 generation_c = runner.start([](xrdqt::ProgressSink& sink) {
        for (int step = 0; step < 10000; ++step) {
            if (sink.cancelled()) return;
            sink.report(step % 100, "первая длинная задача");
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
        }
    });
    waitFor([&stats, finished_before, progress_c]() {
        return stats.progress > progress_c && stats.finished == finished_before;
    });
    const quint64 generation_d = runner.start([](xrdqt::ProgressSink& sink) {
        for (int step = 0; step <= 5; ++step) {
            if (sink.cancelled()) return;
            sink.report(step * 20, "вторая задача");
        }
    });
    waitFor([&stats, finished_before]() { return stats.finished >= finished_before + 2; });
    const std::size_t last = stats.generations.size() - 1;
    const std::size_t previous = stats.generations.size() - 2;
    std::cout << "  задача C: поколение " << generation_c
              << ", задача D: поколение " << generation_d
              << "; завершения: " << stats.generations[previous] << " ("
              << (stats.ok_flags[previous] ? "успешно" : "отменена") << ") и "
              << stats.generations[last] << " ("
              << (stats.ok_flags[last] ? "успешно" : "отменена") << ")\n";
    check(stats.generations[previous] == generation_c &&
              stats.generations[last] == generation_d,
          "каждое завершение несёт номер своего поколения");
    check(!stats.ok_flags[previous],
          "старая задача прервана, её результат нельзя принять за новый");
    check(stats.ok_flags[last],
          "новая задача выполнена успешно");
    check(runner.generation() == generation_d,
          "текущее поколение равно номеру последней задачи (" +
              std::to_string(generation_d) + ")");
    check(!runner.busy(), "после завершения задач исполнитель свободен");

    std::cout << "\n=== Итог: " << (g_failures == 0 ? "все проверки пройдены"
                                                        : "неудачных проверок: " +
                                                              std::to_string(g_failures))
              << " ===\n";
    return g_failures == 0 ? 0 : 1;
}
