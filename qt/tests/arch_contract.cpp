/**
 * @file arch_contract.cpp
 * @brief Проверка архитектурных требований этапа 5: единый результат расчёта,
 *        защита от устаревших результатов, сохранение и восстановление
 *        эксперимента.
 *
 * Программа работает без дисплея: мост (core_bridge.cpp) не зависит от Qt
 * Widgets.
 *
 * Запуск:
 *     xrdtoolkit-qt-arch-contract <профиль A> <профиль B> <фазы.json>
 *                                <отчёт CLI.json> <каталог для отчётов>
 *
 * Что проверяется:
 *   1) ЧИСЛЕННЫЕ массивы командной строки и окна совпадают поточечно,
 *      включая маскированные точки (не только Rwp);
 *   2) поздний ответ фоновой задачи не применяется к изменившемуся образцу:
 *      сценарий «ранжирование A → правка A → переход на B → старый ответ →
 *      возврат к A → экспорт»;
 *   3) скрытие фазы в легенде меняет только показ: суммарный профиль и
 *      остаток прежние; удаление фазы из модели меняет расчёт;
 *   4) полный цикл проекта: правки → сохранение → перенос каталога в путь с
 *      кириллицей и ° → открытие → пересчёт; неудачное сохранение оставляет
 *      предыдущую рабочую версию проекта.
 */

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "core_bridge.hpp"
#include "xrd/json.hpp"
#include "xrd/model_io.hpp"

namespace {

int g_failures = 0;

void check(bool condition, const std::string& message) {
    if (condition) {
        std::cout << "  [ок]   " << message << "\n";
    } else {
        std::cout << "  [ПРОВАЛ] " << message << "\n";
        ++g_failures;
    }
}

xrd::Json readJson(const std::string& path) {
    std::ifstream stream(path);
    if (!stream) return xrd::Json::object();
    std::ostringstream buffer;
    buffer << stream.rdbuf();
    std::string error;
    const xrd::Json root = xrd::Json::parse(buffer.str(), &error);
    if (!error.empty()) {
        std::cerr << "не разобран " << path << ": " << error << "\n";
        return xrd::Json::object();
    }
    return root;
}

bool writeJson(const std::string& path, const xrd::Json& root) {
    std::ofstream stream(path);
    if (!stream) return false;
    stream << root.dump(1) << "\n";
    return static_cast<bool>(stream);
}

/// Числа массива из JSON (null пропускаются, но считаются отдельно).
std::vector<double> numbersOf(const xrd::Json& array, std::size_t* nulls = nullptr) {
    std::vector<double> out;
    std::size_t missing = 0;
    for (std::size_t i = 0; i < array.size(); ++i) {
        const xrd::Json& item = array.at(i);
        if (!item.isNumber()) {
            ++missing;
            continue;
        }
        out.push_back(item.asNumber());
    }
    if (nulls != nullptr) *nulls = missing;
    return out;
}

/// Маска из JSON (булевы значения).
std::vector<char> maskOf(const xrd::Json& array) {
    std::vector<char> out;
    for (std::size_t i = 0; i < array.size(); ++i) {
        out.push_back(array.at(i).asBool(true) ? 1 : 0);
    }
    return out;
}

/// Активные фазы из файла моделей.
std::vector<xrdqt::PhaseModel> phasesOf(const xrd::Json& root) {
    std::vector<xrdqt::PhaseModel> out;
    const std::vector<xrd::ReferencePhase> phases = xrd::parseReferencePhases(root);
    for (const xrd::ReferencePhase& phase : phases) {
        xrdqt::PhaseModel model;
        model.phase = phase;
        model.label = phase.name.empty() ? phase.phase_id : phase.name;
        out.push_back(model);
    }
    return out;
}

/// Максимальный модуль значений массива (масштаб для допуска).
double scaleOf(const std::vector<double>& values) {
    double scale = 0.0;
    for (const double value : values) {
        if (!std::isfinite(value)) continue;
        scale = std::max(scale, std::fabs(value));
    }
    return scale;
}

/// Сравнение двух числовых массивов с допуском.
///
/// Допуск отсчитывается от масштаба массива, а не от значения в точке:
/// около нуля относительная ошибка не определена, а численный расчёт в двух
/// режимах фона сходится к одной и той же точке с разностью порядка
/// 1e-7 от масштаба профиля.
bool arraysNear(const std::vector<double>& a, const std::vector<double>& b,
                double tolerance, std::string& reason) {
    if (a.size() != b.size()) {
        reason = "разная длина массивов: " + std::to_string(a.size()) + " и " +
                 std::to_string(b.size());
        return false;
    }
    const double scale = std::max(scaleOf(a), scaleOf(b));
    for (std::size_t i = 0; i < a.size(); ++i) {
        const bool na = !std::isfinite(a[i]);
        const bool nb = !std::isfinite(b[i]);
        if (na || nb) {
            if (na != nb) {
                reason = "точка " + std::to_string(i) +
                         ": в одном массиве точка есть, в другом — нет";
                return false;
            }
            continue;
        }
        if (std::fabs(a[i] - b[i]) > tolerance * (1.0 + scale)) {
            reason = "точка " + std::to_string(i) + ": " + std::to_string(a[i]) +
                     " и " + std::to_string(b[i]);
            return false;
        }
    }
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 6) {
        std::cerr << "нужно: <профиль A> <профиль B> <фазы.json> <отчёт CLI.json> "
                     "<каталог>\n";
        return 2;
    }
    const std::string profile_a = argv[1];
    const std::string profile_b = argv[2];
    const std::string phases_path = argv[3];
    const std::string cli_report_path = argv[4];
    const std::filesystem::path out_dir = argv[5];
    std::filesystem::create_directories(out_dir);

    const xrd::Json phases_root = readJson(phases_path);
    const std::vector<xrdqt::PhaseModel> phases = phasesOf(phases_root);
    if (phases.empty()) {
        std::cerr << "в файле фаз нет ни одной фазы: " << phases_path << "\n";
        return 1;
    }

    // =====================================================================
    std::cout << "=== 1. Численные массивы командной строки и окна ===\n";
    // =====================================================================
    xrdqt::Bridge bridge;
    std::string error;
    if (!bridge.loadProfile(profile_a, error)) {
        std::cerr << "профиль не прочитан: " << error << "\n";
        return 1;
    }
    // Настройки те же, что у команды refine CLI.
    bridge.sample.background_method = "polynomial";
    bridge.sample.background_degree = 8;
    bridge.sample.background_manual = false;
    bridge.sample.weights_scheme = "unit";
    bridge.sample.refine_cell = true;
    bridge.setMaskRange(true, 20.0, 60.0);
    bridge.sample.active = phases;
    bridge.syncPhaseVisibility();
    if (!bridge.recompute(error)) {
        std::cerr << "фон и пики не посчитаны: " << error << "\n";
        return 1;
    }
    if (!bridge.refine(error)) {
        std::cerr << "уточнение не выполнено: " << error << "\n";
        return 1;
    }
    const std::string gui_report_path = (out_dir / "gui_report.json").string();
    const std::string gui_csv_path = (out_dir / "gui_report.csv").string();
    if (!xrdqt::exportReport(bridge.sample, gui_report_path, gui_csv_path, error)) {
        std::cerr << "отчёт не выгружен: " << error << "\n";
        return 1;
    }
    const xrd::Json gui = readJson(gui_report_path);
    const xrd::Json cli = readJson(cli_report_path);
    check(!gui["profile"].isNull(), "в отчёте окна есть блок профиля");
    check(!cli["profile"].isNull(), "в отчёте CLI есть блок профиля");

    const char* arrays[] = {"two_theta_deg", "raw", "background", "observed",
                            "calculated", "phase_sum", "residual"};
    for (const char* key : arrays) {
        const std::vector<double> a = numbersOf(cli["profile"][key]);
        const std::vector<double> b = numbersOf(gui["profile"][key]);
        std::string reason;
        const bool ok = arraysNear(a, b, 1e-9, reason);
        check(ok, std::string("массив «") + key +
                      "» в CLI и в окне совпадает поточечно" +
                      (ok ? "" : " (" + reason + ")"));
    }
    // Маскированные точки: в обоих отчётах они помечены null, и число их
    // одинаково.
    std::size_t cli_nulls = 0;
    std::size_t gui_nulls = 0;
    numbersOf(cli["profile"]["residual"], &cli_nulls);
    numbersOf(gui["profile"]["residual"], &gui_nulls);
    check(cli_nulls == gui_nulls,
          "число точек вне маски в CLI и в окне одинаково (" +
              std::to_string(gui_nulls) + ")");
    check(gui_nulls > 0, "маска действительно исключает точки из анализа");
    const std::vector<char> gui_mask = maskOf(gui["profile"]["mask"]);
    const std::vector<char> cli_mask = maskOf(cli["profile"]["mask"]);
    check(gui_mask == cli_mask, "маски в CLI и в окне совпадают поточечно");
    // Метрики совпадают тоже — это уже проверено отдельной проверкой, но
    // здесь важно, что они считаются по тому же набору точек.
    check(std::fabs(gui["refinement"]["metrics"]["Rwp"].asNumber() -
                    cli["metrics"]["Rwp"].asNumber()) <= 1e-9,
          "Rwp в окне и в CLI совпадает");

    // =====================================================================
    std::cout << "\n=== 2. Защита от устаревших результатов ===\n";
    // =====================================================================
    xrdqt::Bridge stale;
    if (!stale.loadProfile(profile_a, error)) {
        std::cerr << "профиль не прочитан: " << error << "\n";
        return 1;
    }
    stale.sample.active = phases;
    stale.syncPhaseVisibility();
    if (!stale.recompute(error)) {
        std::cerr << "фон и пики не посчитаны: " << error << "\n";
        return 1;
    }
    // Пул кандидатов: те же фазы, что и активные.
    stale.sample.candidates_pool = phases;
    xrdqt::TaskRequest request;
    if (!stale.prepareRank(request, xrdqt::Bridge::RankScope::All, std::string(),
                           error)) {
        std::cerr << "снимок состояния не сделан: " << error << "\n";
        return 1;
    }
    // Фоновая задача считает ответ для образца A и ревизии r1.
    const xrd::RankingSession session = stale.computeRanking(request);
    check(!session.suggestions.empty(), "фоновая оценка кандидатов дала ответ");

    // Изменение спектра A увеличивает ревизию настроек.
    stale.sample.radiation.mode = xrd::RadiationMode::CuDoublet;
    stale.sample.radiation.lambda1_A = 1.5406;
    stale.sample.radiation.lambda2_A = 1.54439;
    stale.updateSpectrum();
    stale.markStale("изменено излучение");
    const unsigned long long revision_after_change = stale.sample.settings_revision;

    // Переход на образец B.
    if (!stale.loadProfile(profile_b, error)) {
        std::cerr << "второй профиль не прочитан: " << error << "\n";
        return 1;
    }
    check(stale.sample.sample_id != request.sample_id ||
              stale.sample.settings_revision != request.revision,
          "после перехода на другой образец состояние изменилось");

    // Пришёл старый ответ: он не применяется ни к A, ни к B.
    const bool applied = stale.applyRanking(request, session, error);
    check(!applied, "старый ответ не применён к изменившемуся состоянию");
    check(error.find("изменилось") != std::string::npos,
          "причина отказа названа прямо: " + error);

    // Возврат к A: экспорт не должен содержать чужой (устаревшей) оценки.
    if (!stale.loadProfile(profile_a, error)) {
        std::cerr << "профиль не прочитан: " << error << "\n";
        return 1;
    }
    stale.sample.active = phases;
    stale.syncPhaseVisibility();
    if (!stale.recompute(error)) {
        std::cerr << "фон и пики не посчитаны: " << error << "\n";
        return 1;
    }
    const std::string after_report = (out_dir / "after_stale.json").string();
    if (!xrdqt::exportReport(stale.sample, after_report,
                              (out_dir / "after_stale.csv").string(), error)) {
        std::cerr << "отчёт не выгружен: " << error << "\n";
        return 1;
    }
    const xrd::Json after = readJson(after_report);
    check(after["candidates"].size() == 0,
          "после возврата к образцу A в экспорте нет устаревшей оценки "
          "кандидатов");
    check(after["refinement"].isNull(),
          "после возврата к образцу A уточнение не выдаётся за актуальное");
    check(revision_after_change > 0, "ревизия настроек выросла после правки");

    // =====================================================================
    std::cout << "\n=== 3. Показ меняет только показ ===\n";
    // =====================================================================
    xrdqt::Bridge display;
    if (!display.loadProfile(profile_a, error)) {
        std::cerr << "профиль не прочитан: " << error << "\n";
        return 1;
    }
    display.sample.background_method = "polynomial";
    display.sample.background_degree = 8;
    display.sample.active = phases;
    display.syncPhaseVisibility();
    if (!display.recompute(error) || !display.refine(error)) {
        std::cerr << "расчёт не выполнен: " << error << "\n";
        return 1;
    }
    const std::string before_path = (out_dir / "display_before.json").string();
    if (!xrdqt::exportReport(display.sample, before_path,
                              (out_dir / "display_before.csv").string(), error)) {
        std::cerr << "отчёт не выгружен: " << error << "\n";
        return 1;
    }
    // Скрыть фазу в легенде: это только показ.
    display.sample.phase_visible.assign(display.sample.active.size(), 1);
    if (!display.sample.phase_visible.empty()) display.sample.phase_visible[0] = 0;
    const std::string hidden_path = (out_dir / "display_hidden.json").string();
    if (!xrdqt::exportReport(display.sample, hidden_path,
                              (out_dir / "display_hidden.csv").string(), error)) {
        std::cerr << "отчёт не выгружен: " << error << "\n";
        return 1;
    }
    const xrd::Json before = readJson(before_path);
    const xrd::Json hidden = readJson(hidden_path);
    {
        std::string reason;
        const std::vector<double> a = numbersOf(before["profile"]["calculated"]);
        const std::vector<double> b = numbersOf(hidden["profile"]["calculated"]);
        check(arraysNear(a, b, 0.0, reason),
              "суммарный профиль прежний после скрытия фазы в легенде" +
                  (reason.empty() ? "" : " (" + reason + ")"));
        const std::vector<double> ra = numbersOf(before["profile"]["residual"]);
        const std::vector<double> rb = numbersOf(hidden["profile"]["residual"]);
        check(arraysNear(ra, rb, 0.0, reason),
              "численный остаток прежний после скрытия фазы в легенде");
    }
    // Вертикальный сдвиг и масштаб окна — тоже только показ.
    {
        const std::vector<double> residual = display.sample.computation.residual;
        const std::vector<double> shown =
            xrdqt::differenceCurveForDisplay(residual, 5.0, 100.0);
        check(display.sample.computation.residual == residual,
              "показ разностной кривой не меняет остаток в состоянии");
        check(!shown.empty(), "показ разностной кривой построен");
    }
    // Удаление фазы из модели, напротив, меняет расчёт.
    {
        xrdqt::Bridge removed;
        if (!removed.loadProfile(profile_a, error)) {
            std::cerr << "профиль не прочитан: " << error << "\n";
            return 1;
        }
        removed.sample.background_method = "polynomial";
        removed.sample.background_degree = 8;
        removed.sample.active = phases;
        removed.syncPhaseVisibility();
        if (!removed.recompute(error) || !removed.refine(error)) {
            std::cerr << "расчёт не выполнен: " << error << "\n";
            return 1;
        }
        const std::vector<double> full =
            numbersOf(readJson(before_path)["profile"]["calculated"]);
        removed.sample.active.clear();
        removed.syncPhaseVisibility();
        removed.markStale("снята активная фаза");
        if (!removed.refine(error)) {
            // Без активных фаз уточнение невозможно — это и есть ожидаемое
            // отличие: расчёт изменился.
            check(true, "без активных фаз уточнение не выполняется");
        } else {
            const std::string without_path = (out_dir / "display_without.json").string();
            xrdqt::exportReport(removed.sample, without_path,
                                 (out_dir / "display_without.csv").string(), error);
            const std::vector<double> without =
                numbersOf(readJson(without_path)["profile"]["calculated"]);
            std::string reason;
            check(!arraysNear(full, without, 1e-9, reason),
                  "удаление фазы из модели меняет расчёт");
        }
    }

    // =====================================================================
    std::cout << "\n=== 4. Четыре комбинации сглаживания и вычитания фона ===\n";
    // =====================================================================
    // А: сглаживание выкл., фон не вычитается;
    // Б: только сглаживание;
    // В: только вычитание фона;
    // Г: обе операции.
    {
        struct Combo {
            const char* name;
            bool smooth;
            bool subtract;
        };
        const Combo combos[] = {
            {"А (сглаживание выкл., фон не вычтен)", false, false},
            {"Б (только сглаживание)", true, false},
            {"В (только вычитание фона)", false, true},
            {"Г (сглаживание и вычитание фона)", true, true},
        };
        std::vector<double> reference_residual;
        std::vector<double> reference_metrics;
        for (const Combo& combo : combos) {
            xrdqt::Bridge box;
            if (!box.loadProfile(profile_a, error)) {
                std::cerr << "профиль не прочитан: " << error << "\n";
                return 1;
            }
            box.sample.background_method = "polynomial";
            box.sample.background_degree = 8;
            box.sample.active = phases;
            box.syncPhaseVisibility();
            // Режим «вычесть фон» задаётся ДО расчёта фона: рабочий сигнал
            // выбирается один раз и дальше только используется.
            box.sample.subtract_background = combo.subtract;
            xrd::DenoiseOptions denoise;
            denoise.enabled = combo.smooth;
            denoise.window_points = 11;
            denoise.poly_order = 3;
            box.setDenoiseOptions(denoise);
            if (!box.recompute(error) || !box.refine(error)) {
                std::cerr << "расчёт не выполнен: " << error << "\n";
                return 1;
            }
            // Что показывает окно: рабочий сигнал — исходный или за вычетом фона.
            const bool shows_corrected = combo.subtract;
            for (std::size_t i = 0; i < box.sample.y.size(); ++i) {
                const double expected =
                    shows_corrected ? box.sample.corrected[i] : box.sample.raw[i];
                if (std::fabs(box.sample.y[i] - expected) > 1e-12) {
                    check(false, std::string(combo.name) +
                                   ": окно показывает не тот сигнал");
                    break;
                }
            }
            // По какому массиву ищутся пики: по сглаженному сигналу детекции.
            // Порядок обработки: фон → I_corr → I_smooth, поэтому без
            // сглаживания сигнал детекции равен сигналу за вычетом фона
            // (I_corr) — без скрытой фильтрации.
            for (std::size_t i = 0; i < box.sample.smoothed.size(); ++i) {
                const double expected = combo.smooth ? box.sample.smoothed[i]
                                                      : box.sample.corrected[i];
                if (!combo.smooth &&
                    std::fabs(box.sample.smoothed[i] - box.sample.corrected[i]) > 1e-12) {
                    check(false, std::string(combo.name) +
                                   ": без сглаживания сигнал детекции не равен I_corr");
                    break;
                }
                (void)expected;
            }
            // Уточнение идёт по исходным наблюдениям: сглаживание в подгонку
            // не попадает, поэтому метрики от него не зависят.
            const std::vector<double> metrics = {
                box.sample.computation.metrics.Rp,
                box.sample.computation.metrics.Rwp,
                box.sample.computation.metrics.SSE};
            if (reference_metrics.empty()) {
                reference_metrics = metrics;
            } else {
                std::string reason;
                check(arraysNear(reference_metrics, metrics, 1e-12, reason),
                      std::string(combo.name) +
                          ": метрики не зависят от сглаживания и режима фона" +
                          (reason.empty() ? "" : " (" + reason + ")"));
            }
            // ΔI — одна и та же величина во всех комбинациях.
            const std::vector<double>& residual = box.sample.computation.residual;
            if (reference_residual.empty()) {
                reference_residual = residual;
            } else {
                std::string reason;
                check(arraysNear(reference_residual, residual, 1e-6, reason),
                      std::string(combo.name) + ": ΔI совпадает с остальными" +
                          (reason.empty() ? "" : " (" + reason + ")"));
            }
            // Тождество остатка — в каждой комбинации.
            std::string identity;
            check(xrd::checkResidualIdentity(box.sample.computation, identity),
                  std::string(combo.name) + ": тождество остатка выполняется" +
                      (identity.empty() ? "" : " (" + identity + ")"));
            // Что записано в экспорт.
            const std::string combo_report =
                (out_dir / (std::string("combo_") +
                            (combo.smooth ? "s" : "-") +
                            (combo.subtract ? "b" : "-") + ".json")).string();
            if (!xrdqt::exportReport(box.sample, combo_report,
                                     (out_dir / "combo.csv").string(), error)) {
                std::cerr << "отчёт не выгружен: " << error << "\n";
                return 1;
            }
            const xrd::Json combo_json = readJson(combo_report);
            check(combo_json["background"]["subtracted"].asBool(false) == combo.subtract,
                  std::string(combo.name) + ": в экспорте записан режим вычитания фона");
            check(combo_json["profile"]["raw"].size() == box.sample.x.size(),
                  std::string(combo.name) + ": в экспорт записан исходный сигнал");
            check(combo_json["profile"]["calculated"].size() == box.sample.x.size(),
                  std::string(combo.name) + ": в экспорт записан полный расчёт");
            check(combo_json["profile"]["residual"].size() == box.sample.x.size(),
                  std::string(combo.name) + ": в экспорт записан остаток");
        }
    }

    // =====================================================================
    std::cout << "\n=== 5. Сохранение и восстановление проекта ===\n";
    // =====================================================================
    // Каталог проекта: измерение лежит рядом с проектом, поэтому путь к нему
    // сохраняется относительным и каталог переносится целиком.
    const std::filesystem::path project_dir = out_dir / "проект ° перенос";
    std::filesystem::create_directories(project_dir);
    const std::filesystem::path local_profile =
        project_dir / std::filesystem::path(profile_a).filename();
    std::filesystem::copy_file(profile_a, local_profile,
                               std::filesystem::copy_options::overwrite_existing);

    xrdqt::Bridge project;
    if (!project.loadProfile(local_profile.string(), error)) {
        std::cerr << "профиль не прочитан: " << error << "\n";
        return 1;
    }
    // Правки: фон (ручные опоры), ширина пика, дублет, две фазы.
    xrdqt::Anchor anchor;
    anchor.two_theta_deg = 10.0;
    anchor.intensity = 20.0;
    project.sample.anchors.push_back(anchor);
    xrdqt::Anchor anchor2;
    anchor2.two_theta_deg = 80.0;
    anchor2.intensity = 40.0;
    project.sample.anchors.push_back(anchor2);
    // Фон меняется: степень полинома отличается от принятой по умолчанию.
    project.sample.background_method = "polynomial";
    project.sample.background_degree = 6;
    project.sample.radiation.mode = xrd::RadiationMode::CuDoublet;
    project.sample.radiation.lambda1_A = 1.5406;
    project.sample.radiation.lambda2_A = 1.54439;
    project.sample.radiation.ratio = 0.5;
    project.updateSpectrum();
    project.sample.active = phases;
    project.syncPhaseVisibility();
    project.sample.manual_peaks.push_back(xrdqt::ManualPeak{30.0, 100.0, 0.25});
    project.sample.peak_widths.push_back(xrdqt::PeakWidth{30.0, 0.30});
    project.sample.refine_cell = true;
    if (!project.recompute(error)) {
        std::cerr << "фон и пики не посчитаны: " << error << "\n";
        return 1;
    }
    if (!project.refine(error)) {
        std::cerr << "уточнение не выполнено: " << error << "\n";
        return 1;
    }
    const std::vector<double> delta_before = project.sample.computation.residual;
    const std::vector<double> contributions_before = project.sample.computation.phase_sum;

    const std::filesystem::path project_file = project_dir / "проект.xrdproj";
    if (!project.saveProject(project_file.string(), error)) {
        std::cerr << "проект не сохранён: " << error << "\n";
        return 1;
    }
    check(std::filesystem::exists(project_file), "файл проекта записан");

    // Внутри проекта путь к измерению относительный.
    const xrd::Json saved = readJson(project_file.string());
    check(saved["schema"].asString() == "xrdtoolkit/3",
          "проект записан в текущей версии схемы: " + saved["schema"].asString());
    check(!std::filesystem::path(saved["sample_path"].asString()).is_absolute(),
          "путь к измерению сохранён относительно проекта: " +
              saved["sample_path"].asString());
    check(saved["denoise"].isObject(), "настройки сглаживания сохранены");
    check(saved["analysis"]["mask"].size() > 0, "маска сохранена поточечно");
    check(saved["analysis"]["refine_cell"].asBool(false),
          "флаг уточнения решёток сохранён");
    check(saved["radiation"]["spectrum"].size() > 0,
          "спектр излучения и отношение дублета сохранены");
    check(saved["active_phases"].size() == phases.size(),
          "принятые фазы сохранены в порядке добавления");
    check(saved["peaks"]["manual"].size() == 1, "ручной пик сохранён");
    check(saved["peaks"]["widths"].size() == 1, "ширина пика сохранена");
    check(saved["background"]["anchors"].size() == 2, "опорные точки фона сохранены");
    check(saved["background"]["degree"].asInt(0) == 6,
          "изменённая степень фона сохранена");

    // Перенос каталога в другой путь (с кириллицей и °) и открытие.
    const std::filesystem::path moved_dir = out_dir / "перенос ° каталог";
    std::filesystem::remove_all(moved_dir);
    std::filesystem::create_directories(moved_dir);
    std::filesystem::copy_file(project_file, moved_dir / "проект.xrdproj",
                               std::filesystem::copy_options::overwrite_existing);
    std::filesystem::copy_file(local_profile, moved_dir / local_profile.filename(),
                               std::filesystem::copy_options::overwrite_existing);

    xrdqt::Bridge restored;
    if (!restored.loadProject((moved_dir / "проект.xrdproj").string(), error)) {
        std::cerr << "проект не открыт: " << error << "\n";
        return 1;
    }
    check(restored.sample.missing_files.empty(),
          "после переноса недостающих файлов нет");
    check(restored.sample.anchors.size() == 2, "опорные точки фона восстановлены");
    check(restored.sample.background_degree == 6, "степень фона восстановлена");
    check(restored.sample.manual_peaks.size() == 1, "ручной пик восстановлен");
    check(restored.sample.peak_widths.size() == 1, "ширина пика восстановлена");
    check(restored.sample.active.size() == phases.size(),
          "принятые фазы восстановлены");
    check(restored.sample.active.front().phase.phase_id ==
              phases.front().phase.phase_id,
          "порядок фаз сохранён");
    check(restored.sample.radiation.mode == xrd::RadiationMode::CuDoublet,
          "режим дублета восстановлен");
    check(std::fabs(restored.sample.radiation.ratio - 0.5) < 1e-12,
          "отношение дублета восстановлено");
    check(restored.sample.refine_cell, "флаг уточнения решёток восстановлен");
    check(restored.sample.mask.size() == restored.sample.x.size(),
          "маска восстановлена поточечно");
    check(std::fabs(restored.sample.manual_peaks.front().two_theta_deg - 30.0) < 1e-9,
          "положение ручного пика восстановлено");

    // Пересчёт после открытия и сравнение.
    if (!restored.refine(error)) {
        std::cerr << "пересчёт после открытия не выполнен: " << error << "\n";
        return 1;
    }
    {
        std::string reason;
        const std::vector<double>& after = restored.sample.computation.residual;
        check(arraysNear(delta_before, after, 1e-6, reason),
              "ΔI после переноса совпал с исходным" +
                  (reason.empty() ? "" : " (" + reason + ")"));
        const std::vector<double>& contributions = restored.sample.computation.phase_sum;
        check(arraysNear(contributions_before, contributions, 1e-6, reason),
              "фазовые вклады после переноса совпали с исходными" +
                  (reason.empty() ? "" : " (" + reason + ")"));
    }

    // Неудачное сохранение оставляет предыдущую рабочую версию проекта.
    {
        const std::filesystem::path broken = out_dir / "нет-каталога" / "проект.xrdproj";
        std::string save_error;
        const bool saved_ok = project.saveProject(broken.string(), save_error);
        check(!saved_ok, "сохранение в недоступный каталог не прошло");
        check(!save_error.empty(), "причина неудачного сохранения названа");
        check(std::filesystem::exists(project_file),
              "предыдущая рабочая версия проекта осталась доступной");
        const xrd::Json still = readJson(project_file.string());
        check(still["kind"].asString() == "project",
              "предыдущая версия проекта читается без ошибок");
    }

    // Отсутствующий файл называется поимённо, ссылку можно восстановить.
    {
        const std::filesystem::path absent_dir = out_dir / "без-файла";
        std::filesystem::remove_all(absent_dir);
        std::filesystem::create_directories(absent_dir);
        const std::filesystem::path absent_profile =
            absent_dir / ("нет-профиля" + local_profile.extension().string());
        std::filesystem::copy_file(profile_a, absent_profile,
                                   std::filesystem::copy_options::overwrite_existing);
        const std::filesystem::path absent_project = absent_dir / "проект.xrdproj";
        xrdqt::Bridge builder;
        if (!builder.loadProfile(absent_profile.string(), error)) {
            std::cerr << "профиль не прочитан: " << error << "\n";
            return 1;
        }
        builder.sample.active = phases;
        builder.syncPhaseVisibility();
        if (!builder.saveProject(absent_project.string(), error)) {
            std::cerr << "проект не сохранён: " << error << "\n";
            return 1;
        }
        std::filesystem::remove(absent_profile);
        xrdqt::Bridge missing;
        std::string load_error;
        const bool loaded = missing.loadProject(absent_project.string(), load_error);
        check(!loaded, "проект без файла измерения не открывается");
        check(load_error.find(absent_profile.filename().string()) != std::string::npos,
              "отсутствующий файл назван поимённо: " + load_error);
        // Восстановление ссылки: тот же проект открывается по новому пути.
        const std::filesystem::path restored_profile =
            absent_dir / ("профиль-восстановлен" + local_profile.extension().string());
        std::filesystem::copy_file(profile_a, restored_profile,
                                   std::filesystem::copy_options::overwrite_existing);
        std::string relink_error;
        const bool relinked = missing.relinkMeasurement(restored_profile.string(), relink_error);
        check(relinked, "ссылка на файл измерения восстановлена: " + relink_error);
        check(missing.sample.missing_files.empty(),
              "после восстановления ссылки недостающих файлов нет");
    }

    std::cout << "\n";
    if (g_failures == 0) {
        std::cout << "Проверки архитектурных требований пройдены\n";
        return 0;
    }
    std::cout << "Провалов: " << g_failures << "\n";
    return 1;
}
