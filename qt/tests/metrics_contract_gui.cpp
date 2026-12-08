/**
 * @file metrics_contract_gui.cpp
 * @brief Согласованность остатка и метрик: отчёт окна против отчёта команды
 *        refine CLI и проверка влияния показа разностной кривой на экспорт.
 *
 * Программа работает без дисплея: мост (core_bridge.cpp) не зависит от Qt
 * Widgets, поэтому проверка запускается и на машине без графики.
 *
 * Запуск:
 *     xrdtoolkit-qt-metrics-contract <профиль> <фазы.json> <отчёт CLI.json>
 *                                  <каталог для отчёта окна>
 *
 * Что проверяется:
 *   1) метрики окна и метрики команды refine CLI совпадают по одним и тем же
 *      настройкам (тот же профиль, тот же фон, та же фаза, те же веса);
 *   2) остаток в экспорте равен Iнабл − Iрасч по тем же точкам, по которым
 *      посчитаны метрики, а SSE/RMSE/Rp пересчитываются из экспорта;
 *   3) вертикальный масштаб и смещение разностной кривой (только показ) не
 *      меняют экспортируемые остатки и метрики;
 *   4) недоступные статистические величины — null с причиной.
 */

#include <cmath>
#include <fstream>
#include <iostream>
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

/// Число с 12 знаками после запятой — для сравнения чисел из отчётов.
std::string number(double value) {
    std::ostringstream stream;
    stream.setf(std::ios::scientific);
    stream.precision(12);
    stream << value;
    return stream.str();
}

/// Читает JSON-файл; при ошибке возвращает пустой объект.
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

/// Записывает JSON в файл.
bool writeJson(const std::string& path, const xrd::Json& root) {
    std::ofstream stream(path);
    if (!stream) return false;
    stream << root.dump(1) << "\n";
    return static_cast<bool>(stream);
}

/// Числа массива из JSON (пустые и null пропускаются).
std::vector<double> numbersOf(const xrd::Json& array) {
    std::vector<double> out;
    for (std::size_t i = 0; i < array.size(); ++i) {
        const xrd::Json& item = array.at(i);
        if (!item.isNumber()) continue;
        out.push_back(item.asNumber());
    }
    return out;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "нужно: <профиль> <фазы.json> <отчёт CLI.json> <каталог>\n";
        return 2;
    }
    const std::string profile_path = argv[1];
    const std::string phases_path = argv[2];
    const std::string cli_report_path = argv[3];
    const std::string out_dir = argv[4];

    xrdqt::Bridge bridge;
    std::string error;
    std::cout << "=== 1. Образец и уточнение в окне ===\n";
    if (!bridge.loadProfile(profile_path, error)) {
        std::cerr << "профиль не прочитан: " << error << "\n";
        return 1;
    }
    // Настройки те же, что у команды refine CLI: фон полиномом степени 8.
    bridge.sample.background_method = "polynomial";
    bridge.sample.background_degree = 8;
    bridge.sample.background_manual = false;
    if (!bridge.recompute(error)) {
        std::cerr << "фон не посчитан: " << error << "\n";
        return 1;
    }
    // Активная фаза — из того же файла фаз, что и у команды refine CLI.
    const xrd::Json phases_root = readJson(phases_path);
    const std::vector<xrd::ReferencePhase> phases = xrd::parseReferencePhases(phases_root);
    if (phases.empty()) {
        std::cerr << "в файле фаз нет ни одной фазы: " << phases_path << "\n";
        return 1;
    }
    bridge.sample.active.clear();
    for (const xrd::ReferencePhase& phase : phases) {
        xrdqt::PhaseModel model;
        model.phase = phase;
        model.label = phase.name.empty() ? phase.phase_id : phase.name;
        bridge.sample.active.push_back(model);
    }
    // Равные веса, без маски — как в команде refine CLI.
    bridge.sample.weights_scheme = "unit";
    bridge.sample.mask.assign(bridge.sample.x.size(), 1);
    if (!bridge.refine(error)) {
        std::cerr << "уточнение не выполнено: " << error << "\n";
        return 1;
    }
    std::cout << "  точек: " << bridge.sample.x.size()
              << ", метрик окна: Rp = " << bridge.sample.refinement.metrics.Rp
              << ", Rwp = " << bridge.sample.refinement.metrics.Rwp << "\n";

    std::cout << "\n=== 2. Экспорт отчёта окна ===\n";
    const std::string gui_report_path = out_dir + "/gui_report.json";
    const std::string gui_csv_path = out_dir + "/gui_report.csv";
    if (!xrdqt::exportReport(bridge.sample, gui_report_path, gui_csv_path, error)) {
        std::cerr << "отчёт не выгружен: " << error << "\n";
        return 1;
    }
    const xrd::Json gui = readJson(gui_report_path);
    const xrd::Json& gui_metrics = gui["refinement"]["metrics"];
    const xrd::Json& gui_reasons = gui["refinement"]["metrics_reasons"];
    check(!gui_metrics.isNull(), "в отчёте окна есть блок метрик");

    std::cout << "\n=== 3. Метрики окна и команды refine CLI ===\n";
    const xrd::Json cli = readJson(cli_report_path);
    const xrd::Json& cli_metrics = cli["metrics"];
    const char* keys[] = {"Rp", "Rwp", "SSE", "RMSE", "weighted_SSE",
                           "Rexp", "GOF", "chi2", "chi2_red",
                           "n_observations", "n_independent_parameters",
                           "n_degrees_of_freedom", "weights_scheme"};
    bool same = true;
    for (const char* key : keys) {
        const xrd::Json& a = gui_metrics[key];
        const xrd::Json& b = cli_metrics[key];
        bool equal = false;
        if (a.isNumber() && b.isNumber()) {
            equal = (number(a.asNumber()) == number(b.asNumber()));
        } else if (a.isString() && b.isString()) {
            equal = (a.asString() == b.asString());
        } else if (a.isNull() && b.isNull()) {
            equal = true;
        }
        if (!equal) {
            same = false;
            std::cout << "    " << key << ": окно = " << a.dump()
                      << ", CLI = " << b.dump() << "\n";
        }
    }
    check(same, "метрики окна и CLI совпадают по всем полям блока metrics");
    check(gui_metrics["r_factor_scale"].asString() ==
              cli_metrics["r_factor_scale"].asString(),
          "шкала R-факторов в окне и в CLI совпадает");
    check(gui_reasons["chi2"].asString() == cli["metrics_reasons"]["chi2"].asString(),
          "причина недоступности χ² в окне и в CLI совпадает");
    check(gui_reasons["chi2_red"].asString() ==
              cli["metrics_reasons"]["chi2_red"].asString(),
          "причина недоступности χ²red в окне и в CLI совпадает");
    check(gui_reasons["Rexp"].asString() == cli["metrics_reasons"]["Rexp"].asString() &&
              gui_reasons["GOF"].asString() == cli["metrics_reasons"]["GOF"].asString(),
          "причины недоступности Rexp и GOF в окне и в CLI совпадают");

    std::cout << "\n=== 4. Остаток и метрики — по одному набору точек ===\n";
    const std::vector<double> observed = numbersOf(gui["profile"]["observed"]);
    const std::vector<double> calculated = numbersOf(gui["profile"]["calculated"]);
    const std::vector<double> residual = numbersOf(gui["profile"]["residual"]);
    check(observed.size() == calculated.size() &&
              calculated.size() == residual.size() &&
              observed.size() == bridge.sample.x.size(),
          "в экспорте одинаковое число точек в observed, calculated и residual");
    double sse = 0.0;
    double sum_abs = 0.0;
    double sum_observed_abs = 0.0;
    bool signs_ok = true;
    bool equals_ok = true;
    for (std::size_t i = 0; i < residual.size(); ++i) {
        const double expected = observed[i] - calculated[i];
        if (std::fabs(expected - residual[i]) > 1e-9 * (1.0 + std::fabs(expected))) {
            equals_ok = false;
        }
        if (expected < 0.0 && residual[i] >= 0.0) signs_ok = false;
        if (expected > 0.0 && residual[i] <= 0.0) signs_ok = false;
        sse += residual[i] * residual[i];
        sum_abs += std::fabs(residual[i]);
        sum_observed_abs += std::fabs(observed[i]);
    }
    check(equals_ok, "остаток в экспорте равен Iнабл − Iрасч поточечно");
    check(signs_ok, "знаки остатка совпадают со знаками Iнабл − Iрасч");
    check(std::fabs(gui_metrics["SSE"].asNumber() - sse) <=
              1e-6 * (1.0 + sse),
          "SSE метрик совпадает с SSE, посчитанным по экспортированному остатку");
    check(std::fabs(gui_metrics["RMSE"].asNumber() -
                    std::sqrt(sse / static_cast<double>(residual.size()))) <=
              1e-9 * (1.0 + gui_metrics["RMSE"].asNumber()),
          "RMSE метрик совпадает с RMSE, посчитанным по экспортированному остатку");
    check(std::fabs(gui_metrics["Rp"].asNumber() - sum_abs / sum_observed_abs) <=
              1e-9 * (1.0 + gui_metrics["Rp"].asNumber()),
          "Rp метрик совпадает с Rp, посчитанным по экспортированному остатку");

    std::cout << "\n=== 5. Показ разностной кривой не меняет экспорт ===\n";
    const std::vector<double> raw_residual = bridge.sample.refinement.residual;
    const std::vector<double> shown = xrdqt::differenceCurveForDisplay(raw_residual, 5.0, 100.0);
    bool shifted = false;
    for (std::size_t i = 0; i < shown.size(); ++i) {
        if (!std::isfinite(shown[i])) continue;
        if (std::fabs(shown[i] - raw_residual[i]) > 1e-12) shifted = true;
    }
    check(shifted, "показ со смещением действительно смещает кривую");
    check(raw_residual == bridge.sample.refinement.residual,
          "остаток в состоянии образца не изменён показом");
    const std::string second_report = out_dir + "/gui_report_after_shift.json";
    if (!xrdqt::exportReport(bridge.sample, second_report, gui_csv_path, error)) {
        std::cerr << "повторный экспорт не выполнен: " << error << "\n";
        return 1;
    }
    const xrd::Json gui_after = readJson(second_report);
    const std::vector<double> residual_after = numbersOf(gui_after["profile"]["residual"]);
    bool residual_same = residual_after.size() == residual.size();
    for (std::size_t i = 0; residual_same && i < residual.size(); ++i) {
        if (number(residual_after[i]) != number(residual[i])) residual_same = false;
    }
    check(residual_same, "экспортированный остаток до и после смещения совпадает");
    check(number(gui_after["refinement"]["metrics"]["SSE"].asNumber()) ==
              number(gui_metrics["SSE"].asNumber()),
          "SSE в отчёте до и после смещения совпадает");

    std::cout << "\n=== 6. Недоступные величины — null с причиной ===\n";
    if (!bridge.sample.has_sigma) {
        check(gui_metrics["chi2"].isNull(), "χ² без σ — null");
        check(gui_metrics["chi2_red"].isNull(), "χ²red без σ — null");
        check(gui_metrics["Rexp"].isNull(), "Rexp без σ — null");
        check(gui_metrics["GOF"].isNull(), "GOF без σ — null");
        check(!gui_reasons["chi2"].asString().empty(),
              "у χ² указана причина недоступности");
        check(gui_reasons["chi2"].asString().find("σ") != std::string::npos,
              "причина недоступности χ² называет отсутствие σ");
        check(gui_metrics["weights_scheme"].asString() == "unit",
              "схема весов — равные (unit)");
        check(!gui["refinement"]["objective"]["value"].isNull(),
              "значение целевой функции показано отдельно");
    }

    std::cout << "\n";
    if (g_failures == 0) {
        std::cout << "Проверки согласованности метрик пройдены\n";
        return 0;
    }
    std::cout << "Провалов: " << g_failures << "\n";
    return 1;
}