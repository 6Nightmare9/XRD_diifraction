/**
 * @file groups_contract.cpp
 * @brief Контракт наблюдаемых групп в окне: решение по группе, подробности,
 *        отображение и сохранение проекта.
 *
 * Программа работает без дисплея (платформа offscreen) и проверяет:
 *
 *   1) совместная подгонка по всей кривой (фон → I_corr → I_smooth → пики →
 *      I_fit) считается ядром и даёт компоненты разложения;
 *   2) по компонентам собираются наблюдаемые группы, и у каждой группы
 *      есть решение (одна компонента / несколько / неоднозначно) и причина;
 *   3) панель групп показывает те же числа, что и слой отображения, а на
 *      графике группы разведены по сериям;
 *   4) проект сохраняется и открывается повторно: группы, расчётная кривая
 *      и остатки восстанавливаются, а экспорт содержит тот же блок групп;
 *   5) старый проект без блока групп читается (группы пересобираются).
 *
 * Запуск:
 *     xrdtoolkit-qt-groups-contract <профиль> <каталог для отчётов>
 */

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include <QApplication>

#include "core_bridge.hpp"
#include "group_view.hpp"
#include "panels/groups_panel.hpp"
#include "plotpanel.hpp"

namespace {

int g_failures = 0;

void check(bool condition, const std::string& message) {
    if (condition) {
        std::cout << "  [ок]    " << message << "\n";
    } else {
        std::cout << "  [ПРОВАЛ] " << message << "\n";
        ++g_failures;
    }
}

/// Максимальное расхождение двух массивов.
double maxDifference(const std::vector<double>& a, const std::vector<double>& b) {
    double worst = 0.0;
    const std::size_t count = std::min(a.size(), b.size());
    for (std::size_t i = 0; i < count; ++i) {
        worst = std::max(worst, std::fabs(a[i] - b[i]));
    }
    return worst;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "использование: " << argv[0] << " <профиль> <каталог>\n";
        return 2;
    }
    QApplication app(argc, argv);
    const std::string profile = argv[1];
    const std::filesystem::path out_dir = argv[2];
    std::filesystem::create_directories(out_dir);

    // --- 1. Совместная подгонка по всей кривой -----------------------------
    xrdqt::Bridge bridge;
    std::string error;
    if (!bridge.loadProfile(std::filesystem::absolute(profile).string(), error)) {
        std::cerr << "профиль не прочитан: " << error << "\n";
        return 1;
    }
    xrdqt::TaskRequest request;
    check(bridge.prepareCurve(request, error),
          "запрос совместной подгонки собран (фон → I_corr → I_smooth → пики)");
    const xrd::ProfileComputation computation = bridge.computeCurve(request);
    check(computation.ok(),
          "совместная подгонка по всей кривой посчитана ядром" +
              (computation.ok() ? std::string()
                                : std::string(": ") + computation.error));
    check(bridge.applyCurve(request, computation, error),
          "результат применён к текущему образцу");
    check(!bridge.sample.components.empty(),
          "компоненты разложения получены (" +
              std::to_string(bridge.sample.components.size()) + ")");
    check(!bridge.sample.fit_curve.empty(), "расчётная кривая I_fit построена");

    // --- 2. Наблюдаемые группы ----------------------------------------------
    const std::vector<xrdqt::ObservedGroupView>& groups = bridge.sample.groups;
    check(!groups.empty(),
          "наблюдаемые группы собраны (" + std::to_string(groups.size()) + ")");
    bool reasons_present = true;
    bool models_valid = true;
    bool areas_consistent = true;
    bool order_valid = true;
    for (std::size_t i = 0; i < groups.size(); ++i) {
        const xrdqt::ObservedGroupView& group = groups[i];
        if (group.decision_reason.empty()) reasons_present = false;
        if (group.chosen_model != "single" && group.chosen_model != "extended") {
            models_valid = false;
        }
        if (group.components.empty()) models_valid = false;
        double sum = 0.0;
        for (const xrdqt::GroupComponentView& component : group.components) {
            sum += component.area;
        }
        if (std::fabs(sum - group.total_area) > 1e-6 * std::max(1.0, std::fabs(sum))) {
            areas_consistent = false;
        }
        if (i > 0 && group.two_theta_deg < groups[i - 1].two_theta_deg) order_valid = false;
    }
    check(reasons_present, "у каждой группы есть причина решения");
    check(models_valid, "модель группы указана явно (одна компонента или несколько)");
    check(areas_consistent, "суммарная площадь группы равна сумме площадей компонент");
    check(order_valid, "группы идут в порядке 2θ");
    {
        // Подпись решения: одна компонента / несколько / неоднозначно.
        xrdqt::ObservedGroupView single;
        single.components.resize(1);
        single.chosen_model = "single";
        xrdqt::ObservedGroupView extended;
        extended.components.resize(2);
        extended.chosen_model = "extended";
        xrdqt::ObservedGroupView ambiguous;
        ambiguous.components.resize(2);
        ambiguous.chosen_model = "extended";
        ambiguous.ambiguous = true;
        check(xrdqt::groupDecisionKey(single) == "single",
              "решение «одна компонента» распознаётся");
        check(xrdqt::groupDecisionKey(extended) == "extended",
              "решение «несколько компонент» распознаётся");
        check(xrdqt::groupDecisionKey(ambiguous) == "ambiguous",
              "решение «неоднозначно» распознаётся");
        check(xrdqt::groupDecisionLabel(single) == "одна компонента",
              "подпись решения «одна компонента»");
        check(xrdqt::groupDecisionLabel(ambiguous) == "неоднозначно",
              "подпись решения «неоднозначно»");
    }

    // --- 3. Отображение: панель групп и график -------------------------------
    {
        xrdqt::GroupsPanel panel;
        panel.setGroups(groups);
        check(panel.groupCount() == static_cast<int>(groups.size()),
              "панель показывает все группы (" + std::to_string(panel.groupCount()) +
                  ")");
        check(!panel.groupRowText(0).isEmpty(),
              "строка группы в панели непустая");
        check(panel.decisionReason(0) ==
                  QString::fromStdString(groups.front().decision_reason),
              "панель показывает причину решения группы");
        panel.setSelectedGroup(0);
        check(panel.selectedGroup() == 0, "выделение группы работает");
        check(!panel.selectedSummary().isEmpty(),
              "сводка по выделенной группе непустая");
    }
    {
        xrdqt::PlotPanel plot;
        plot.refresh(bridge);
        int total = plot.groupSeriesPointCount("single") +
                   plot.groupSeriesPointCount("extended") +
                   plot.groupSeriesPointCount("ambiguous");
        std::size_t components = 0;
        for (const xrdqt::ObservedGroupView& group : groups) {
            components += group.components.size();
        }
        check(static_cast<std::size_t>(total) == components,
              "на графике показаны все компоненты групп (" +
                  std::to_string(total) + " из " + std::to_string(components) +
                  ")");
        plot.setSelectedGroup(0);
        check(plot.selectedGroup() == 0, "выделенная группа выбрана на графике");
        check(plot.groupSeriesPointCount("selected") > 0,
              "компоненты выделенной группы показаны отдельной серией");
        check(plot.groupSeriesPointCount("points") > 0,
              "точки измерения внутри выделенной группы показаны");
    }

    // --- 4. Сохранение и повторное открытие ----------------------------------
    const std::filesystem::path project_path = out_dir / "groups_project.json";
    check(bridge.saveProject(project_path.string(), error), "проект сохранён");
    {
        xrdqt::Bridge restored;
        std::string restore_error;
        check(restored.loadProject(project_path.string(), restore_error),
              "проект открыт повторно");
        check(restored.sample.groups.size() == groups.size(),
              "группы восстановлены (" + std::to_string(restored.sample.groups.size()) +
                  " из " + std::to_string(groups.size()) + ")");
        bool same = restored.sample.groups.size() == groups.size();
        for (std::size_t i = 0; same && i < groups.size(); ++i) {
            const xrdqt::ObservedGroupView& a = groups[i];
            const xrdqt::ObservedGroupView& b = restored.sample.groups[i];
            if (b.decision_reason != a.decision_reason) same = false;
            if (b.chosen_model != a.chosen_model) same = false;
            if (std::fabs(b.two_theta_deg - a.two_theta_deg) > 1e-9) same = false;
            if (b.components.size() != a.components.size()) same = false;
            for (std::size_t k = 0; same && k < a.components.size(); ++k) {
                if (std::fabs(b.components[k].area - a.components[k].area) > 1e-6) {
                    same = false;
                }
            }
        }
        check(same, "решение, причины и площади групп восстановлены без изменений");
        check(restored.sample.has_computation,
              "единый результат расчёта восстановлен (график показывает ту же "
              "кривую)");
        check(maxDifference(restored.sample.computation.calculated,
                            bridge.sample.computation.calculated) < 1e-6,
              "расчётная кривая восстановлена");
        check(maxDifference(restored.sample.residual_raw,
                            bridge.sample.residual_raw) < 1e-6,
              "остаток ΔI_raw восстановлен");
        check(maxDifference(restored.sample.residual_smooth,
                            bridge.sample.residual_smooth) < 1e-6,
              "остаток ΔI_smooth восстановлен");
        // Экспорт отчёта содержит тот же блок групп.
        const std::filesystem::path json_path = out_dir / "groups_report.json";
        const std::filesystem::path csv_path = out_dir / "groups_report.csv";
        std::string export_error;
        check(xrdqt::exportReport(restored.sample, json_path.string(),
                                   csv_path.string(), export_error),
              "отчёт по открытому проекту выгружен");
        std::ifstream stream(json_path.string(), std::ios::binary);
        std::stringstream buffer;
        buffer << stream.rdbuf();
        const std::string text = buffer.str();
        xrd::Json report = xrd::Json::parse(text);
        check(report.has("groups") && report["groups"].size() == groups.size(),
              "в отчёте есть блок групп с теми же группами (" +
                  std::to_string(report["groups"].size()) + ")");
    }

    // --- 5. Пересчёт после открытия проекта не обесценивает расчёт ---------
    {
        // Фон и пики пересчитываются по восстановленным настройкам. Если
        // состояние не изменилось, единый результат расчёта остаётся
        // актуальным: иначе после открытия проекта график потерял бы
        // расчётную кривую и остатки.
        xrdqt::Bridge reopened;
        std::string reopen_error;
        check(reopened.loadProject(project_path.string(), reopen_error),
              "проект открыт для проверки пересчёта");
        std::string recompute_error;
        check(reopened.recomputeKeepingCurve(recompute_error),
              "фон и пики пересчитаны по восстановленным настройкам");
        check(!reopened.sample.computation_stale,
              "результат расчёта остался актуальным после пересчёта");
        check(!reopened.sample.computation.calculated.empty(),
              "расчётная кривая осталась в графике");
    }

    // --- 6. Старый проект без блока групп ------------------------------------
    {
        // Проект без блока «groups» читается: группы пересобираются по
        // восстановленным компонентам.
        std::ifstream stream(project_path.string(), std::ios::binary);
        std::stringstream buffer;
        buffer << stream.rdbuf();
        xrd::Json root = xrd::Json::parse(buffer.str());
        root["groups"] = xrd::Json::null();
        const std::filesystem::path legacy_path = out_dir / "groups_legacy.json";
        std::ofstream legacy(legacy_path.string(), std::ios::binary);
        legacy << root.dump(2);
        legacy.close();
        xrdqt::Bridge legacy_bridge;
        std::string legacy_error;
        check(legacy_bridge.loadProject(legacy_path.string(), legacy_error),
              "старый проект без блока групп открыт");
        check(!legacy_bridge.sample.groups.empty(),
              "группы пересобраны по восстановленным компонентам (" +
                  std::to_string(legacy_bridge.sample.groups.size()) + ")");
    }

    if (g_failures > 0) {
        std::cout << "провалов: " << g_failures << "\n";
        return 1;
    }
    std::cout << "все проверки пройдены\n";
    return 0;
}