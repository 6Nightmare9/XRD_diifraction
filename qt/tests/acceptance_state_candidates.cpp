// Проверка этапа 4 ТЗ на демонстрационных данных.
//
// Сценарий: профиль → фон и пики → первая активная фаза → пробная оценка
// кандидатов → добавление второй фазы → количественный анализ → ручная
// правка диагностического пика → согласованность пробной и итоговой
// подгонок после изменения фона.
//
// Сборка (ядро и окно уже собраны в ../build):
//     g++ -std=c++17 -O2 -I../qt/src -I../core/include
//         acceptance_state_candidates.cpp ../qt/src/core_bridge.cpp
//         -L../build/core -L../build/core/engine
//         -lxrdcore -lxrdcore_engine -lxrdcore_ref -o ../build/acceptance
//
// Запуск:
//     ./build/acceptance examples/data/demo_mix_70_30.xy data/reference_db.csv

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "core_bridge.hpp"
#include "xrd/json.hpp"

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

std::string format(double value, int precision = 4) {
    std::ostringstream stream;
    stream.setf(std::ios::fixed);
    stream.precision(precision);
    stream << value;
    return stream.str();
}

/// Ищет фазу в пуле кандидатов.
const xrdqt::PhaseModel* findPhase(const std::vector<xrdqt::PhaseModel>& pool,
                                   const std::string& phase_id) {
    for (const xrdqt::PhaseModel& model : pool) {
        if (model.phase.phase_id == phase_id) return &model;
    }
    return nullptr;
}

/// Оценка кандидата по идентификатору (nullptr, если нет).
const xrd::CandidateEvaluation* findEvaluation(
    const std::vector<xrd::CandidateEvaluation>& evaluations,
    const std::string& phase_id) {
    for (const xrd::CandidateEvaluation& evaluation : evaluations) {
        if (evaluation.phase_id == phase_id) return &evaluation;
    }
    return nullptr;
}

}  // namespace

int main(int argc, char** argv) {
    const std::string profile_path =
        argc > 1 ? argv[1] : "examples/data/demo_mix_70_30.xy";
    const std::string db_path = argc > 2 ? argv[2] : "data/reference_db.csv";

    xrdqt::Bridge bridge;
    std::string error;

    std::cout << "=== 1. Профиль и состояние образца ===\n";
    if (!bridge.loadProfile(profile_path, error)) {
        std::cerr << "ошибка: профиль не прочитан: " << error << "\n";
        return 1;
    }
    std::cout << "  файл: " << profile_path << ", точек: "
              << bridge.sample.x.size() << ", пиков: " << bridge.sample.peaks.size()
              << "\n";
    std::cout << "  излучение: " << bridge.sample.radiation.describe() << "\n";
    std::cout << "  спектр анализа: компонент " << bridge.sample.spectrum.size()
              << "\n";
    check(bridge.sample.raw.size() == bridge.sample.x.size(),
          "исходные интенсивности сохранены отдельно от рабочего сигнала");
    check(bridge.sample.corrected.size() == bridge.sample.x.size(),
          "скорректированный сигнал посчитан для всех точек");
    check(bridge.sample.background.size() == bridge.sample.x.size(),
          "фон посчитан для всех точек");

    std::cout << "\n=== 1b. Повторное применение фона ===\n";
    const std::vector<double> background_first = bridge.sample.background;
    bridge.sample.subtract_background = true;   // режим «Вычесть фон»
    bridge.recompute(error);
    bool subtraction_ok = true;
    for (std::size_t i = 0; i < bridge.sample.x.size(); ++i) {
        const double expected = bridge.sample.raw[i] - bridge.sample.background[i];
        if (std::fabs(bridge.sample.corrected[i] - expected) > 1e-9) {
            subtraction_ok = false;
        }
    }
    check(subtraction_ok,
          "скорректированный сигнал = исходный − фон (фон не вычитается дважды)");
    bridge.sample.subtract_background = false;
    bridge.recompute(error);
    bool repeatable = true;
    for (std::size_t i = 0; i < bridge.sample.background.size(); ++i) {
        if (std::fabs(bridge.sample.background[i] - background_first[i]) > 1e-12) {
            repeatable = false;
        }
    }
    check(repeatable,
          "повторное применение фона даёт тот же фон — он считается от "
          "исходных интенсивностей");

    std::cout << "\n=== 2. База эталонов ===\n";
    std::vector<xrdqt::PhaseModel> db_phases;
    if (!xrdqt::Bridge::loadReferenceDb(db_path, db_phases, error)) {
        std::cerr << "ошибка: база не прочитана: " << error << "\n";
        return 1;
    }
    bridge.sample.candidates_pool = db_phases;
    bridge.sample.preselected = xrdqt::Bridge::preselectCandidates(
        bridge.sample.candidates_pool, bridge.sample, 0.06, 8);
    std::cout << "  фаз в базе: " << db_phases.size()
              << ", отобрано для оценки: " << bridge.sample.preselected.size()
              << "\n";
    const xrdqt::PhaseModel* nacl = findPhase(db_phases, "SYN-NACL");
    const xrdqt::PhaseModel* qz = findPhase(db_phases, "SYN-QZ");
    check(nacl != nullptr && nacl->phase.has_rir,
          "SYN-NACL есть в базе с коэффициентом рассеяния");
    check(qz != nullptr && qz->phase.has_rir,
          "SYN-QZ есть в базе с коэффициентом рассеяния");
    if (nacl == nullptr || qz == nullptr) return 1;

    std::cout << "\n=== 3. Первая активная фаза SYN-NACL ===\n";
    bridge.sample.active.push_back(*nacl);
    if (!bridge.refine(error)) {
        std::cerr << "ошибка: уточнение не выполнено: " << error << "\n";
        return 1;
    }
    std::cout << "  Rwp = " << format(bridge.sample.refinement.metrics.Rwp)
              << ", Rp = " << format(bridge.sample.refinement.metrics.Rp) << "\n";
    for (const xrd::PhaseQuantity& quantity : bridge.sample.quantification.phases) {
        std::cout << "  " << quantity.phase_id << ": "
                  << (quantity.has_w ? format(quantity.w_percent, 2) + " %"
                                     : "доля недоступна — " + quantity.reason)
                  << "\n";
    }
    check(bridge.sample.quantification.mode == "rir",
          "режим количественного анализа назван RIR");

    std::cout << "\n=== 4. Пробная оценка кандидатов ===\n";
    if (!bridge.rankAll(error)) {
        std::cerr << "ошибка: оценка кандидатов не выполнена: " << error << "\n";
        return 1;
    }
    for (const xrd::CandidateEvaluation& evaluation : bridge.sample.candidates) {
        std::cout << "  " << evaluation.phase_id << ": " << evaluation.decision
                  << ", ΔRwp = " << format(evaluation.delta_rwp_percent_points, 2)
                  << " п.п., совпадений " << evaluation.n_matched
                  << ", уникальных " << evaluation.n_exclusive
                  << ", новых " << evaluation.n_newly_explained << "\n";
        std::cout << "      причина: " << evaluation.decision_reason << "\n";
    }
    const xrd::CandidateEvaluation* qz_evaluation =
        findEvaluation(bridge.sample.candidates, "SYN-QZ");
    check(qz_evaluation != nullptr, "SYN-QZ оценён");
    if (qz_evaluation != nullptr) {
        check(qz_evaluation->decision == "recommended",
              "вторая истинная фаза SYN-QZ рекомендована");
        check(qz_evaluation->n_exclusive >= 2,
              "у SYN-QZ есть уникальные совпадения с пиками образца");
        check(!qz_evaluation->decision_reason.empty(),
              "для SYN-QZ указана причина решения");
    }
    for (const char* foreign : {"SYN-CUB-BIG", "SYN-HEX"}) {
        const xrd::CandidateEvaluation* evaluation =
            findEvaluation(bridge.sample.candidates, foreign);
        check(evaluation != nullptr,
              std::string("посторонний кандидат ") + foreign + " оценён");
        if (evaluation != nullptr) {
            check(evaluation->decision != "recommended",
                  std::string("посторонний кандидат ") + foreign +
                      " не рекомендован");
            check(!evaluation->decision_reason.empty(),
                  std::string("для ") + foreign + " объяснено отклонение");
        }
    }

    std::cout << "\n=== 5. Добавление второй фазы и количественный анализ ===\n";
    bridge.sample.active.push_back(*qz);
    if (!bridge.refine(error)) {
        std::cerr << "ошибка: уточнение не выполнено: " << error << "\n";
        return 1;
    }
    std::cout << "  Rwp = " << format(bridge.sample.refinement.metrics.Rwp) << "\n";
    double w_nacl = -1.0;
    double w_qz = -1.0;
    for (const xrd::PhaseQuantity& quantity : bridge.sample.quantification.phases) {
        std::cout << "  " << quantity.phase_id << ": w = "
                  << (quantity.has_w ? format(quantity.w_percent, 2) + " %"
                                     : "недоступно")
                  << ", S = " << format(quantity.scale, 6)
                  << ", I/Ic = " << (quantity.has_rir ? format(quantity.rir, 2) : "—")
                  << ", источник: "
                  << (quantity.rir_source.empty() ? "не указан" : quantity.rir_source)
                  << "\n";
        if (quantity.phase_id == "SYN-NACL" && quantity.has_w) w_nacl = quantity.w_percent;
        if (quantity.phase_id == "SYN-QZ" && quantity.has_w) w_qz = quantity.w_percent;
    }
    check(std::fabs(w_nacl - 70.0) <= 5.0,
          "массовая доля SYN-NACL в пределах 5 п.п. от 70 %");
    check(std::fabs(w_qz - 30.0) <= 5.0,
          "массовая доля SYN-QZ в пределах 5 п.п. от 30 %");
    bool known = false;
    const double contribution =
        bridge.phaseContribution("SYN-NACL", known);
    std::cout << "  вклад SYN-NACL в профиль: "
              << (known ? format(contribution, 2) + " %" : "не определён") << "\n";
    check(known, "вклад фазы в профиль посчитан");
    std::cout << "  объём ячейки SYN-NACL: "
              << format(bridge.phaseCellVolume(*nacl), 2) << " Å³\n";

    std::cout << "\n=== 6. Ручная правка диагностического пика ===\n";
    const xrd::CandidateEvaluation* before_edit =
        findEvaluation(bridge.sample.candidates, "SYN-QZ");
    const int matched_before = before_edit != nullptr ? before_edit->n_matched : -1;
    // Диагностическая линия 111 фазы SYN-QZ (≈28,56°): сдвигаем пик так,
    // чтобы он перестал совпадать с линией эталона.
    double target = 0.0;
    for (const xrdqt::PhaseLineView& line : bridge.phaseLines(*qz)) {
        if (line.hkl.h == 1 && line.hkl.k == 1 && line.hkl.l == 1) {
            target = line.two_theta.front();
            break;
        }
    }
    std::cout << "  диагностическая линия 111 SYN-QZ: " << format(target, 3)
              << "° 2θ\n";
    std::size_t moved = 0;
    for (xrd::Peak& peak : bridge.sample.peaks) {
        if (std::fabs(peak.two_theta_deg - target) < 0.2) {
            peak.two_theta_deg = target + 0.5;
            ++moved;
            break;
        }
    }
    check(moved == 1, "диагностический пик сдвинут на 0,5°");
    bridge.markStale("сдвинут диагностический пик");
    if (!bridge.rankOne("SYN-QZ", error)) {
        std::cerr << "ошибка: переоценка кандидата: " << error << "\n";
        return 1;
    }
    const xrd::CandidateEvaluation* after_edit =
        findEvaluation(bridge.sample.candidates, "SYN-QZ");
    const int matched_after = after_edit != nullptr ? after_edit->n_matched : -1;
    std::cout << "  совпадений до правки: " << matched_before
              << ", после: " << matched_after << "\n";
    check(matched_after != matched_before,
          "счётчик кандидата изменился после ручной правки пика");

    std::cout << "\n=== 7. Изменение фона: пробная и итоговая подгонки ===\n";
    bridge.sample.background_degree = 6;
    if (!bridge.recompute(error)) {
        std::cerr << "ошибка: пересчёт фона: " << error << "\n";
        return 1;
    }
    if (!bridge.refine(error)) {
        std::cerr << "ошибка: уточнение: " << error << "\n";
        return 1;
    }
    if (!bridge.rankAll(error)) {
        std::cerr << "ошибка: оценка кандидатов: " << error << "\n";
        return 1;
    }
    const xrd::CandidateEvaluation* trial =
        findEvaluation(bridge.sample.candidates, "SYN-QZ");
    const double trial_before = trial != nullptr ? trial->rwp_before : 0.0;
    const double final_rwp = bridge.sample.refinement.metrics.Rwp;
    std::cout << "  Rwp пробной подгонки (активный набор): " << format(trial_before, 8)
              << "\n";
    std::cout << "  Rwp итогового уточнения: " << format(final_rwp, 8) << "\n";
    check(std::fabs(trial_before - final_rwp) < 1e-9,
          "пробная и итоговая подгонки используют одинаковые настройки");

    std::cout << "\n=== 8. Экспорт отчёта ===\n";
    const std::string report_path = "build/acceptance_report.json";
    const std::string csv_path = "build/acceptance_report.csv";
    if (!xrdqt::exportReport(bridge.sample, report_path, csv_path, error)) {
        std::cerr << "ошибка: экспорт отчёта: " << error << "\n";
        return 1;
    }
    std::ifstream report_stream(report_path.c_str());
    std::ostringstream buffer;
    buffer << report_stream.rdbuf();
    std::string parse_error;
    const xrd::Json report = xrd::Json::parse(buffer.str(), &parse_error);
    check(parse_error.empty(), "отчёт записан и разбирается как JSON");
    check(report["quantification"]["mode"].asString() == "rir",
          "в отчёте режим количественного анализа назван RIR");
    check(!report["quantification"]["rir_basis"].asString().empty(),
          "в отчёте указана база нормировки коэффициента рассеяния");
    check(report["refinement"]["phases"].size() == 2,
          "в отчёте по каждой активной фазе есть своя запись");
    const xrd::Json& first_phase = report["refinement"]["phases"].at(0);
    check(first_phase["cell"].isObject(), "в отчёте по фазе указана ячейка");
    check(first_phase["cell"]["volume_A3"].asNumber(0.0) > 0.0,
          "в отчёте по фазе указан объём ячейки");
    check(first_phase["contribution_percent"].isNumber(),
          "в отчёте по фазе указан вклад в профиль");
    check(report["candidates"].size() >= 2, "в отчёте есть оценки кандидатов");
    bool rejected_visible = false;
    for (std::size_t i = 0; i < report["candidates"].size(); ++i) {
        const xrd::Json& item = report["candidates"].at(i);
        if (item["decision"].asString() == "recommended") continue;
        rejected_visible = !item["decision_reason"].asString().empty() &&
                           item["diagnostics"].isObject();
    }
    check(rejected_visible,
          "для отклонённых кандидатов в отчёте есть причина и диагностика");

    std::cout << "\n=== 9. Проект: ширина пика сохраняется ===\n";
    std::size_t peak_index = 0;
    for (std::size_t i = 0; i < bridge.effectivePeaks().size(); ++i) {
        if (std::fabs(bridge.effectivePeaks()[i].two_theta_deg - target) < 0.2) {
            peak_index = i;
            break;
        }
    }
    if (!bridge.setPeakFwhm(static_cast<int>(peak_index), 0.2222, error)) {
        std::cerr << "ошибка: ширина пика не задана: " << error << "\n";
        return 1;
    }
    const std::string project_path = "build/acceptance_project.json";
    if (!bridge.saveProject(project_path, error)) {
        std::cerr << "ошибка: проект не сохранён: " << error << "\n";
        return 1;
    }
    xrdqt::Bridge restored;
    if (!restored.loadProject(project_path, error)) {
        std::cerr << "ошибка: проект не загружен: " << error << "\n";
        return 1;
    }
    bool width_found = false;
    for (const xrdqt::PeakWidth& width : restored.sample.peak_widths) {
        if (std::fabs(width.fwhm_deg - 0.2222) < 1e-9) width_found = true;
    }
    check(width_found, "FWHM выбранного пика сохраняется в проекте и читается обратно");
    check(restored.sample.active.size() == 2,
          "активные фазы сохраняются в проекте");

    std::cout << "\n=== 10. Режим «из заголовка» ===\n";
    xrdqt::Bridge header_bridge;
    header_bridge.sample.loaded = true;
    header_bridge.sample.radiation.mode = xrdqt::Radiation::Mode::FromHeader;
    header_bridge.sample.radiation.has_header_lambda = true;
    header_bridge.sample.radiation.header_lambda_A = 1.54184;
    header_bridge.sample.radiation.header_lambda_source = "заголовок файла";
    header_bridge.updateSpectrum();
    check(header_bridge.sample.spectrum.size() == 1,
          "в режиме «из заголовка» спектр из одной компоненты");
    if (!header_bridge.sample.spectrum.empty()) {
        check(std::fabs(header_bridge.sample.spectrum[0].wavelength_A - 1.54184) < 1e-9,
              "из заголовка взята λ = 1,54184 Å (прибор SrW N5)");
        check(header_bridge.sample.spectrum[0].source == "header",
              "источник длины волны помечен как «header»");
        check(header_bridge.sample.radiation.primaryWavelength() == 1.54184,
              "основная длина волны для d по Брэггу взята из заголовка");
    }
    xrdqt::Bridge no_header;
    no_header.sample.loaded = true;
    no_header.sample.radiation.mode = xrdqt::Radiation::Mode::FromHeader;
    no_header.sample.radiation.has_header_lambda = false;
    no_header.sample.radiation.header_lambda_reason =
        "в заголовке файла нет длины волны";
    no_header.updateSpectrum();
    check(no_header.sample.radiation.describe().find("недоступна") != std::string::npos,
          "без длины волны в заголовке указана причина недоступности");
    check(!no_header.sample.spectrum.empty(),
          "без длины волны в заголовке расчёт не останавливается");

    std::cout << "\n=== Итог ===\n";
    if (g_failures == 0) {
        std::cout << "все проверки пройдены\n";
        return 0;
    }
    std::cout << "провалов: " << g_failures << "\n";
    return 1;
}
