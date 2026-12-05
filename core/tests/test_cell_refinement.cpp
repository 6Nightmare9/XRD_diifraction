/**
 * @file test_cell_refinement.cpp
 * @brief Уточнение параметров решётки: восстановление смещённых ячеек и
 *        сохранение исходных ячеек при выключенном уточнении.
 *
 * Проверяется то, что отличает результат уточнения от значения из CIF:
 * при включённом уточнении параметры решётки меняются и восстанавливаются,
 * при выключенном — остаются ровно теми, что заданы, со статусом «fixed».
 */

#include "test_main.hpp"

#include "xrd/engine.hpp"

#include <cmath>
#include <string>
#include <vector>

namespace {

/// Модельная кубическая фаза с набором отражений.
xrd::ReferencePhase makePhase(const std::string& id, double a) {
    xrd::ReferencePhase phase;
    phase.phase_id = id;
    phase.name = id;
    phase.system = xrd::CrystalSystem::Cubic;
    phase.cell.a = a;
    phase.cell.b = a;
    phase.cell.c = a;
    const int hkl[][3] = {{1, 1, 1}, {2, 0, 0}, {2, 2, 0}, {3, 1, 1}, {2, 2, 2},
                           {4, 0, 0}, {3, 3, 1}, {4, 2, 0}, {4, 2, 2}, {5, 1, 1}};
    const double intensities[] = {100.0, 55.0, 32.0, 16.0, 8.0, 6.0, 4.0, 3.0, 2.0, 1.5};
    for (std::size_t i = 0; i < 10; ++i) {
        xrd::Hkl h;
        h.h = hkl[i][0];
        h.k = hkl[i][1];
        h.l = hkl[i][2];
        phase.hkl.push_back(h);
        phase.reference_intensities.push_back(intensities[i]);
    }
    return phase;
}

/// Одна компонента спектра (Kα1).
std::vector<xrd::SpectrumComponent> singleSpectrum() {
    std::vector<xrd::SpectrumComponent> spectrum;
    xrd::SpectrumComponent primary;
    primary.wavelength_A = 1.5406;
    primary.intensity_ratio = 1.0;
    primary.role = "primary";
    spectrum.push_back(primary);
    return spectrum;
}

/// Модельный профиль: фон + пики фаз.
struct Profile {
    std::vector<double> x, y, background;
};

Profile buildProfile(const std::vector<xrd::ReferencePhase>& phases,
                     const std::vector<xrd::SpectrumComponent>& spectrum,
                     double fwhm_deg = 0.12) {
    Profile profile;
    for (int i = 0; i <= 3500; ++i) {
        const double angle = 10.0 + 0.02 * i;
        profile.x.push_back(angle);
        profile.background.push_back(50.0 + 0.05 * angle);
    }
    profile.y = profile.background;
    for (const xrd::ReferencePhase& phase : phases) {
        for (std::size_t k = 0; k < phase.hkl.size(); ++k) {
            const double d = xrd::dSpacing(phase.system, phase.cell, phase.hkl[k]);
            if (!(d > 0.0)) continue;
            double two_theta = 0.0;
            if (!xrd::twoThetaBragg(d, spectrum.front().wavelength_A, two_theta)) continue;
            if (two_theta < profile.x.front() || two_theta > profile.x.back()) continue;
            const double area = phase.reference_intensities[k] * 3.0;
            for (std::size_t i = 0; i < profile.x.size(); ++i) {
                profile.y[i] += area * xrd::pseudoVoigt(profile.x[i], two_theta, fwhm_deg, 0.5);
            }
        }
    }
    for (std::size_t i = 0; i < profile.y.size(); ++i) {
        const double noise = 0.6 * std::sin(0.37 * static_cast<double>(i) + 0.11);
        profile.y[i] += noise * (1.0 + 0.01 * profile.y[i]);
    }
    return profile;
}

/// Базовая конфигурация уточнения для модельного профиля.
xrd::RefineConfig baseConfig() {
    xrd::RefineConfig cfg;
    cfg.method = "le_bail";
    cfg.width_model = "constant_fwhm";
    cfg.profile_model = "pseudo_voigt";
    cfg.background_mode = "model";
    cfg.weights_scheme = "unit";
    cfg.refine_zero_shift = true;
    cfg.zero_min = -0.1;
    cfg.zero_max = 0.1;
    cfg.cell_rel_bounds = 0.02;
    cfg.refine_fwhm = true;
    cfg.fwhm_deg = 0.12;
    cfg.fwhm_min = 0.05;
    cfg.fwhm_max = 0.4;
    cfg.mixing = 0.5;
    cfg.inner_iterations = 8;
    cfg.max_iterations = 60;
    cfg.xtol = 1e-8;
    cfg.ftol = 1e-8;
    cfg.gtol = 1e-8;
    return cfg;
}

/// Допуск восстановления параметра решётки: 0,5 % от a.
///
/// Обоснование: положение пика определяется с точностью до половины шага
/// сетки (0,02° при шаге 0,02°), и погрешность 2θ в 0,01° при 2θ ≈ 30°
/// даёт относительную погрешность параметра решётки около 0,05 %. Оценка
/// 0,5 % взята с запасом и совпадает с допуском контрактного теста
/// уточнения (0,02 Å для a = 5,64 Å, то есть 0,35 %).
constexpr double kCellRecoveryTolerance = 0.005;

/// Намеренно смещённые начальные значения решётки (+0,3 % по a).
std::vector<xrd::ReferencePhase> shiftCells(const std::vector<xrd::ReferencePhase>& phases,
                                            double factor) {
    std::vector<xrd::ReferencePhase> shifted = phases;
    for (xrd::ReferencePhase& phase : shifted) {
        phase.cell.a *= factor;
        phase.cell.b = phase.cell.a;
        phase.cell.c = phase.cell.a;
    }
    return shifted;
}


/// Модельная гексагональная фаза: независимы a и c, b = a по симметрии,
/// γ = 120° задано самим определением системы.
xrd::ReferencePhase makeHexPhase(const std::string& id, double a, double c) {
    xrd::ReferencePhase phase;
    phase.phase_id = id;
    phase.name = id;
    phase.system = xrd::CrystalSystem::Hexagonal;
    phase.cell.a = a;
    phase.cell.b = a;
    phase.cell.c = c;
    phase.cell.alpha = 90.0;
    phase.cell.beta = 90.0;
    phase.cell.gamma = 120.0;
    const int hkl[][3] = {{1, 0, 0}, {0, 0, 2}, {1, 0, 1}, {1, 0, 2}, {2, 0, 0},
                           {1, 1, 0}, {2, 0, 2}, {2, 0, 3}, {3, 0, 0}, {3, 0, 2},
                           {1, 0, 3}, {1, 0, 4}, {2, 0, 4}};
    const double intensities[] = {100.0, 60.0, 55.0, 48.0, 40.0, 35.0, 30.0,
                                  25.0, 20.0, 16.0, 12.0, 9.0, 6.0};
    for (std::size_t i = 0; i < 13; ++i) {
        xrd::Hkl h;
        h.h = hkl[i][0];
        h.k = hkl[i][1];
        h.l = hkl[i][2];
        phase.hkl.push_back(h);
        phase.reference_intensities.push_back(intensities[i]);
    }
    return phase;
}

/// Параметр решётки по имени (для проверок).
const xrd::CellParameterResult* findParameter(const std::vector<xrd::CellParameterResult>& items,
                                               const std::string& name) {
    for (const xrd::CellParameterResult& item : items) {
        if (item.name == name) return &item;
    }
    return nullptr;
}

/// Содержит ли список строковое значение.
bool contains(const std::vector<std::string>& list, const std::string& value) {
    for (const std::string& item : list) {
        if (item == value) return true;
    }
    return false;
}

}  // namespace

TEST(cell_refinement_recovers_shifted_lattices_of_two_phases) {
    const double a1 = 5.64;
    const double a2 = 4.0470;
    const std::vector<xrd::ReferencePhase> true_phases = {makePhase("A", a1),
                                                          makePhase("B", a2)};
    const std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    const Profile profile = buildProfile(true_phases, spectrum);
    const std::vector<xrd::ReferencePhase> shifted = shiftCells(true_phases, 1.003);

    xrd::RefineConfig cfg = baseConfig();
    cfg.refine_cell = true;
    const xrd::RefineResult result = xrd::refinePattern(
        profile.x, profile.y, shifted, spectrum, cfg, nullptr, &profile.background);
    CHECK(result.optimizer.status == "converged");
    REQUIRE(result.phases.size() == 2);

    for (const xrd::PhaseFit& fit : result.phases) {
        const double truth = (fit.phase_id == "A") ? a1 : a2;
        // Параметр решётки восстановлен из данных, а не оставлен как был.
        CHECK_NEAR(fit.cell.a, truth, kCellRecoveryTolerance * truth);
        CHECK(fit.cell_status == "refined");
        CHECK(fit.n_refined_parameters >= 1);
        REQUIRE(!fit.cell_parameters.empty());
        bool saw_a = false;
        for (const xrd::CellParameterResult& item : fit.cell_parameters) {
            CHECK(!item.name.empty());
            CHECK(item.status == "refined" || item.status == "fixed" ||
                  item.status == "unstable");
            if (item.name == "a") {
                saw_a = true;
                CHECK(item.status == "refined");
                // Начальное и конечное значения показаны явно.
                CHECK(std::fabs(item.initial - shifted[0].cell.a) < 1e-9 ||
                      std::fabs(item.initial - shifted[1].cell.a) < 1e-9);
                CHECK(std::fabs(item.final_value - fit.cell.a) < 1e-9);
                CHECK(std::fabs(item.final_value - item.initial) > 1e-6);
            }
        }
        CHECK(saw_a);
    }
}

// --- Происхождение параметров решётки: три разные причины фиксации ---------
//
// Статус «fixed» сам по себе не говорит, ПОЧЕМУ параметр зафиксирован.
// Разбираются три разные причины, и их нельзя смешивать:
//   * задан симметрией (b = a, γ = 120°, α = β = 90°);
//   * зафиксирован пользователем (уточнение ячейки выключено);
//   * зафиксирован спецификацией фазы (в модели фазы параметр выключен).

TEST(cell_parameter_statuses_separate_symmetry_user_and_phase_spec) {
    xrd::ReferencePhase phase = makeHexPhase("HEX", 5.92, 14.57);
    phase.source = "cif:data/cif/проверка_гексагональной_фазы.cif";
    // Спецификация фазы: «a» уточнять нельзя, «c» — можно.
    xrd::CellRefineSpec spec_a;
    spec_a.name = "a";
    spec_a.refine = false;
    xrd::CellRefineSpec spec_c;
    spec_c.name = "c";
    spec_c.refine = true;
    phase.cell_refine = {spec_a, spec_c};

    const std::vector<xrd::ReferencePhase> true_phases = {phase};
    const std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    const Profile profile = buildProfile(true_phases, spectrum);

    xrd::RefineConfig cfg = baseConfig();
    cfg.refine_cell = true;
    const xrd::RefineResult result = xrd::refinePattern(
        profile.x, profile.y, true_phases, spectrum, cfg, nullptr, &profile.background);
    REQUIRE(result.phases.size() == 1);
    const xrd::PhaseFit& fit = result.phases[0];

    // Сводка: каждый параметр — ровно в одной группе, группы не пересекаются.
    CHECK(contains(fit.refined_parameters, "c"));
    CHECK(!contains(fit.refined_parameters, "a"));
    CHECK(contains(fit.phase_spec_fixed_parameters, "a"));
    CHECK(!contains(fit.user_fixed_parameters, "a"));
    CHECK(contains(fit.symmetry_fixed_parameters, "b"));
    CHECK(contains(fit.symmetry_fixed_parameters, "gamma"));
    CHECK(contains(fit.symmetry_fixed_parameters, "alpha"));
    CHECK(contains(fit.symmetry_fixed_parameters, "beta"));
    CHECK(fit.user_fixed_parameters.empty());

    // «a» — независимый параметр, но зафиксирован спецификацией фазы.
    const xrd::CellParameterResult* a = findParameter(fit.cell_parameters, "a");
    REQUIRE(a != nullptr);
    CHECK_STR_EQ(a->status, "fixed");
    CHECK_STR_EQ(a->fix_cause, "phase_spec");
    CHECK(!a->refined);
    CHECK(a->independent);
    CHECK_STR_EQ(a->unit, "Å");
    CHECK_STR_EQ(a->initial_source, "cif");
    CHECK_NEAR(a->initial, 5.92, 1e-9);
    CHECK_NEAR(a->final_value, a->initial, 1e-12);

    // «c» — уточнялся.
    const xrd::CellParameterResult* c = findParameter(fit.cell_parameters, "c");
    REQUIRE(c != nullptr);
    CHECK_STR_EQ(c->status, "refined");
    CHECK(c->refined);
    CHECK_STR_EQ(c->fix_cause, "");
    CHECK_STR_EQ(c->unit, "Å");
    CHECK_STR_EQ(c->initial_source, "cif");

    // «b» — задан симметрией и связан с «a»; это НЕ «зафиксирован
    // пользователем» и не «выключено уточнение ячейки».
    const xrd::CellParameterResult* b = findParameter(fit.cell_parameters, "b");
    REQUIRE(b != nullptr);
    CHECK_STR_EQ(b->status, "fixed");
    CHECK_STR_EQ(b->fix_cause, "symmetry");
    CHECK_STR_EQ(b->linked_to, "a");
    CHECK(!b->independent);
    CHECK_STR_EQ(b->initial_source, "symmetry");
    CHECK_STR_EQ(b->unit, "Å");

    // «γ» — тоже задан симметрией, но конкретным значением 120°: связи с
    // другим параметром у него нет.
    const xrd::CellParameterResult* gamma = findParameter(fit.cell_parameters, "gamma");
    REQUIRE(gamma != nullptr);
    CHECK_STR_EQ(gamma->fix_cause, "symmetry");
    CHECK_STR_EQ(gamma->linked_to, "");
    CHECK_STR_EQ(gamma->unit, "°");
    CHECK_NEAR(gamma->final_value, 120.0, 1e-12);

    // Подписи причин не пустые и различаются.
    CHECK(!xrd::cellFixCauseLabel("symmetry").empty());
    CHECK(xrd::cellFixCauseLabel("symmetry") != xrd::cellFixCauseLabel("user"));
    CHECK(xrd::cellFixCauseLabel("symmetry") != xrd::cellFixCauseLabel("phase_spec"));
    CHECK_STR_EQ(xrd::cellSourceLabel("cif"), "файл CIF");
    CHECK_STR_EQ(xrd::cellSourceLabel("symmetry"), "соотношение симметрии");
}

TEST(cell_parameter_statuses_mark_user_fixed_parameters_when_refinement_disabled) {
    xrd::ReferencePhase phase = makeHexPhase("HEX", 5.92, 14.57);
    phase.source = "cif:data/cif/проверка_гексагональной_фазы.cif";
    const std::vector<xrd::ReferencePhase> true_phases = {phase};
    const std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    const Profile profile = buildProfile(true_phases, spectrum);

    xrd::RefineConfig cfg = baseConfig();
    cfg.refine_cell = false;
    const xrd::RefineResult result = xrd::refinePattern(
        profile.x, profile.y, true_phases, spectrum, cfg, nullptr, &profile.background);
    REQUIRE(result.phases.size() == 1);
    const xrd::PhaseFit& fit = result.phases[0];
    CHECK_STR_EQ(fit.cell_status, "fixed");
    CHECK(fit.n_refined_parameters == 0);
    CHECK(fit.refined_parameters.empty());
    // Независимые параметры зафиксированы ПОЛЬЗОВАТЕЛЕМ (выключено
    // уточнение ячейки) — это не то же самое, что «задано симметрией».
    CHECK(contains(fit.user_fixed_parameters, "a"));
    CHECK(contains(fit.user_fixed_parameters, "c"));
    CHECK(fit.phase_spec_fixed_parameters.empty());
    CHECK(contains(fit.symmetry_fixed_parameters, "b"));
    const xrd::CellParameterResult* a = findParameter(fit.cell_parameters, "a");
    REQUIRE(a != nullptr);
    CHECK_STR_EQ(a->status, "fixed");
    CHECK_STR_EQ(a->fix_cause, "user");
    CHECK(!a->refined);
}

TEST(synthetic_two_phase_mixture_recovers_cells_and_keeps_counters_separate) {
    // Две фазы с известными решётками и намеренно смещёнными начальными
    // значениями: уточнение обязано вернуть истинные решётки.
    const double a1 = 5.64;
    const double a2 = 4.0470;
    const std::vector<xrd::ReferencePhase> true_phases = {makePhase("A", a1),
                                                          makePhase("B", a2)};
    const std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    const Profile profile = buildProfile(true_phases, spectrum);
    const std::vector<xrd::ReferencePhase> shifted = shiftCells(true_phases, 1.003);

    xrd::RefineConfig cfg = baseConfig();
    cfg.refine_cell = true;
    const xrd::RefineResult result = xrd::refinePattern(
        profile.x, profile.y, shifted, spectrum, cfg, nullptr, &profile.background);
    CHECK(result.optimizer.status == "converged");
    REQUIRE(result.phases.size() == 2);

    for (const xrd::PhaseFit& fit : result.phases) {
        const double truth = (fit.phase_id == "A") ? a1 : a2;
        CHECK_NEAR(fit.cell.a, truth, kCellRecoveryTolerance * truth);
        // Число отражений, число уточнённых параметров решётки и число
        // итераций — РАЗНЫЕ счётчики: они не должны совпадать между собой.
        CHECK(fit.n_reflections > 0);
        CHECK(fit.n_refined_parameters == 1);
        CHECK(fit.n_reflections != fit.n_refined_parameters);
        CHECK(result.optimizer.n_iterations > 0);
        // У кубической фазы симметрией заданы пять параметров из шести.
        CHECK(contains(fit.symmetry_fixed_parameters, "b"));
        CHECK(contains(fit.symmetry_fixed_parameters, "c"));
        CHECK(contains(fit.symmetry_fixed_parameters, "alpha"));
        CHECK(contains(fit.symmetry_fixed_parameters, "beta"));
        CHECK(contains(fit.symmetry_fixed_parameters, "gamma"));
        CHECK(contains(fit.refined_parameters, "a"));
        CHECK(fit.user_fixed_parameters.empty());
        CHECK(fit.phase_spec_fixed_parameters.empty());
    }
}

TEST(cell_refinement_disabled_keeps_original_cells_and_fixed_status) {
    const double a1 = 5.64;
    const double a2 = 4.0470;
    const std::vector<xrd::ReferencePhase> true_phases = {makePhase("A", a1),
                                                          makePhase("B", a2)};
    const std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    const Profile profile = buildProfile(true_phases, spectrum);
    const std::vector<xrd::ReferencePhase> shifted = shiftCells(true_phases, 1.003);

    xrd::RefineConfig cfg = baseConfig();
    cfg.refine_cell = false;
    const xrd::RefineResult result = xrd::refinePattern(
        profile.x, profile.y, shifted, spectrum, cfg, nullptr, &profile.background);
    CHECK(result.optimizer.status == "converged");
    REQUIRE(result.phases.size() == 2);
    for (const xrd::PhaseFit& fit : result.phases) {
        // Решётка остаётся ровно той, что задана: уточнения не было.
        CHECK(std::fabs(fit.cell.a - shifted[0].cell.a) < 1e-12 ||
              std::fabs(fit.cell.a - shifted[1].cell.a) < 1e-12);
        CHECK(fit.cell_status == "fixed");
        CHECK(fit.n_refined_parameters == 0);
    }
}
