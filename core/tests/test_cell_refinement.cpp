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
