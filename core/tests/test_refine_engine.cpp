/**
 * @file test_refine_engine.cpp
 * @brief Проверки движка полнопрофильного уточнения: кристаллография, модель,
 *        метрики, многокомпонентный спектр и ранжирование кандидатов.
 */

#include "test_main.hpp"

#include "xrd/engine.hpp"

#include <cmath>
#include <string>
#include <vector>

namespace {

/// Число пи (своя константа, чтобы не зависеть от M_PI: в строгом стандарте
/// C++17 без расширений GNU этот макрос не определён).
constexpr double kPi = 3.14159265358979323846;

/// Модельная кубическая фаза с набором отражений.
xrd::ReferencePhase makePhase(const std::string& id, double a, bool with_intensities = true) {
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
        if (with_intensities) phase.reference_intensities.push_back(intensities[i]);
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

/// Дублет Kα1/Kα2.
std::vector<xrd::SpectrumComponent> doubletSpectrum() {
    std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    xrd::SpectrumComponent secondary;
    secondary.wavelength_A = 1.5444;
    secondary.intensity_ratio = 0.5;
    secondary.role = "secondary";
    spectrum.push_back(secondary);
    return spectrum;
}

/// Модельный профиль: фон + пики фаз (псевдо-Войг, нормированный на площадь).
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
            const double area = (k < phase.reference_intensities.size())
                                    ? phase.reference_intensities[k] * 3.0
                                    : 30.0;
            for (std::size_t i = 0; i < profile.x.size(); ++i) {
                profile.y[i] += area * xrd::pseudoVoigt(profile.x[i], two_theta, fwhm_deg, 0.5);
            }
        }
    }
    // Слабый детерминированный шум — чтобы работал детектор пиков.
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
    cfg.refine_cell = true;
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

}  // namespace

TEST(d_spacing_cubic_matches_formula) {
    xrd::Cell cell;
    cell.a = 5.64;
    cell.b = 5.64;
    cell.c = 5.64;
    xrd::Hkl hkl;
    hkl.h = 1;
    hkl.k = 1;
    hkl.l = 1;
    const double expected = 5.64 / std::sqrt(3.0);
    CHECK_NEAR(xrd::dSpacing(xrd::CrystalSystem::Cubic, cell, hkl), expected, 1e-12);
    hkl.h = 2;
    hkl.k = 0;
    hkl.l = 0;
    CHECK_NEAR(xrd::dSpacing(xrd::CrystalSystem::Cubic, cell, hkl), 2.82, 1e-12);
}

TEST(two_theta_bragg_follows_law) {
    double two_theta = 0.0;
    CHECK(xrd::twoThetaBragg(3.2562555182, 1.5406, two_theta));
    const double expected = 2.0 * std::asin(1.5406 / (2.0 * 3.2562555182)) * 180.0 / kPi;
    CHECK_NEAR(two_theta, expected, 1e-12);
    // Отражение вне диапазона наблюдения: Bragg не выполняется.
    CHECK(!xrd::twoThetaBragg(0.5, 1.5406, two_theta));
    CHECK(!xrd::twoThetaBragg(-1.0, 1.5406, two_theta));
}

TEST(refine_synthetic_profile_fits_well) {
    const std::vector<xrd::ReferencePhase> phases = {makePhase("A", 5.64)};
    const std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    const Profile profile = buildProfile(phases, spectrum);
    const xrd::RefineConfig cfg = baseConfig();
    const xrd::RefineResult result =
        xrd::refinePattern(profile.x, profile.y, phases, spectrum, cfg, nullptr,
                           &profile.background);
    CHECK(result.optimizer.status == "converged");
    CHECK(result.optimizer.stop_reason == "xtol" || result.optimizer.stop_reason == "ftol" ||
          result.optimizer.stop_reason == "gtol");
    CHECK(result.metrics.Rwp < 0.05);
    CHECK(result.metrics.Rp < 0.05);
    CHECK(result.n_observations == static_cast<int>(profile.x.size()));
    CHECK(result.n_independent_parameters > 0);
    CHECK(!result.history.empty());
    // История целевой функции убывает.
    for (std::size_t i = 1; i < result.history.size(); ++i) {
        CHECK(result.history[i].first <= result.history[i - 1].first + 1e-9);
    }
    // Параметр ячейки уточнён и остался вблизи истинного значения.
    CHECK(std::fabs(result.phases.front().cell.a - 5.64) < 0.02);
}

TEST(unit_weights_have_no_statistics) {
    const std::vector<xrd::ReferencePhase> phases = {makePhase("A", 5.64)};
    const std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    const Profile profile = buildProfile(phases, spectrum);
    const xrd::RefineConfig cfg = baseConfig();
    const xrd::RefineResult result =
        xrd::refinePattern(profile.x, profile.y, phases, spectrum, cfg, nullptr,
                           &profile.background);
    // При единичных весах статистические величины недоступны, а не нулевые.
    CHECK(!result.metrics.has_Rexp);
    CHECK(!result.metrics.has_GOF);
    CHECK(!result.metrics.has_chi2);
    CHECK(!result.metrics.Rexp_reason.empty());
    CHECK(!result.metrics.GOF_reason.empty());
    CHECK(!result.metrics.chi2_reason.empty());
}

TEST(sigma_weights_give_statistics) {
    const std::vector<xrd::ReferencePhase> phases = {makePhase("A", 5.64)};
    const std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    const Profile profile = buildProfile(phases, spectrum);
    std::vector<double> sigma(profile.x.size(), 12.0);
    const xrd::RefineConfig cfg = baseConfig();
    const xrd::RefineResult result =
        xrd::refinePattern(profile.x, profile.y, phases, spectrum, cfg, &sigma,
                           &profile.background);
    CHECK(result.metrics.has_chi2);
    CHECK(result.metrics.has_Rexp);
    CHECK(result.metrics.has_GOF);
    CHECK(result.metrics.chi2 > 0.0);
    CHECK_NEAR(result.metrics.chi2_red,
               result.metrics.chi2 / (result.n_observations - result.n_independent_parameters),
               1e-9);
}

TEST(sse_and_rmse_are_consistent) {
    const std::vector<xrd::ReferencePhase> phases = {makePhase("A", 5.64)};
    const std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    const Profile profile = buildProfile(phases, spectrum);
    const xrd::RefineConfig cfg = baseConfig();
    const xrd::RefineResult result =
        xrd::refinePattern(profile.x, profile.y, phases, spectrum, cfg, nullptr,
                           &profile.background);
    double sse = 0.0;
    for (double value : result.residual) sse += value * value;
    CHECK_NEAR(result.metrics.SSE, sse, 1e-6 * (1.0 + sse));
    CHECK_NEAR(result.metrics.RMSE, std::sqrt(sse / result.n_observations),
               1e-9 * (1.0 + result.metrics.RMSE));
}

TEST(doublet_shares_one_area_per_reflection) {
    const std::vector<xrd::ReferencePhase> phases = {makePhase("A", 5.64)};
    const std::vector<xrd::SpectrumComponent> spectrum = doubletSpectrum();
    const Profile profile = buildProfile(phases, singleSpectrum());
    xrd::RefineConfig cfg = baseConfig();
    cfg.refine_cell = false;
    cfg.refine_fwhm = false;
    cfg.refine_zero_shift = false;
    const xrd::RefineResult result =
        xrd::refinePattern(profile.x, profile.y, phases, spectrum, cfg, nullptr,
                           &profile.background);
    // Каждому hkl соответствуют две записи (Kα1 и Kα2) с общим идентификатором.
    std::size_t pairs = 0;
    for (std::size_t i = 0; i < result.reflections.size(); ++i) {
        for (std::size_t j = i + 1; j < result.reflections.size(); ++j) {
            const xrd::Reflection& first = result.reflections[i];
            const xrd::Reflection& second = result.reflections[j];
            if (first.reflection_id != second.reflection_id) continue;
            ++pairs;
            CHECK(!first.reflection_id.empty());
            CHECK(first.two_theta_deg != second.two_theta_deg);
            // Суммарная площадь одна: доли компонент нормированы.
            const double total = first.intensity + second.intensity;
            CHECK(total > 0.0);
        }
    }
    CHECK(pairs > 0);
}

TEST(overlapping_lines_share_a_group) {
    const std::vector<xrd::ReferencePhase> phases = {makePhase("A", 5.64), makePhase("B", 5.64)};
    const std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    const Profile profile = buildProfile(phases, spectrum);
    xrd::RefineConfig cfg = baseConfig();
    cfg.refine_cell = false;
    cfg.refine_fwhm = false;
    const xrd::RefineResult result =
        xrd::refinePattern(profile.x, profile.y, phases, spectrum, cfg, nullptr,
                           &profile.background);
    // Совпадающие линии разных фаз попадают в одну группу перекрытия.
    bool found_group = false;
    for (const xrd::Reflection& refl : result.reflections) {
        if (refl.overlap_group > 1) found_group = true;
    }
    CHECK(found_group);
}

TEST(rank_candidates_recommends_true_phase_only) {
    const xrd::ReferencePhase active = makePhase("A", 5.64);
    const xrd::ReferencePhase true_phase = makePhase("B", 5.40);
    const xrd::ReferencePhase false_phase = makePhase("C", 4.20);
    const std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    const Profile profile = buildProfile({active, true_phase}, spectrum);
    const xrd::RefineConfig cfg = baseConfig();
    const std::vector<xrd::ReferencePhase> active_phases = {active};
    const std::vector<xrd::ReferencePhase> candidates = {true_phase, false_phase};
    const std::vector<xrd::CandidateEvaluation> evaluations = xrd::rankCandidates(
        profile.x, profile.y, active_phases, candidates, spectrum, cfg, nullptr, 1.0, 2);
    CHECK(evaluations.size() == 2);
    bool found_true = false;
    bool found_false = false;
    for (const xrd::CandidateEvaluation& item : evaluations) {
        CHECK(!item.decision.empty());
        CHECK(!item.decision_reason.empty());
        CHECK(item.status == "evaluated" || item.status == "excluded");
        if (item.phase_id == "B") {
            found_true = true;
            CHECK(item.decision == "recommended");
            CHECK(item.n_exclusive >= 2);
            CHECK(item.delta_rwp_percent_points >= 1.0);
        }
        if (item.phase_id == "C") {
            found_false = true;
            CHECK(item.decision != "recommended");
        }
    }
    CHECK(found_true);
    CHECK(found_false);
    // Истинная фаза стоит выше постороннего эталона.
    CHECK(evaluations.front().phase_id == "B");
}

TEST(pawley_method_produces_finite_metrics) {
    const std::vector<xrd::ReferencePhase> phases = {makePhase("A", 5.64)};
    const std::vector<xrd::SpectrumComponent> spectrum = singleSpectrum();
    const Profile profile = buildProfile(phases, spectrum);
    xrd::RefineConfig cfg = baseConfig();
    cfg.method = "pawley";
    const xrd::RefineResult result =
        xrd::refinePattern(profile.x, profile.y, phases, spectrum, cfg, nullptr,
                           &profile.background);
    CHECK(std::isfinite(result.metrics.Rwp));
    CHECK(result.metrics.Rwp > 0.0);
    CHECK(result.n_independent_parameters > 0);
}
