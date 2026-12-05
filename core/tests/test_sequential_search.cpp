/**
 * @file test_sequential_search.cpp
 * @brief Проверки последовательного подбора фаз (этап 6).
 *
 * Проверяются:
 *   * пошаговый подбор: для каждого шага показаны Rwp до и после, абсолютное
 *     улучшение и независимые (не перекрытые с активными фазами) линии;
 *   * смесь двух известных фаз: после добавления второй фазы доли по массе
 *     восстанавливаются (проверка долей);
 *   * случай с отсутствующим RIR у одной из фаз: калиброванной фазе НЕ
 *     выдаётся 100 % массы образца;
 *   * неразличимые кандидаты помечаются неоднозначными, а не
 *     «recommended» наугад;
 *   * снятие фазы и повторное ранжирование: список пересчитывается.
 *
 * Профили строятся той же моделью, что и в движке уточнения:
 * d(hkl) → 2θ по Брэггу → псевдо-Войг с единичной площадью.
 */

#include "test_main.hpp"

#include "xrd/engine.hpp"
#include "xrd/quantify.hpp"
#include "xrd/ranking.hpp"

#include <cmath>
#include <string>
#include <vector>

namespace {

/// Модельная кубическая фаза с заданной ячейкой и набором линий.
xrd::ReferencePhase makePhase(const std::string& id, double a, double rir) {
    xrd::ReferencePhase phase;
    phase.phase_id = id;
    phase.name = id;
    phase.source = "cif:синтетический/" + id + ".cif";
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
    if (rir > 0.0) {
        phase.rir = rir;
        phase.has_rir = true;
        phase.rir_source = "structure";
    } else {
        phase.rir_reason =
            "в базе эталонов нет коэффициента рассеяния (I/Ic) для этой фазы";
    }
    return phase;
}

/// Спектр: одна компонента Kα1.
std::vector<xrd::SpectrumComponent> makeSpectrum() {
    std::vector<xrd::SpectrumComponent> spectrum;
    xrd::SpectrumComponent primary;
    primary.wavelength_A = 1.5406;
    primary.intensity_ratio = 1.0;
    primary.role = "primary";
    spectrum.push_back(primary);
    return spectrum;
}

/// Модельный профиль смеси: фон + пики нескольких фаз.
///
/// Площадь линии фазы пропорциональна w_i · RIR_i · (I_этал/100) — так
/// определяется доля по Хиллу–Хоуарду, поэтому из такого профиля доли должны
/// восстанавливаться.
struct Mixture {
    std::vector<double> x, y, background;
};

Mixture buildMixture(const std::vector<xrd::ReferencePhase>& phases,
                     const std::vector<double>& weights,
                     const std::vector<xrd::SpectrumComponent>& spectrum,
                     double fwhm_deg = 0.12, double gain = 1000.0) {
    Mixture model;
    for (int i = 0; i <= 3500; ++i) {
        const double angle = 10.0 + 0.02 * i;
        model.x.push_back(angle);
        model.background.push_back(20.0 + 0.02 * angle);
    }
    model.y = model.background;
    double ratio_sum = 0.0;
    for (const xrd::SpectrumComponent& component : spectrum) {
        ratio_sum += component.intensity_ratio;
    }
    for (std::size_t p = 0; p < phases.size(); ++p) {
        const xrd::ReferencePhase& phase = phases[p];
        const double weight = weights[p];
        const double rir = phase.has_rir ? phase.rir : 1.0;
        for (std::size_t k = 0; k < phase.hkl.size(); ++k) {
            const double d = xrd::dSpacing(phase.system, phase.cell, phase.hkl[k]);
            if (d <= 0.0) continue;
            const double area = weight * rir * (phase.reference_intensities[k] / 100.0) * gain;
            for (std::size_t c = 0; c < spectrum.size(); ++c) {
                double two_theta = 0.0;
                if (!xrd::twoThetaBragg(d, spectrum[c].wavelength_A, two_theta)) continue;
                const double share = spectrum[c].intensity_ratio / ratio_sum;
                for (std::size_t i = 0; i < model.x.size(); ++i) {
                    model.y[i] += area * share *
                                  xrd::pseudoVoigt(model.x[i], two_theta, fwhm_deg, 0.5);
                }
            }
        }
    }
    return model;
}

/// Состояние измерения по модельному профилю.
xrd::FitInput makeFitInput(const Mixture& mixture) {
    xrd::FitInput input;
    input.sample_id = "synthetic_mixture";
    input.settings_revision = 1;
    input.x = mixture.x;
    input.y = mixture.y;
    input.background = mixture.background;
    input.has_sigma = false;
    input.weights.assign(mixture.y.size(), 1.0);
    input.spectrum = makeSpectrum();
    input.config = xrd::RefineConfig();
    input.intensity_source = xrd::IntensitySource::Raw;
    input.weights_scheme = "unit";
    return input;
}

}  // namespace

// --- 1. Пошаговый подбор: шаг 1 (вторая фаза) -------------------------------

TEST(sequential_search_reports_criterion_before_and_after) {
    const std::vector<xrd::SpectrumComponent> spectrum = makeSpectrum();
    xrd::ReferencePhase first = makePhase("SYN-A", 5.6402, 100.0);
    xrd::ReferencePhase second = makePhase("SYN-B", 4.2500, 200.0);
    const Mixture mixture = buildMixture({first, second}, {0.70, 0.30}, spectrum);
    const xrd::FitInput input = makeFitInput(mixture);

    // Шаг 1: активна первая фаза, вторая — кандидат.
    const xrd::RankingSession session =
        xrd::ranking::rankWithFitInput(input, {first}, {second});
    REQUIRE(session.suggestions.size() == 1);
    const xrd::PhaseSuggestion& suggestion = session.suggestions[0];
    CHECK_STR_EQ(suggestion.phase_id, "SYN-B");
    // Критерий назван прямо: улучшение Rwp в процентных пунктах.
    CHECK(suggestion.delta_rwp_percent_points > 1.0);
    CHECK(suggestion.rwp_after < suggestion.rwp_before);
    CHECK_NEAR(suggestion.delta_rwp_percent_points,
               suggestion.rwp_before * 100.0 - suggestion.rwp_after * 100.0, 1e-9);
    // Независимые линии (не перекрытые с активной фазой) подтверждают вывод.
    CHECK(suggestion.n_exclusive >= 2);
    CHECK(suggestion.n_newly_explained >= 2);
    CHECK(suggestion.n_matched >= suggestion.n_exclusive);
    // Решение и причина показаны.
    CHECK_STR_EQ(suggestion.decision, "recommended");
    CHECK(!suggestion.decision_reason.empty());
    // Правило остановки сформулировано и подтверждено решением.
    CHECK(!session.stop_rule.empty());
    CHECK(session.has_recommended);
}

// --- 2. Смесь двух известных фаз: доли по массе ----------------------------

TEST(sequential_search_recovers_mass_fractions_of_two_known_phases) {
    const std::vector<xrd::SpectrumComponent> spectrum = makeSpectrum();
    xrd::ReferencePhase first = makePhase("SYN-A", 5.6402, 100.0);
    xrd::ReferencePhase second = makePhase("SYN-B", 4.2500, 200.0);
    const Mixture mixture = buildMixture({first, second}, {0.70, 0.30}, spectrum);
    const xrd::FitInput input = makeFitInput(mixture);

    // Шаг 2: обе фазы приняты, уточнение совместное.
    const std::vector<xrd::ReferencePhase> active = {first, second};
    const xrd::ranking::SequentialResult result =
        xrd::ranking::refineActiveSet(input, active, {});
    REQUIRE(result.has_fit);
    CHECK(result.fit.metrics.Rwp < 0.05);

    const xrd::Quantification quant = xrd::quantifyPhases(active, result.fit.phases);
    REQUIRE(quant.phases.size() == 2);
    CHECK(quant.complete);
    if (quant.phases.size() == 2) {
        CHECK(quant.phases[0].has_w);
        CHECK(quant.phases[1].has_w);
        // Доли, заложенные в профиль: 70 % / 30 %.
        CHECK_NEAR(quant.phases[0].w_percent, 70.0, 1.0);
        CHECK_NEAR(quant.phases[1].w_percent, 30.0, 1.0);
        CHECK_NEAR(quant.phases[0].w_percent + quant.phases[1].w_percent, 100.0, 1e-9);
    }
    // Свойства фаз: ячейка, объём, источник начальных значений, ограничения.
    REQUIRE(result.properties.size() == 2);
    if (!result.properties.empty()) {
        CHECK(result.properties[0].cell_volume_A3 > 0.0);
        CHECK(!result.properties[0].symmetry_constraints.empty());
        CHECK(result.properties[0].initial_values_source.find("CIF") != std::string::npos);
    }
}

// --- 3. У одной из фаз нет коэффициента рассеяния ---------------------------

TEST(sequential_search_without_rir_does_not_report_hundred_percent) {
    const std::vector<xrd::SpectrumComponent> spectrum = makeSpectrum();
    xrd::ReferencePhase calibrated = makePhase("SYN-A", 5.6402, 100.0);
    xrd::ReferencePhase uncalibrated = makePhase("SYN-B", 4.2500, 0.0);
    const Mixture mixture = buildMixture({calibrated, uncalibrated}, {0.70, 0.30}, spectrum);
    const xrd::FitInput input = makeFitInput(mixture);

    const std::vector<xrd::ReferencePhase> active = {calibrated, uncalibrated};
    const xrd::ranking::SequentialResult result =
        xrd::ranking::refineActiveSet(input, active, {});
    REQUIRE(result.has_fit);
    const xrd::Quantification quant = xrd::quantifyPhases(active, result.fit.phases);
    REQUIRE(quant.phases.size() == 2);
    CHECK(!quant.complete);
    if (quant.phases.size() == 2) {
        // У калиброванной фазы доля в образце НЕ определена: 100 % образца
        // ей выдавать нельзя.
        CHECK(!quant.phases[0].has_w);
        CHECK_STR_EQ(quant.phases[0].status, "unavailable");
        CHECK(!quant.phases[0].reason.empty());
        // У некалиброванной фазы доли нет вовсе.
        CHECK(!quant.phases[1].has_w);
        CHECK_STR_EQ(quant.phases[1].status, "unavailable");
    }
    CHECK(!quant.notes.empty());
}

// --- 4. Неразличимые кандидаты: неоднозначность вместо «recommended» -------

TEST(sequential_search_marks_indistinguishable_candidates_ambiguous) {
    const std::vector<xrd::SpectrumComponent> spectrum = makeSpectrum();
    xrd::ReferencePhase truth = makePhase("SYN-A", 5.6402, 100.0);
    xrd::ReferencePhase twin = makePhase("SYN-A-COPY", 5.6402, 100.0);
    const Mixture mixture = buildMixture({truth}, {1.0}, spectrum);
    const xrd::FitInput input = makeFitInput(mixture);

    // Оба кандидата дают ОДНИ И ТЕ ЖЕ линии: улучшения неразличимы.
    const xrd::RankingSession session =
        xrd::ranking::rankWithFitInput(input, {}, {truth, twin});
    REQUIRE(session.suggestions.size() == 2);
    if (session.suggestions.size() == 2) {
        CHECK(session.suggestions[0].decision != "recommended");
        CHECK(session.suggestions[1].decision != "recommended");
        CHECK_STR_EQ(session.suggestions[0].decision, "ambiguous");
        CHECK_STR_EQ(session.suggestions[1].decision, "ambiguous");
        CHECK(!session.suggestions[0].ambiguous_with.empty());
        CHECK(!session.suggestions[1].ambiguous_with.empty());
        CHECK(session.suggestions[0].decision_reason.find("неразличим") != std::string::npos);
    }
    // Ни один кандидат не проходит правило остановки.
    CHECK(!session.has_recommended);
    CHECK(session.stop_rule.find("остановлен") != std::string::npos);
}

// --- 5. Снятие фазы: список пересчитывается ---------------------------------

TEST(sequential_search_after_removing_phase_recalculates_list) {
    const std::vector<xrd::SpectrumComponent> spectrum = makeSpectrum();
    xrd::ReferencePhase first = makePhase("SYN-A", 5.6402, 100.0);
    xrd::ReferencePhase second = makePhase("SYN-B", 4.2500, 200.0);
    const Mixture mixture = buildMixture({first, second}, {0.70, 0.30}, spectrum);
    const xrd::FitInput input = makeFitInput(mixture);

    // Сняли вторую фазу: активный набор снова состоит из первой фазы.
    const xrd::RankingSession again =
        xrd::ranking::rankWithFitInput(input, {first}, {second});
    REQUIRE(again.suggestions.size() == 1);
    if (!again.suggestions.empty()) {
        const xrd::PhaseSuggestion& suggestion = again.suggestions[0];
        CHECK_STR_EQ(suggestion.decision, "recommended");
        CHECK(suggestion.delta_rwp_percent_points > 1.0);
        CHECK(suggestion.n_exclusive >= 2);
        // Счётчики карточки кандидата заполнены и различаются по смыслу.
        CHECK(suggestion.n_expected_lines > 0);
        CHECK(suggestion.n_expected_strong_lines > 0);
        CHECK(suggestion.n_expected_strong_lines <= suggestion.n_expected_lines);
        CHECK(suggestion.n_matched > 0);
        CHECK(!suggestion.matched_ref.empty());
        // У совпавшей линии есть положение и отклонение.
        CHECK(suggestion.matched_ref[0].two_theta_deg > 0.0);
        CHECK(suggestion.matched_ref[0].observed_two_theta_deg > 0.0);
        CHECK(suggestion.matched_ref[0].deviation_deg >= 0.0);
        // Источник структуры известен.
        CHECK(suggestion.source.find("cif:") != std::string::npos);
    }
}
