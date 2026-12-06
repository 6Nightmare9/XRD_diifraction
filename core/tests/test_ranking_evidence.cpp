/**
 * @file test_ranking_evidence.cpp
 * @brief Независимые свидетельства в пользу кандидата: три разные величины,
 *        сопоставление по уточнённой модели и единая шкала R-факторов.
 *
 * Проверяются три независимые вещи:
 *
 *   1. НЕЗАВИСИМЫЕ СВИДЕТСТВА. Считаются три РАЗНЫЕ величины:
 *        (а) n_matched_reflections — совпавшие теоретические отражения;
 *        (б) n_matched_peaks — РАЗНЫЕ пики образца, с которыми они
 *            сопоставлены;
 *        (в) n_newly_explained — РАЗНЫЕ пики, впервые объяснённые кандидатом.
 *      Порог независимых свидетельств проверяется по (в): два hkl, попавшие
 *      в ОДИН пик, — это одно свидетельство, а не два.
 *
 *   2. ПОДТВЕРЖДАЮЩИЕ ЛИНИИ ИЗ УТОЧНЁННОЙ МОДЕЛИ. Сопоставление идёт по
 *      результату движка, а не по исходной ячейке: начальная ячейка задаётся
 *      так, чтобы после уточнения отражение пересекло границу допуска.
 *      Контрольный вариант с зафиксированной ячейкой сохраняет прежнее
 *      поведение.
 *
 *   3. ВЕСА ПРИ СРАВНЕНИИ Rwp. Фоновая, активная и совместная модели
 *      считаются по одному набору весов и в одной шкале наблюдаемых
 *      интенсивностей; Rwp пересчитывается независимо от метрик ядра.
 */

#include "test_main.hpp"

#include "xrd/engine.hpp"
#include "xrd/peaks.hpp"
#include "xrd/ranking.hpp"
#include "xrd/spectrum.hpp"

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

namespace {

/// Длина волны Kα1, А (как в тестах ядра).
constexpr double kLambdaKAlpha1 = 1.5406;
/// Длина волны Kα2, А.
constexpr double kLambdaKAlpha2 = 1.54436;
/// Параметр решётки синтетической кубической фазы, Å.
constexpr double kCellA = 4.0;
/// Фон синтетического профиля.
constexpr double kBackground = 20.0;

/// Спектр излучения: только Kα1.
std::vector<xrd::SpectrumComponent> monoSpectrum() {
    std::vector<xrd::SpectrumComponent> spectrum;
    xrd::SpectrumComponent primary;
    primary.wavelength_A = kLambdaKAlpha1;
    primary.intensity_ratio = 1.0;
    primary.role = "primary";
    spectrum.push_back(primary);
    return spectrum;
}

/// Спектр излучения: дублет Kα1/Kα2.
std::vector<xrd::SpectrumComponent> doubletSpectrum() {
    std::vector<xrd::SpectrumComponent> spectrum = monoSpectrum();
    xrd::SpectrumComponent secondary;
    secondary.wavelength_A = kLambdaKAlpha2;
    secondary.intensity_ratio = 0.5;
    secondary.role = "secondary";
    spectrum.push_back(secondary);
    return spectrum;
}

/// Кубическая фаза с заданными отражениями (h, k, l).
xrd::ReferencePhase cubicPhase(const std::string& phase_id, double a,
                               const std::vector<xrd::Hkl>& reflections) {
    xrd::ReferencePhase phase;
    phase.phase_id = phase_id;
    phase.name = phase_id;
    phase.system = xrd::CrystalSystem::Cubic;
    phase.cell.a = a;
    phase.cell.b = a;
    phase.cell.c = a;
    phase.hkl = reflections;
    phase.reference_intensities.assign(reflections.size(), 100.0);
    return phase;
}

/// Отражение (h, k, l).
xrd::Hkl hkl(int h, int k, int l) {
    xrd::Hkl value;
    value.h = h;
    value.k = k;
    value.l = l;
    return value;
}

/// Угол Брэгга для отражения заданной ячейки, ° 2θ.
double twoThetaOf(double a, const xrd::Hkl& reflection, double lambda) {
    const double d = xrd::dSpacing(xrd::CrystalSystem::Cubic,
                                   xrd::Cell{a, a, a, 90, 90, 90}, reflection);
    double two_theta = 0.0;
    xrd::twoThetaBragg(d, lambda, two_theta);
    return two_theta;
}

/// Синтетический профиль: фон и пики заданной высоты.
struct Profile {
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> background;
};

Profile makeProfile(const std::vector<double>& peak_positions,
                    const std::vector<double>& peak_heights) {
    Profile profile;
    for (int i = 0; i <= 5000; ++i) {
        const double angle = 10.0 + 0.02 * i;
        profile.x.push_back(angle);
        profile.background.push_back(kBackground);
        profile.y.push_back(kBackground);
    }
    for (std::size_t p = 0; p < peak_positions.size(); ++p) {
        for (std::size_t i = 0; i < profile.x.size(); ++i) {
            profile.y[i] += peak_heights[p] * xrd::pseudoVoigt(
                profile.x[i], peak_positions[p], 0.15, 0.5);
        }
    }
    return profile;
}

/// Наблюдаемые пики образца: список ядра с заданными положениями.
///
/// Ширина не задаётся (0) — допуск сопоставления остаётся постоянным
/// (0,06°), иначе тест зависел бы от ширины пика.
std::vector<xrd::Peak> observedPeaksAt(const std::vector<double>& positions) {
    std::vector<xrd::Peak> peaks;
    for (std::size_t i = 0; i < positions.size(); ++i) {
        xrd::Peak peak;
        peak.index = static_cast<int>(i);
        peak.two_theta_deg = positions[i];
        peak.intensity = 100.0;
        peaks.push_back(peak);
    }
    return peaks;
}

/// Конфигурация уточнения для синтетических профилей.
///
/// Фон задан явно и входит в модель, поэтому Iнабл и Iрасч живут в одной
/// шкале наблюдаемых интенсивностей.
xrd::RefineConfig syntheticConfig() {
    xrd::RefineConfig cfg;
    cfg.method = "pawley";
    cfg.background_mode = "model";
    cfg.max_iterations = 60;
    cfg.output_threshold = 0.2;
    return cfg;
}

/// Независимый пересчёт Rwp по формуле
///     Rwp = sqrt(Σ wᵢ (Iнаблᵢ − Iрасчᵢ)² / Σ wᵢ Iнаблᵢ²).
///
/// Здесь НЕ используются метрики ядра: величина пересчитывается по
/// формуле, чтобы проверить шкалу и набор точек.
double rwpByFormula(const std::vector<double>& observed,
                    const std::vector<double>& calculated,
                    const std::vector<double>& weights) {
    double numerator = 0.0;
    double denominator = 0.0;
    for (std::size_t i = 0; i < observed.size(); ++i) {
        const double difference = observed[i] - calculated[i];
        numerator += weights[i] * difference * difference;
        denominator += weights[i] * observed[i] * observed[i];
    }
    if (!(denominator > 0.0)) return std::numeric_limits<double>::quiet_NaN();
    return std::sqrt(numerator / denominator);
}

}  // namespace

// --- 1. Два hkl кандидата в ОДНОМ новом пике: одно свидетельство, не два ---

TEST(ranking_evidence_two_hkl_in_one_peak_is_one_evidence) {
    // (300) и (221) кубической ячейки a = 4 Å дают ОДНО и то же
    // межплоскостное расстояние, поэтому оба отражения попадают в один пик.
    const double peak = twoThetaOf(kCellA, hkl(3, 0, 0), kLambdaKAlpha1);
    const Profile profile = makeProfile({peak}, {120.0});
    const std::vector<xrd::Peak> peaks = observedPeaksAt({peak});

    xrd::TrialOptions options;
    options.background = &profile.background;
    options.observed_peaks = &peaks;

    const xrd::ReferencePhase candidate =
        cubicPhase("SYN-CUB", kCellA, {hkl(3, 0, 0), hkl(2, 2, 1)});
    const std::vector<xrd::CandidateEvaluation> evaluations = xrd::rankCandidates(
        profile.x, profile.y, {}, {candidate}, monoSpectrum(), syntheticConfig(),
        nullptr, 1.0, 2, nullptr, nullptr, options);
    REQUIRE(evaluations.size() == 1);
    const xrd::CandidateEvaluation& evaluation = evaluations[0];

    // (а) совпавших теоретических отражений — два (по одному на hkl);
    // (б) РАЗНЫХ пиков образца — один;
    // (в) независимых свидетельств — одно.
    CHECK_EQ(evaluation.n_matched_reflections, 2);
    CHECK_EQ(evaluation.n_matched, 2);
    CHECK_EQ(evaluation.n_matched_peaks, 1);
    CHECK_EQ(evaluation.n_newly_explained, 1);
    CHECK_EQ(evaluation.n_exclusive, 1);
    REQUIRE(evaluation.matched_ref.size() == 2);
    // Оба отражения сопоставлены с ОДНИМ и тем же пиком (дедупликация по
    // индексу пика в данном измерении).
    CHECK_EQ(evaluation.matched_ref[0].observed_peak_index,
             evaluation.matched_ref[1].observed_peak_index);
    CHECK(evaluation.matched_ref[0].exclusive);
    CHECK(evaluation.matched_ref[1].exclusive);
    // Порог двух независимых свидетельств НЕ пройден.
    CHECK_STR_EQ(evaluation.decision, "ambiguous");
    CHECK(evaluation.decision_reason.find("независимым") != std::string::npos);
}

// --- 2. Два hkl кандидата в ДВУХ новых пиках: свидетельств два -------------

TEST(ranking_evidence_two_new_peaks_pass_the_threshold) {
    // Тот же кандидат, но (300)/(221) дают один пик, а (400) — второй.
    const double peak_first = twoThetaOf(kCellA, hkl(3, 0, 0), kLambdaKAlpha1);
    const double peak_second = twoThetaOf(kCellA, hkl(4, 0, 0), kLambdaKAlpha1);
    const Profile profile = makeProfile({peak_first, peak_second}, {120.0, 80.0});
    const std::vector<xrd::Peak> peaks =
        observedPeaksAt({peak_first, peak_second});

    xrd::TrialOptions options;
    options.background = &profile.background;
    options.observed_peaks = &peaks;

    const xrd::ReferencePhase candidate =
        cubicPhase("SYN-CUB", kCellA, {hkl(3, 0, 0), hkl(2, 2, 1), hkl(4, 0, 0)});
    const std::vector<xrd::CandidateEvaluation> evaluations = xrd::rankCandidates(
        profile.x, profile.y, {}, {candidate}, monoSpectrum(), syntheticConfig(),
        nullptr, 1.0, 2, nullptr, nullptr, options);
    REQUIRE(evaluations.size() == 1);
    const xrd::CandidateEvaluation& evaluation = evaluations[0];

    // Три совпавших отражения, но РАЗНЫХ новых пиков — два.
    CHECK_EQ(evaluation.n_matched_reflections, 3);
    CHECK_EQ(evaluation.n_matched_peaks, 2);
    CHECK_EQ(evaluation.n_newly_explained, 2);
    CHECK_EQ(evaluation.n_exclusive, 2);
    // Порог двух независимых свидетельств пройден (при выполнении остальных
    // условий: улучшение Rwp выше порога).
    CHECK_STR_EQ(evaluation.decision, "recommended");
}

// --- 3. Пик, уже объяснённый активной фазой, свидетельством не является ---

TEST(ranking_evidence_peak_already_explained_by_active_gives_no_evidence) {
    const double peak = twoThetaOf(kCellA, hkl(3, 0, 0), kLambdaKAlpha1);
    const Profile profile = makeProfile({peak}, {120.0});
    const std::vector<xrd::Peak> peaks = observedPeaksAt({peak});

    xrd::TrialOptions options;
    options.background = &profile.background;
    options.observed_peaks = &peaks;

    // Активная фаза объясняет тот же пик: (300) при a = 4 Å.
    const xrd::ReferencePhase active =
        cubicPhase("SYN-ACT", kCellA, {hkl(3, 0, 0)});
    const xrd::ReferencePhase candidate =
        cubicPhase("SYN-CUB", kCellA, {hkl(3, 0, 0), hkl(2, 2, 1)});
    const std::vector<xrd::CandidateEvaluation> evaluations = xrd::rankCandidates(
        profile.x, profile.y, {active}, {candidate}, monoSpectrum(),
        syntheticConfig(), nullptr, 1.0, 2, nullptr, nullptr, options);
    REQUIRE(evaluations.size() == 1);
    const xrd::CandidateEvaluation& evaluation = evaluations[0];

    // Совпадения есть (два отражения, один пик), но новых пиков нет: пик уже
    // объяснён активной фазой.
    CHECK_EQ(evaluation.n_matched_reflections, 2);
    CHECK_EQ(evaluation.n_matched_peaks, 1);
    CHECK_EQ(evaluation.n_newly_explained, 0);
    CHECK_EQ(evaluation.n_exclusive, 0);
    REQUIRE(!evaluation.matched_ref.empty());
    CHECK(!evaluation.matched_ref[0].exclusive);
    CHECK(evaluation.matched_ref[0].overlap);
    // Порог двух независимых свидетельств НЕ пройден.
    CHECK_STR_EQ(evaluation.decision, "ambiguous");
}

// --- 4. Группировка компонентов Kα1/Kα2 одного hkl -------------------------

TEST(ranking_evidence_doublet_components_keep_hkl_grouping) {
    const std::vector<xrd::SpectrumComponent> spectrum = doubletSpectrum();
    const double peak_first = twoThetaOf(kCellA, hkl(3, 0, 0), kLambdaKAlpha1);
    const double peak_second = twoThetaOf(kCellA, hkl(3, 0, 0), kLambdaKAlpha2);
    const Profile profile = makeProfile({peak_first, peak_second}, {120.0, 60.0});
    const std::vector<xrd::Peak> peaks =
        observedPeaksAt({peak_first, peak_second});

    xrd::TrialOptions options;
    options.background = &profile.background;
    options.observed_peaks = &peaks;

    const xrd::ReferencePhase candidate =
        cubicPhase("SYN-CUB", kCellA, {hkl(3, 0, 0)});
    const std::vector<xrd::CandidateEvaluation> evaluations = xrd::rankCandidates(
        profile.x, profile.y, {}, {candidate}, spectrum, syntheticConfig(),
        nullptr, 1.0, 2, nullptr, nullptr, options);
    REQUIRE(evaluations.size() == 1);
    const xrd::CandidateEvaluation& evaluation = evaluations[0];

    // Одно hkl, две компоненты спектра: два совпавших отражения (Kα1 и Kα2),
    // два РАЗНЫХ наблюдаемых максимума, но НЕ ДВА независимых свидетельства.
    //
    // Правило контракта: спектральные компоненты одного отражения — одна
    // группа и одно свидетельство. Математическое разложение максимума не
    // создаёт дополнительного голоса в пользу фазы.
    CHECK_EQ(evaluation.n_matched_reflections, 2);
    CHECK_EQ(evaluation.n_matched_peaks, 2);
    CHECK_EQ(evaluation.n_newly_explained, 1);
    REQUIRE(evaluation.matched_ref.size() == 2);
    // ГРУППИРОВКА: обе компоненты относятся к ОДНОМУ hkl — общий
    // reflection_id, но разные положения и разные пики.
    CHECK(!evaluation.matched_ref[0].reflection_id.empty());
    CHECK_STR_EQ(evaluation.matched_ref[0].reflection_id,
                 evaluation.matched_ref[1].reflection_id);
    CHECK(evaluation.matched_ref[0].observed_peak_index !=
          evaluation.matched_ref[1].observed_peak_index);
    CHECK(std::fabs(evaluation.matched_ref[0].two_theta_deg - peak_first) < 1e-6);
    CHECK(std::fabs(evaluation.matched_ref[1].two_theta_deg - peak_second) < 1e-6);

    // Явные счётчики по типам свидетельств: одно отражение — одна группа.
    const xrd::EvidenceCounters counters = xrd::ranking::evidenceCounters(evaluation.matched_ref);
    CHECK_EQ(counters.n_matched_hkl, 1);
    CHECK_EQ(counters.n_observed_groups, 1);
    CHECK_EQ(counters.n_new_evidence, 1);
    CHECK_EQ(counters.n_spectral_duplicates, 1);
    REQUIRE(counters.groups.size() == 1);
    CHECK_STR_EQ(counters.groups[0].origin, "spectral");
    CHECK_EQ(counters.groups[0].n_reflections, 1);
    CHECK_EQ(counters.groups[0].n_components, 2);
    CHECK_EQ(counters.groups[0].n_removed_votes, 1);
}

// --- 5. Подтверждающие линии — из фактически уточнённой модели -------------

TEST(ranking_evidence_uses_refined_model_positions) {
    const double peak_first = twoThetaOf(kCellA, hkl(3, 0, 0), kLambdaKAlpha1);
    const double peak_second = twoThetaOf(kCellA, hkl(4, 0, 0), kLambdaKAlpha1);
    const Profile profile = makeProfile({peak_first, peak_second}, {120.0, 80.0});
    const std::vector<xrd::Peak> peaks =
        observedPeaksAt({peak_first, peak_second});

    // Начальная ячейка задана так, что отражения НЕ попадают в допуск
    // сопоставления: (300) при a = 4,05 Å отстоит от пика больше чем на
    // 0,06°. После уточнения ячейка приходит к наблюдаемым положениям.
    const double a_initial = 4.05;
    CHECK(std::fabs(twoThetaOf(a_initial, hkl(3, 0, 0), kLambdaKAlpha1) - peak_first) > 0.06);

    xrd::RefineConfig config = syntheticConfig();
    config.refine_cell = true;
    config.cell_rel_bounds = 0.05;

    xrd::TrialOptions options;
    options.background = &profile.background;
    options.observed_peaks = &peaks;

    const xrd::ReferencePhase candidate =
        cubicPhase("SYN-CUB", a_initial, {hkl(3, 0, 0), hkl(4, 0, 0)});
    const std::vector<xrd::CandidateEvaluation> evaluations = xrd::rankCandidates(
        profile.x, profile.y, {}, {candidate}, monoSpectrum(), config,
        nullptr, 1.0, 2, nullptr, nullptr, options);
    REQUIRE(evaluations.size() == 1);
    const xrd::CandidateEvaluation& evaluation = evaluations[0];

    // Итоговое решение: после уточнения оба отражения попали в допуск, и
    // кандидат подтверждён двумя независимыми свидетельствами.
    CHECK_EQ(evaluation.n_matched_reflections, 2);
    CHECK_EQ(evaluation.n_matched_peaks, 2);
    CHECK_EQ(evaluation.n_newly_explained, 2);
    CHECK_STR_EQ(evaluation.decision, "recommended");
    REQUIRE(evaluation.matched_ref.size() == 2);
    // Идентификаторы наблюдаемых пиков — те же, что заданы в измерении.
    CHECK_EQ(evaluation.matched_ref[0].observed_peak_index, 0);
    CHECK_EQ(evaluation.matched_ref[1].observed_peak_index, 1);
    // Расчётный угол в объяснении совпадает с углом отражения в РЕЗУЛЬТАТЕ
    // ДВИЖКА: объяснение берётся из уточнённой модели, а не из исходной
    // ячейки.
    const xrd::RefineResult joint = xrd::refinePattern(
        profile.x, profile.y, {candidate}, monoSpectrum(), config, nullptr,
        &profile.background, nullptr, nullptr, 1.0, nullptr);
    REQUIRE(joint.reflections.size() == 2);
    for (const xrd::MatchedRef& line : evaluation.matched_ref) {
        bool found = false;
        for (const xrd::Reflection& reflection : joint.reflections) {
            if (std::fabs(reflection.two_theta_deg - line.two_theta_deg) > 1e-9) continue;
            found = true;
            CHECK_STR_EQ(reflection.reflection_id, line.reflection_id);
            CHECK_NEAR(reflection.two_theta_deg, line.two_theta_deg, 1e-12);
            break;
        }
        CHECK(found);
    }
    // Уточнённая ячейка пришла к наблюдаемым положениям.
    REQUIRE(joint.phases.size() == 1);
    CHECK(std::fabs(joint.phases[0].cell.a - kCellA) < 0.02);

    // Контрольный вариант: ячейка зафиксирована — прежнее поведение, отражения
    // остаются вне допуска и совпадений нет.
    xrd::RefineConfig fixed = syntheticConfig();
    fixed.refine_cell = false;
    xrd::TrialOptions fixed_options;
    fixed_options.background = &profile.background;
    fixed_options.observed_peaks = &peaks;
    const std::vector<xrd::CandidateEvaluation> fixed_evaluations =
        xrd::rankCandidates(profile.x, profile.y, {}, {candidate}, monoSpectrum(),
                            fixed, nullptr, 1.0, 2, nullptr, nullptr,
                            fixed_options);
    REQUIRE(fixed_evaluations.size() == 1);
    CHECK_EQ(fixed_evaluations[0].n_matched_reflections, 0);
    CHECK_EQ(fixed_evaluations[0].n_newly_explained, 0);
    CHECK_STR_EQ(fixed_evaluations[0].decision, "ambiguous");
}

// --- 6. Веса при сравнении Rwp: одна схема, одна шкала, один набор точек ---

TEST(ranking_weights_apply_to_background_active_and_joint_models) {
    // Небольшой профиль с двумя пиками.
    const double peak_first = twoThetaOf(kCellA, hkl(3, 0, 0), kLambdaKAlpha1);
    const double peak_second = twoThetaOf(kCellA, hkl(4, 0, 0), kLambdaKAlpha1);
    const Profile profile = makeProfile({peak_first, peak_second}, {120.0, 80.0});
    const std::vector<xrd::Peak> peaks =
        observedPeaksAt({peak_first, peak_second});

    // ЯВНО заданные неодинаковые положительные веса: точка у первого пика
    // весит в 25 раз больше точки у второго. Замена их на единичные заметно
    // меняет результат (проверяется в конце теста).
    std::vector<double> weights(profile.x.size(), 1.0);
    for (std::size_t i = 0; i < weights.size(); ++i) {
        weights[i] = (std::fabs(profile.x[i] - peak_first) < 0.3) ? 25.0 : 1.0;
    }

    xrd::TrialOptions options;
    options.background = &profile.background;
    options.observed_peaks = &peaks;
    options.weights = &weights;

    const xrd::ReferencePhase active =
        cubicPhase("SYN-ACT", kCellA, {hkl(3, 0, 0)});
    const xrd::ReferencePhase candidate =
        cubicPhase("SYN-CUB", kCellA, {hkl(4, 0, 0)});
    const std::vector<xrd::CandidateEvaluation> evaluations = xrd::rankCandidates(
        profile.x, profile.y, {active}, {candidate}, monoSpectrum(),
        syntheticConfig(), nullptr, 1.0, 2, nullptr, nullptr, options);
    REQUIRE(evaluations.size() == 1);
    const xrd::CandidateEvaluation& evaluation = evaluations[0];

    // Разрешение весов — общим путём ядра: явные веса имеют приоритет.
    const xrd::ResolvedWeights resolved = xrd::resolveWeights(
        profile.y, &weights, nullptr, &profile.y, nullptr, syntheticConfig());
    CHECK_EQ(resolved.values.size(), weights.size());
    for (std::size_t i = 0; i < weights.size(); ++i) {
        CHECK_NEAR(resolved.values[i], weights[i], 1e-12);
    }

    // Независимый пересчёт Rwp по формуле (метрики ядра не используются).
    const xrd::RefineResult active_fit = xrd::refinePattern(
        profile.x, profile.y, {active}, monoSpectrum(), syntheticConfig(), nullptr,
        &profile.background, nullptr, nullptr, 1.0, &resolved);
    const xrd::RefineResult joint_fit = xrd::refinePattern(
        profile.x, profile.y, {active, candidate}, monoSpectrum(),
        syntheticConfig(), nullptr, &profile.background, nullptr, nullptr, 1.0,
        &resolved);

    // Rwp — ДОЛЯ (безразмерная величина).
    const double rwp_before = rwpByFormula(active_fit.observed, active_fit.calculated,
                                           resolved.values);
    const double rwp_after = rwpByFormula(joint_fit.observed, joint_fit.calculated,
                                          resolved.values);
    CHECK_NEAR(evaluation.rwp_before, rwp_before, 1e-9);
    CHECK_NEAR(evaluation.rwp_after, rwp_after, 1e-9);
    // УЛУЧШЕНИЕ — в ПРОЦЕНТНЫХ ПУНКТАХ (доля × 100).
    CHECK_NEAR(evaluation.delta_rwp_percent_points,
               100.0 * (evaluation.rwp_before - evaluation.rwp_after), 1e-9);
    CHECK(evaluation.rwp_after < evaluation.rwp_before);
    CHECK(evaluation.delta_rwp_percent_points > 1.0);

    // Фоновая модель «только фон» — в той же шкале и с теми же весами.
    const double rwp_base = xrd::ranking::backgroundOnlyRwp(
        profile.x, profile.y, resolved.values, std::vector<double>(profile.x.size(), 0.0),
        syntheticConfig());
    CHECK_NEAR(evaluation.rwp_base, rwp_base, 1e-12);

    // Случайная замена весов на единичные даёт ЗАМЕТНО другой результат.
    std::vector<double> unit_weights(profile.x.size(), 1.0);
    const xrd::ResolvedWeights unit_resolved = xrd::resolveWeights(
        profile.y, &unit_weights, nullptr, &profile.y, nullptr, syntheticConfig());
    const xrd::RefineResult joint_unit = xrd::refinePattern(
        profile.x, profile.y, {active, candidate}, monoSpectrum(),
        syntheticConfig(), nullptr, &profile.background, nullptr, nullptr, 1.0,
        &unit_resolved);
    const double rwp_after_unit = rwpByFormula(joint_unit.observed,
                                                joint_unit.calculated,
                                                unit_resolved.values);
    CHECK(std::fabs(rwp_after_unit - rwp_after) > 1e-3);
}

// --- 7. Приоритет весов: явно заданные веса важнее столбца σ -----------------

TEST(ranking_weights_priority_explicit_weights_over_sigma) {
    const double peak_first = twoThetaOf(kCellA, hkl(3, 0, 0), kLambdaKAlpha1);
    const double peak_second = twoThetaOf(kCellA, hkl(4, 0, 0), kLambdaKAlpha1);
    const Profile profile = makeProfile({peak_first, peak_second}, {120.0, 80.0});
    const std::vector<xrd::Peak> peaks =
        observedPeaksAt({peak_first, peak_second});

    // Столбец σ: равномерный (1,0) и неоднородный.
    std::vector<double> sigma_uniform(profile.x.size(), 1.0);
    std::vector<double> sigma_nonuniform(profile.x.size(), 1.0);
    for (std::size_t i = 0; i < sigma_nonuniform.size(); ++i) {
        if (std::fabs(profile.x[i] - peak_first) < 0.3) sigma_nonuniform[i] = 0.2;
    }
    // Явные веса, НЕ совпадающие с 1/σ²: по приоритету они выигрывают.
    std::vector<double> weights(profile.x.size(), 1.0);
    for (std::size_t i = 0; i < weights.size(); ++i) {
        weights[i] = (std::fabs(profile.x[i] - peak_second) < 0.3) ? 9.0 : 1.0;
    }

    const xrd::ResolvedWeights from_sigma = xrd::resolveWeights(
        profile.y, nullptr, &sigma_nonuniform, &profile.y, nullptr,
        syntheticConfig());
    CHECK_STR_EQ(from_sigma.scheme, xrd::kWeightsFromSigma);
    const xrd::ResolvedWeights from_explicit = xrd::resolveWeights(
        profile.y, &weights, &sigma_nonuniform, &profile.y, nullptr,
        syntheticConfig());
    // Явные веса применены, а не подменены моделью неопределённостей.
    CHECK_STR_EQ(from_explicit.scheme, xrd::kWeightsExplicit);
    CHECK_NEAR(from_explicit.values[0], weights[0], 1e-12);
    // Значения различаются: 1/σ² в первом пике = 25, явные веса там = 1.
    bool differs = false;
    for (std::size_t i = 0; i < weights.size(); ++i) {
        if (std::fabs(from_sigma.values[i] - from_explicit.values[i]) > 1e-9) {
            differs = true;
            break;
        }
    }
    CHECK(differs);

    // Явные веса, СОВПАДАЮЩИЕ с 1/σ², сохраняют схему poisson_from_sigma:
    // статистические величины остаются доступны.
    std::vector<double> matching_weights(profile.x.size(), 0.0);
    for (std::size_t i = 0; i < matching_weights.size(); ++i) {
        matching_weights[i] = 1.0 / (sigma_nonuniform[i] * sigma_nonuniform[i]);
    }
    const xrd::ResolvedWeights matching = xrd::resolveWeights(
        profile.y, &matching_weights, &sigma_nonuniform, &profile.y, nullptr,
        syntheticConfig());
    CHECK_STR_EQ(matching.scheme, xrd::kWeightsFromSigma);
    // Равные веса при наличии σ — тоже приоритет явных весов.
    std::vector<double> unit_weights(profile.x.size(), 1.0);
    const xrd::ResolvedWeights unit_explicit = xrd::resolveWeights(
        profile.y, &unit_weights, &sigma_nonuniform, &profile.y, nullptr,
        syntheticConfig());
    CHECK_STR_EQ(unit_explicit.scheme, xrd::kWeightsExplicit);
    // Без явных весов приоритет у σ.
    const xrd::ResolvedWeights sigma_only = xrd::resolveWeights(
        profile.y, nullptr, &sigma_uniform, &profile.y, nullptr, syntheticConfig());
    CHECK_STR_EQ(sigma_only.scheme, xrd::kWeightsFromSigma);
}
