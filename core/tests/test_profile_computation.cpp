/**
 * @file test_profile_computation.cpp
 * @brief Единый результат профильного расчёта: тождество остатка, независимость
 *        сглаживания и фона, срез по маске.
 *
 * Проверяется то, что обязано выполняться для любого расчёта:
 *
 *   1) ΔI = Iисходное − (Iфон + сумма фазовых вкладов)
 *      = (Iисходное − Iфон) − сумма фазовых вкладов —
 *      и в режиме «фон в модели», и в режиме «фон вычтен»;
 *   2) сглаживание — независимая операция: фон от неё не зависит, а выключенное
 *      сглаживание не меняет фон и исходный сигнал;
 *   3) маска выбирает набор точек, по которому считаются остаток и метрики.
 *
 * Тест работает через публичный прикладный API (xrd/analysis_service.hpp).
 */

#include "test_main.hpp"
#include "test_paths.hpp"

#include "xrd/analysis_service.hpp"

#include <cmath>
#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

namespace {

/// Демонстрационное измерение: синтетический .mdi образца SrW N5.
std::filesystem::path exampleMeasurement() {
    return xrdtest::testDataFile("legacy_mdi/examples/SrW_N5_synthetic.mdi");
}

/// Простая кубическая фаза для пробного уточнения.
xrd::PhaseModel simplePhase() {
    xrd::PhaseModel model;
    model.phase.phase_id = "test-cubic";
    model.phase.name = "Test cubic";
    model.phase.system = xrd::CrystalSystem::Cubic;
    model.phase.cell.a = 4.0;
    model.phase.cell.b = 4.0;
    model.phase.cell.c = 4.0;
    model.phase.cell.alpha = 90.0;
    model.phase.cell.beta = 90.0;
    model.phase.cell.gamma = 90.0;
    model.phase.hkl = {{1, 0, 0}, {1, 1, 0}, {2, 0, 0}};
    model.phase.reference_intensities = {100.0, 20.0, 30.0};
    model.label = "Test cubic";
    return model;
}

/// Подготовленный профиль с фоном и пиками.
xrd::PreparedProfile prepare(const xrd::AnalysisService& service,
                             const xrd::Measurement& measurement,
                             bool smooth) {
    xrd::PreparationOptions options;
    options.smooth = smooth;
    return service.prepare_profile(measurement, options, xrd::ManualEdits());
}

/// Максимальное расхождение тождества остатка по всем точкам анализа.
double identityError(const xrd::ProfileComputation& computation) {
    double worst = 0.0;
    for (std::size_t i = 0; i < computation.size(); ++i) {
        if (!std::isfinite(computation.residual[i])) continue;
        const double direct = computation.raw[i] -
                              (computation.background[i] + computation.phase_sum[i]);
        const double staged = (computation.raw[i] - computation.background[i]) -
                              computation.phase_sum[i];
        const double scale = 1.0 + std::fabs(computation.raw[i]);
        worst = std::max(worst,
                          std::max(std::fabs(direct - computation.residual[i]),
                                   std::fabs(staged - computation.residual[i])) / scale);
    }
    return worst;
}

}  // namespace

TEST(profile_computation_residual_identity_holds_with_background_in_model) {
    const xrd::AnalysisService service;
    const xrd::Measurement measurement = service.import_measurement(exampleMeasurement());
    REQUIRE(measurement.ok());

    const xrd::PreparedProfile prepared = prepare(service, measurement, true);
    REQUIRE(prepared.ok());

    xrd::FitInput input = prepared.make_fit_input("SrW N5", measurement.profile.source_path);
    input.intensity_source = xrd::IntensitySource::Raw;

    xrd::RefinementOptions options;
    options.config.max_iterations = 15;
    options.config.inner_iterations = 3;
    const std::vector<xrd::PhaseModel> phases = {simplePhase()};

    const xrd::ProfileComputation computation =
        service.compute_profile(input, phases, options);
    REQUIRE(computation.ok());
    REQUIRE(computation.size() == prepared.size());
    REQUIRE(computation.has_metrics);

    // Тождество остатка выполняется поточечно.
    std::string reason;
    CHECK(xrd::checkResidualIdentity(computation, reason));
    CHECK(identityError(computation) < 1e-9);

    // Остаток равен разности наблюдаемого сигнала и полного расчёта.
    for (std::size_t i = 0; i < computation.size(); ++i) {
        if (!std::isfinite(computation.residual[i])) continue;
        CHECK_NEAR(computation.residual[i],
                   computation.observed[i] - computation.calculated[i], 1e-9);
    }
    // Метрики посчитаны по тому же набору точек.
    CHECK_EQ(computation.n_selected(), prepared.size());
    CHECK(computation.metrics.n_observations > 0);
}

TEST(profile_computation_residual_identity_holds_with_subtracted_background) {
    const xrd::AnalysisService service;
    const xrd::Measurement measurement = service.import_measurement(exampleMeasurement());
    REQUIRE(measurement.ok());

    const xrd::PreparedProfile prepared = prepare(service, measurement, true);
    REQUIRE(prepared.ok());

    // Режим «фон вычтен»: наблюдаемый сигнал — raw − фон, в модель фона
    // входит ноль, а вычтенный фон возвращает масштаб R-факторов.
    xrd::FitInput input = prepared.make_fit_input("SrW N5", measurement.profile.source_path);
    input.intensity_source = xrd::IntensitySource::BackgroundSubtracted;
    for (std::size_t i = 0; i < input.y.size(); ++i) {
        input.y[i] = prepared.raw[i] - prepared.background[i];
        input.background_offset.push_back(prepared.background[i]);
    }
    input.background.assign(prepared.background.size(), 0.0);

    xrd::RefinementOptions options;
    options.config.max_iterations = 15;
    options.config.inner_iterations = 3;
    const std::vector<xrd::PhaseModel> phases = {simplePhase()};

    const xrd::ProfileComputation computation =
        service.compute_profile(input, phases, options);
    REQUIRE(computation.ok());
    std::string reason;
    CHECK(xrd::checkResidualIdentity(computation, reason));

    // Величина остатка в обоих режимах фона одна и та же: режим меняет
    // только шкалу записи наблюдаемого сигнала.
    xrd::FitInput raw_input = prepared.make_fit_input("SrW N5",
                                                      measurement.profile.source_path);
    raw_input.intensity_source = xrd::IntensitySource::Raw;
    const xrd::ProfileComputation raw_computation =
        service.compute_profile(raw_input, phases, options);
    REQUIRE(raw_computation.ok());
    for (std::size_t i = 0; i < computation.size(); ++i) {
        if (!std::isfinite(computation.residual[i])) continue;
        CHECK_NEAR(computation.residual[i], raw_computation.residual[i], 1e-6);
    }
}

TEST(profile_computation_mask_selects_points_of_analysis) {
    const xrd::AnalysisService service;
    const xrd::Measurement measurement = service.import_measurement(exampleMeasurement());
    REQUIRE(measurement.ok());

    xrd::PreparationOptions options;
    options.use_mask_range = true;
    options.mask_from_deg = 20.0;
    options.mask_to_deg = 60.0;
    const xrd::PreparedProfile prepared =
        service.prepare_profile(measurement, options, xrd::ManualEdits());
    REQUIRE(prepared.ok());

    const xrd::FitInput input =
        prepared.make_fit_input("SrW N5", measurement.profile.source_path);
    xrd::RefinementOptions refine_options;
    refine_options.config.max_iterations = 10;
    refine_options.config.inner_iterations = 3;
    const std::vector<xrd::PhaseModel> phases = {simplePhase()};

    const xrd::ProfileComputation computation =
        service.compute_profile(input, phases, refine_options);
    REQUIRE(computation.ok());
    // Полная сетка остаётся полной, но точки вне маски не входят в расчёт.
    CHECK_EQ(computation.size(), prepared.size());
    CHECK(computation.n_selected() < computation.size());
    for (std::size_t i = 0; i < computation.size(); ++i) {
        const bool inside = prepared.mask[i] != 0;
        if (inside) {
            CHECK(std::isfinite(computation.residual[i]));
        } else {
            CHECK(!std::isfinite(computation.residual[i]));
        }
    }
    CHECK(computation.metrics.n_observations <=
          static_cast<int>(computation.n_selected()));
}

TEST(smoothing_and_background_are_independent_operations) {
    const xrd::AnalysisService service;
    const xrd::Measurement measurement = service.import_measurement(exampleMeasurement());
    REQUIRE(measurement.ok());

    const xrd::PreparedProfile smoothed = prepare(service, measurement, true);
    const xrd::PreparedProfile plain = prepare(service, measurement, false);
    REQUIRE(smoothed.ok());
    REQUIRE(plain.ok());

    // Фон от сглаживания не зависит: он считается по исходному сигналу.
    REQUIRE(smoothed.background.size() == plain.background.size());
    for (std::size_t i = 0; i < smoothed.background.size(); ++i) {
        CHECK_NEAR(smoothed.background[i], plain.background[i], 1e-12);
    }
    // Исходный сигнал тоже не меняется.
    REQUIRE(smoothed.raw.size() == plain.raw.size());
    for (std::size_t i = 0; i < smoothed.raw.size(); ++i) {
        CHECK_NEAR(smoothed.raw[i], plain.raw[i], 1e-12);
    }
    // Выключенное сглаживание — это отсутствие фильтра: сигнал детекции
    // равен сигналу за вычетом фона (I_corr), а не исходному сигналу.
    // Порядок обработки: фон → I_corr → I_smooth → пики.
    REQUIRE(plain.smoothed.size() == plain.corrected.size());
    for (std::size_t i = 0; i < plain.smoothed.size(); ++i) {
        CHECK_NEAR(plain.smoothed[i], plain.corrected[i], 1e-12);
    }
    // Включённое сглаживание меняет сигнал детекции, но не фон.
    bool differs = false;
    for (std::size_t i = 0; i < smoothed.smoothed.size(); ++i) {
        if (std::fabs(smoothed.smoothed[i] - smoothed.corrected[i]) > 1e-9) differs = true;
    }
    CHECK(differs);
    // Вычитание фона — тоже независимая операция: сигнал за вычетом фона
    // считается одинаково в обоих случаях.
    REQUIRE(smoothed.corrected.size() == plain.corrected.size());
    for (std::size_t i = 0; i < smoothed.corrected.size(); ++i) {
        CHECK_NEAR(smoothed.corrected[i], plain.corrected[i], 1e-12);
    }
}

TEST(analysis_service_slice_keeps_points_in_sync) {
    const xrd::AnalysisService service;
    const xrd::Measurement measurement = service.import_measurement(exampleMeasurement());
    REQUIRE(measurement.ok());

    xrd::PreparationOptions options;
    options.use_mask_range = true;
    options.mask_from_deg = 25.0;
    options.mask_to_deg = 55.0;
    const xrd::PreparedProfile prepared =
        service.prepare_profile(measurement, options, xrd::ManualEdits());
    REQUIRE(prepared.ok());

    const xrd::FitInput input =
        prepared.make_fit_input("SrW N5", measurement.profile.source_path);
    std::size_t selected = 0;
    for (const char flag : prepared.mask) {
        if (flag != 0) ++selected;
    }
    const xrd::FitInput slice = xrd::sliceFitInput(input);
    CHECK_EQ(slice.n_points(), selected);
    CHECK_EQ(slice.source_index.size(), slice.n_points());
    // Каждая точка среза соответствует своей точке полной сетки.
    for (std::size_t j = 0; j < slice.source_index.size(); ++j) {
        const std::size_t index = slice.source_index[j];
        REQUIRE(index < input.x.size());
        CHECK_NEAR(slice.x[j], input.x[index], 1e-12);
        CHECK_NEAR(slice.y[j], input.y[index], 1e-12);
    }
}
