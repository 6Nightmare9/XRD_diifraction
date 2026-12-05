/**
 * @file test_analysis_service.cpp
 * @brief Проверка публичного прикладного API ядра (xrd::AnalysisService).
 *
 * Тест работает через единственный публичный заголовок ядра —
 * "xrd/analysis_service.hpp". Внутренние заголовки (xrd/profile.hpp,
 * xrd/engine.hpp, xrd/peaks.hpp) тесту не нужны: всё, что проверяется,
 * доступно через прикладные типы. "test_main.hpp" — это тест-раннер проекта,
 * а не заголовок ядра.
 *
 * Данные для проверки — реальное измерение из legacy_mdi/examples/.
 */

#include "test_main.hpp"
#include "test_paths.hpp"

#include "xrd/analysis_service.hpp"

#include <cstddef>
#include <filesystem>
#include <string>

namespace {

/// Демонстрационное измерение: синтетический .mdi образца SrW N5.
///
/// Файл берётся из комплектного каталога testdata (xrdtest::testDataFile),
/// а не из дерева исходников сборочной машины: бинарник тестов переносят
/// в другой каталог и запускают из распакованного архива.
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

}  // namespace

TEST(analysis_service_imports_measurement_file) {
    const xrd::AnalysisService service;
    const xrd::Measurement measurement =
        service.import_measurement(exampleMeasurement());

    REQUIRE(measurement.ok());
    CHECK_EQ(measurement.size(), static_cast<std::size_t>(4501));
    CHECK_EQ(measurement.profile.intensity.size(), measurement.profile.two_theta_deg.size());
    CHECK(!measurement.profile.spectrum.empty());
    CHECK_NEAR(measurement.profile.spectrum.front().wavelength_A, 1.54184, 1e-9);
    CHECK_NEAR(measurement.profile.two_theta_deg.front(), 5.0, 1e-9);
    CHECK_NEAR(measurement.profile.two_theta_deg.back(), 95.0, 1e-9);
}

TEST(analysis_service_reports_unreadable_file) {
    const xrd::AnalysisService service;
    const xrd::Measurement measurement =
        // Путь внутри каталога данных, которого в комплекте нет.
        service.import_measurement(
            xrdtest::testDataRoot() / "legacy_mdi" / "examples" / "нет-такого-файла.mdi");

    CHECK(!measurement.ok());
    CHECK(!measurement.error.empty());
    CHECK_EQ(measurement.size(), static_cast<std::size_t>(0));
}

TEST(analysis_service_prepares_profile_and_fit_input) {
    const xrd::AnalysisService service;
    const xrd::Measurement measurement =
        service.import_measurement(exampleMeasurement());
    REQUIRE(measurement.ok());

    xrd::PreparationOptions options;
    const xrd::ManualEdits edits;
    const xrd::PreparedProfile prepared =
        service.prepare_profile(measurement, options, edits);

    REQUIRE(prepared.ok());
    CHECK_EQ(prepared.size(), static_cast<std::size_t>(4501));
    CHECK_EQ(prepared.background.size(), prepared.raw.size());
    CHECK_EQ(prepared.corrected.size(), prepared.raw.size());
    CHECK(!prepared.peaks.empty());
    CHECK_EQ(prepared.mask.size(), prepared.raw.size());

    const xrd::FitInput input =
        prepared.make_fit_input("SrW N5", measurement.profile.source_path);
    std::string reason;
    CHECK(input.check(reason));
    CHECK_EQ(input.n_points(), static_cast<std::size_t>(4501));
    CHECK_EQ(input.n_selected(), static_cast<std::size_t>(4501));
    CHECK(!input.spectrum.empty());
    CHECK_STR_EQ(input.weights_scheme, "unit");
}

TEST(analysis_service_refines_through_public_api) {
    const xrd::AnalysisService service;
    const xrd::Measurement measurement =
        service.import_measurement(exampleMeasurement());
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
    std::string reason;
    REQUIRE(input.check(reason));
    CHECK(input.n_selected() < input.n_points());

    xrd::RefinementOptions refine_options;
    refine_options.config.max_iterations = 20;
    refine_options.config.inner_iterations = 4;
    const std::vector<xrd::PhaseModel> phases = {simplePhase()};

    const xrd::RefinementResult result = service.refine(input, phases, refine_options);
    REQUIRE(result.ok());
    CHECK(result.refinement.n_observations > 0);
    CHECK(result.has_quantification);
    CHECK_EQ(result.refinement.phases.size(), static_cast<std::size_t>(1));

    // Пробная оценка кандидата идёт по тому же входу и по той же подгонке:
    // Rwp кандидата измеряется в той же шкале, что и Rwp уточнения.
    xrd::RankingOptions ranking;
    const xrd::RankingResult ranking_result =
        service.rank_candidates(input, phases, phases, refine_options, ranking);
    REQUIRE(ranking_result.ok());
    CHECK_EQ(ranking_result.candidates.size(), static_cast<std::size_t>(1));
    CHECK_NEAR(ranking_result.rwp_before, result.refinement.metrics.Rwp, 1e-9);
}

TEST(analysis_service_theory_uses_core_module) {
    // Теория считается ядром: сервис возвращает тот же результат, что и
    // прямой вызов xrd::calculateTheory (второй копии формул нет).
    const xrd::AnalysisService service;
    xrd::TheoryRequest request;
    request.formula = "SrWO4";
    request.space_group = "88";
    request.cell_a = 5.42;
    request.cell_c = 11.75;
    request.two_theta_min_deg = 10.0;
    request.two_theta_max_deg = 60.0;
    request.step_deg = 0.01;

    const xrd::TheoryResult theory = service.calculate_theory(request);
    const xrd::TheoryResult direct = xrd::calculateTheory(request);
    CHECK_EQ(theory.ok, direct.ok);
    CHECK_EQ(theory.reflections.size(), direct.reflections.size());
    if (theory.ok) {
        CHECK(!theory.reflections.empty());
        CHECK(theory.space_group_number == 88);
    } else {
        CHECK(!theory.error.empty());
    }
}
