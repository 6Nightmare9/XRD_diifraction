/**
 * @file test_multiphase_ranking.cpp
 * @brief Проверки ранжирования кандидатов и последовательного добавления фаз.
 *
 * Проверка идёт на учебной смеси 70/30 (examples/data/demo_mix_70_30.xy и
 * examples/models/model_mix.json, коэффициенты рассеяния 100 и 46):
 *
 *   1. формула ранжирования не изменилась при переносе в core/src/ranking.cpp
 *      (числа совпадают с эталонным прогоном xrd-core rank);
 *   2. после первой фазы рекомендована вторая: указано изменение Rwp, новые
 *      и эксклюзивные совпадения и причина рекомендации;
 *   3. после добавления второй фазы массовые доли равны 70,28 % / 29,72 %,
 *      Rwp ≈ 3,617 %;
 *   4. повторное ранжирование оставшихся кандидатов работает и не меняет
 *      формулу: те же числа, что и у прямого вызова функции ранжирования.
 */

#include "test_main.hpp"

#include "test_paths.hpp"

#include "xrd/args.hpp"
#include "xrd/background.hpp"
#include "xrd/engine.hpp"
#include "xrd/json.hpp"
#include "xrd/profile.hpp"
#include "xrd/quantify.hpp"
#include "xrd/model_io.hpp"
#include "xrd/ranking.hpp"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

/// Путь к файлу данных из комплектного каталога testdata.
///
/// Поиск не зависит ни от дерева исходников сборочной машины, ни от текущего
/// рабочего каталога: каталог данных передаётся аргументом --testdata=
/// (CTest), переменной XRD_TESTDATA или ищется рядом с исполняемым файлом.
/// Если ресурса нет, xrdtest::testDataFile печатает ожидаемый путь и имя
/// теста, а вызывающий тест падает на REQUIRE.
std::string findDataFile(const std::string& relative) {
    // UTF-8, а не .string(): на Windows .string() вернул бы путь в
    // ANSI-кодовой странице, и кириллица в нём превратилась бы в «?».
    return xrdtest::testDataFile(relative).u8string();
}

/// Читает текстовый файл целиком.
///
/// Путь строится через xrd::existingPath: на Windows узкая строка
/// трактуется как ANSI, и путь с кириллицей или знаком «°» не открылся бы
/// (ACP=1252 не представим кириллицу). Существующий путь берётся в UTF-16.
std::string readFile(const std::string& path) {
    std::ifstream file(xrd::existingPath(path), std::ios::binary);
    if (!file.good()) return std::string();
    std::ostringstream buffer;
    buffer << file.rdbuf();
    return buffer.str();
}

/// Эталонные фазы из учебной модели (две фазы смеси 70/30).
std::vector<xrd::ReferencePhase> loadModel(const std::string& path) {
    std::vector<xrd::ReferencePhase> phases;
    const std::string text = readFile(path);
    if (text.empty()) return phases;
    std::string error;
    const xrd::Json root = xrd::Json::parse(text, &error);
    if (!root.isObject() || !root.has("phases")) return phases;
    // Разбор модели — общий код ядра: тот же, что у командной строки и окна.
    return xrd::parseReferencePhases(root);
}

/// Спектр излучения по умолчанию: Kα1 (как в xrd-core для .xy без анода).
std::vector<xrd::SpectrumComponent> makeSpectrum() {
    std::vector<xrd::SpectrumComponent> spectrum;
    xrd::SpectrumComponent primary;
    primary.wavelength_A = 1.5406;
    primary.intensity_ratio = 1.0;
    primary.role = "primary";
    spectrum.push_back(primary);
    return spectrum;
}

/// Состояние измерения: одно и то же для пробной и итоговой подгонки.
xrd::FitInput makeFitInput(const xrd::Profile& profile,
                           const std::vector<double>& background) {
    xrd::FitInput input;
    input.sample_id = "demo_mix_70_30";
    input.settings_revision = 1;
    input.x = profile.two_theta_deg;
    input.y = profile.intensity;
    input.background = background;
    input.has_sigma = profile.has_sigma && profile.sigma.size() == profile.intensity.size();
    if (input.has_sigma) input.sigma = profile.sigma;
    input.weights.assign(profile.intensity.size(), 1.0);
    input.spectrum = makeSpectrum();
    input.config = xrd::RefineConfig();
    input.intensity_source = xrd::IntensitySource::Raw;
    input.weights_scheme = "unit";
    return input;
}

/// Фаза по идентификатору.
const xrd::ReferencePhase* findPhase(const std::vector<xrd::ReferencePhase>& phases,
                                      const std::string& phase_id) {
    for (const xrd::ReferencePhase& phase : phases) {
        if (phase.phase_id == phase_id) return &phase;
    }
    return nullptr;
}

}  // namespace

// --- 1. Формула ранжирования не изменилась при переносе --------------------

TEST(multiphase_ranking_formula_survived_the_move) {
    const std::string profile_path =
        findDataFile("examples/data/demo_mix_70_30.xy");
    REQUIRE(!profile_path.empty());
    const xrd::ProfileRead read = xrd::readProfileFile(profile_path);
    REQUIRE(read.error.empty());

    // Фон — как в команде xrd-core rank (полином степени 8), сигнал для
    // пробной подгонки — за вычетом фона.
    xrd::BackgroundConfig background_config;
    const std::vector<double> background = xrd::computeBackground(
        read.profile.two_theta_deg, read.profile.intensity, std::vector<double>(),
        background_config, std::vector<xrd::BackgroundAnchor>());
    std::vector<double> corrected(read.profile.intensity.size(), 0.0);
    for (std::size_t i = 0; i < corrected.size(); ++i) {
        corrected[i] = read.profile.intensity[i] - background[i];
    }

    const std::vector<xrd::ReferencePhase> model =
        loadModel(findDataFile("examples/models/model_mix.json"));
    REQUIRE(model.size() == 2);
    const xrd::ReferencePhase* nacl = findPhase(model, "SYN-NACL");
    const xrd::ReferencePhase* qz = findPhase(model, "SYN-QZ");
    REQUIRE(nacl != nullptr);
    REQUIRE(qz != nullptr);

    const xrd::RefineConfig config;
    std::vector<std::vector<xrd::UnmatchedRef>> refs;
    std::vector<std::vector<xrd::UnmatchedObs>> obs;
    const std::vector<xrd::CandidateEvaluation> evaluations = xrd::rankCandidates(
        read.profile.two_theta_deg, corrected, {*nacl}, {*qz}, makeSpectrum(), config,
        nullptr, 1.0, 2, &refs, &obs);
    REQUIRE(evaluations.size() == 1);

    const xrd::CandidateEvaluation& evaluation = evaluations[0];
    CHECK_STR_EQ(evaluation.phase_id, "SYN-QZ");
    CHECK_STR_EQ(evaluation.decision, "recommended");
    // Эталонный прогон xrd-core rank на этой же смеси.
    CHECK_NEAR(evaluation.rwp_before, 0.19041913972471386, 1e-9);
    CHECK_NEAR(evaluation.rwp_after, 0.06776559240771829, 1e-9);
    CHECK_NEAR(evaluation.delta_rwp_percent_points, 12.265354731699556, 1e-9);
    CHECK_EQ(evaluation.n_matched, 3);
    CHECK_EQ(evaluation.n_exclusive, 3);
    CHECK_EQ(evaluation.n_newly_explained, 3);
    REQUIRE(refs.size() == 1);
    REQUIRE(refs[0].size() == 1);
    CHECK_EQ(refs[0][0].hkl.h, 3);
    CHECK_EQ(refs[0][0].hkl.k, 1);
    CHECK_EQ(refs[0][0].hkl.l, 1);
    CHECK_NEAR(refs[0][0].two_theta_deg, 56.37041019466132, 1e-9);

    // Перенесённая реализация даёт те же числа, что и публичная обёртка.
    std::vector<std::vector<xrd::UnmatchedRef>> refs_moved;
    std::vector<std::vector<xrd::UnmatchedObs>> obs_moved;
    const std::vector<xrd::CandidateEvaluation> moved = xrd::ranking::rankCandidates(
        read.profile.two_theta_deg, corrected, {*nacl}, {*qz}, makeSpectrum(), config,
        nullptr, 1.0, 2, &refs_moved, &obs_moved);
    REQUIRE(moved.size() == 1);
    CHECK_NEAR(moved[0].rwp_before, evaluation.rwp_before, 1e-12);
    CHECK_NEAR(moved[0].rwp_after, evaluation.rwp_after, 1e-12);
    CHECK_NEAR(moved[0].delta_rwp_percent_points, evaluation.delta_rwp_percent_points, 1e-12);
    CHECK_STR_EQ(moved[0].decision_reason, evaluation.decision_reason);
    REQUIRE(refs_moved.size() == 1);
    CHECK_EQ(refs_moved[0].size(), refs[0].size());
}

// --- 2. После первой фазы рекомендована вторая -----------------------------

TEST(multiphase_ranking_recommends_second_phase) {
    const std::string profile_path =
        findDataFile("examples/data/demo_mix_70_30.xy");
    REQUIRE(!profile_path.empty());
    const xrd::ProfileRead read = xrd::readProfileFile(profile_path);
    REQUIRE(read.error.empty());

    const std::vector<xrd::ReferencePhase> model =
        loadModel(findDataFile("examples/models/model_mix.json"));
    REQUIRE(model.size() == 2);
    const xrd::ReferencePhase* nacl = findPhase(model, "SYN-NACL");
    const xrd::ReferencePhase* qz = findPhase(model, "SYN-QZ");
    REQUIRE(nacl != nullptr);
    REQUIRE(qz != nullptr);

    xrd::BackgroundConfig background_config;
    const std::vector<double> background = xrd::computeBackground(
        read.profile.two_theta_deg, read.profile.intensity, std::vector<double>(),
        background_config, std::vector<xrd::BackgroundAnchor>());
    const xrd::FitInput input = makeFitInput(read.profile, background);

    // Активна первая фаза, второй — кандидат.
    const xrd::RankingSession session =
        xrd::ranking::rankWithFitInput(input, {*nacl}, {*qz});
    REQUIRE(session.suggestions.size() == 1);
    const xrd::PhaseSuggestion& suggestion = session.suggestions[0];
    CHECK_STR_EQ(suggestion.phase_id, "SYN-QZ");
    CHECK_STR_EQ(suggestion.decision, "recommended");
    // Фактическое изменение Rwp показано и оно выше порога.
    CHECK(suggestion.delta_rwp_percent_points > 1.0);
    // Сравнение с допуском: округление double по-разному считается на разных
    // платформах (Linux и Windows-Wine), а разность должна совпадать по смыслу.
    CHECK_NEAR(suggestion.delta_rwp_percent_points,
               suggestion.rwp_before * 100.0 - suggestion.rwp_after * 100.0, 1e-9);
    CHECK(suggestion.rwp_after < suggestion.rwp_before);
    // Новые и эксклюзивные совпадения — их и показывает предложение.
    CHECK(suggestion.n_newly_explained >= 1);
    CHECK(suggestion.n_exclusive >= 2);
    CHECK(suggestion.n_matched >= suggestion.n_exclusive);
    // Причина рекомендации — не пустая и называет улучшение.
    CHECK(!suggestion.decision_reason.empty());
    CHECK(suggestion.decision_reason.find("улучшение") != std::string::npos);
    // Сильные необъяснённые линии эталона доступны в предложении.
    CHECK(!suggestion.unmatched_ref.empty());
    CHECK(suggestion.unmatched_ref[0].two_theta_deg > 0.0);
}

// --- 3. После добавления второй фазы — доли 70,28 % / 29,72 % --------------

TEST(multiphase_ranking_second_phase_gives_expected_fractions) {
    const std::string profile_path =
        findDataFile("examples/data/demo_mix_70_30.xy");
    REQUIRE(!profile_path.empty());
    const xrd::ProfileRead read = xrd::readProfileFile(profile_path);
    REQUIRE(read.error.empty());

    const std::vector<xrd::ReferencePhase> model =
        loadModel(findDataFile("examples/models/model_mix.json"));
    REQUIRE(model.size() == 2);
    const xrd::ReferencePhase* nacl = findPhase(model, "SYN-NACL");
    const xrd::ReferencePhase* qz = findPhase(model, "SYN-QZ");
    REQUIRE(nacl != nullptr);
    REQUIRE(qz != nullptr);

    xrd::BackgroundConfig background_config;
    const std::vector<double> background = xrd::computeBackground(
        read.profile.two_theta_deg, read.profile.intensity, std::vector<double>(),
        background_config, std::vector<xrd::BackgroundAnchor>());
    const xrd::FitInput input = makeFitInput(read.profile, background);

    // Совместное уточнение двух фаз — то же состояние, что и пробная оценка.
    const xrd::ranking::SequentialResult result =
        xrd::ranking::refineActiveSet(input, {*nacl, *qz}, {});
    CHECK(result.has_fit);
    // Rwp итогового уточнения (в процентах).
    CHECK_NEAR(result.fit.metrics.Rwp * 100.0, 3.617015893276616, 1e-6);

    const xrd::Quantification quantification =
        xrd::quantifyPhases({*nacl, *qz}, result.fit.phases);
    REQUIRE(quantification.phases.size() == 2);
    double w_nacl = 0.0;
    double w_qz = 0.0;
    for (const xrd::PhaseQuantity& row : quantification.phases) {
        CHECK(row.has_w);
        if (row.phase_id == "SYN-NACL") w_nacl = row.w_percent;
        if (row.phase_id == "SYN-QZ") w_qz = row.w_percent;
    }
    CHECK_NEAR(w_nacl, 70.27977018771907, 1e-6);
    CHECK_NEAR(w_qz, 29.72022981228093, 1e-6);
    CHECK_NEAR(w_nacl + w_qz, 100.0, 1e-9);

    // Свойства активных фаз: ячейка, объём, определимость, вклад, доля.
    std::vector<xrd::PhaseMassFraction> masses;
    for (const xrd::PhaseQuantity& row : quantification.phases) {
        xrd::PhaseMassFraction mass;
        mass.phase_id = row.phase_id;
        mass.w_percent = row.w_percent;
        mass.has_w = row.has_w;
        mass.status = row.status;
        mass.reason = row.reason;
        masses.push_back(mass);
    }
    const xrd::ranking::SequentialResult with_properties =
        xrd::ranking::refineActiveSet(input, {*nacl, *qz}, {}, masses);
    REQUIRE(with_properties.properties.size() == 2);
    for (const xrd::PhaseProperties& properties : with_properties.properties) {
        CHECK(properties.cell_volume_A3 > 0.0);
        CHECK(properties.quantifiable >= 0.0);
        CHECK(properties.quantifiable <= 1.0);
        CHECK(properties.has_contribution);
        CHECK(properties.contribution_percent > 0.0);
        CHECK(properties.has_mass);
    }
}

// --- 4. Повторное ранжирование остальных кандидатов ------------------------

TEST(multiphase_ranking_reranks_remaining_candidates) {
    const std::string profile_path =
        findDataFile("examples/data/demo_mix_70_30.xy");
    REQUIRE(!profile_path.empty());
    const xrd::ProfileRead read = xrd::readProfileFile(profile_path);
    REQUIRE(read.error.empty());

    const std::vector<xrd::ReferencePhase> model =
        loadModel(findDataFile("examples/models/model_mix.json"));
    REQUIRE(model.size() == 2);
    const xrd::ReferencePhase* nacl = findPhase(model, "SYN-NACL");
    const xrd::ReferencePhase* qz = findPhase(model, "SYN-QZ");
    REQUIRE(nacl != nullptr);
    REQUIRE(qz != nullptr);

    xrd::BackgroundConfig background_config;
    const std::vector<double> background = xrd::computeBackground(
        read.profile.two_theta_deg, read.profile.intensity, std::vector<double>(),
        background_config, std::vector<xrd::BackgroundAnchor>());
    const xrd::FitInput input = makeFitInput(read.profile, background);

    // После добавления второй фазы активный набор — обе фазы, а оставшиеся
    // кандидаты оцениваются заново.
    const xrd::ranking::SequentialResult result = xrd::ranking::refineActiveSet(
        input, {*nacl, *qz}, {*nacl, *qz});
    CHECK(result.has_fit);
    REQUIRE(result.session.suggestions.size() == 2);
    for (const xrd::PhaseSuggestion& suggestion : result.session.suggestions) {
        // Обе фазы уже в активном наборе — повторная оценка не проводится,
        // но причина объяснена.
        CHECK_STR_EQ(suggestion.decision, "active");
        CHECK(!suggestion.decision_reason.empty());
    }
    // Rwp активного набора после уточнения совпадает с Rwp итоговой подгонки.
    CHECK_NEAR(result.session.rwp_active, result.fit.metrics.Rwp, 1e-12);

    // Повторная оценка не меняет формулу: прямой вызов функции ранжирования
    // даёт те же числа, что и последовательное уточнение.
    const xrd::RankingSession direct =
        xrd::ranking::rankWithFitInput(input, {*nacl, *qz}, {*nacl, *qz});
    REQUIRE(direct.suggestions.size() == result.session.suggestions.size());
    for (std::size_t i = 0; i < direct.suggestions.size(); ++i) {
        CHECK_STR_EQ(direct.suggestions[i].phase_id,
                     result.session.suggestions[i].phase_id);
        CHECK_STR_EQ(direct.suggestions[i].decision_reason,
                     result.session.suggestions[i].decision_reason);
        CHECK_NEAR(direct.suggestions[i].rwp_before,
                   result.session.suggestions[i].rwp_before, 1e-12);
    }

    // Кандидат, который ухудшает подгонку, отклоняется — с причиной.
    xrd::ReferencePhase stranger = *nacl;
    stranger.phase_id = "SYN-STRANGER";
    stranger.name = "посторонний эталон";
    stranger.cell.a = 7.10;
    stranger.cell.b = 7.10;
    stranger.cell.c = 7.10;
    const xrd::RankingSession rejected =
        xrd::ranking::rankWithFitInput(input, {*nacl, *qz}, {stranger});
    REQUIRE(rejected.suggestions.size() == 1);
    const xrd::PhaseSuggestion& suggestion = rejected.suggestions[0];
    CHECK_STR_EQ(suggestion.phase_id, "SYN-STRANGER");
    CHECK(suggestion.decision == "rejected" || suggestion.decision == "ambiguous");
    CHECK(!suggestion.decision_reason.empty());
}
