/**
 * @file test_model_io.cpp
 * @brief Проверки единого чтения JSON-модели эталонных фаз.
 *
 * Проверяется контракт поля «rir» (коэффициент рассеяния I/Ic): основной
 * формат с объектом, простой числовой формат, формат «значение недоступно»
 * и неверно записанное поле — с конкретной причиной вместо молчаливого
 * нулевого коэффициента, из-за которого нормировка массовых долей давала
 * нечисловой результат.
 */

#include "test_main.hpp"

#include "xrd/model_io.hpp"
#include "xrd/quantify.hpp"

#include <cmath>
#include <string>

namespace {

/// Двухфазная модель; в поле «rir» подставляется готовый фрагмент JSON.
std::string modelJson(const std::string& rirNacl, const std::string& rirQz) {
    return std::string("{\"phases\": [") +
           "{\"phase_id\": \"SYN-NACL\", \"name\": \"nacl\", \"source\": \"model.json\","
           " \"system\": \"cubic\","
           " \"cell\": {\"a\": 5.64, \"b\": 5.64, \"c\": 5.64,"
           " \"alpha\": 90.0, \"beta\": 90.0, \"gamma\": 90.0},"
           " \"hkl\": [[1,1,1],[2,0,0],[2,2,0]],"
           " \"reference_intensities\": [100, 55, 32],"
           " \"rir\": " + rirNacl + "},"
           "{\"phase_id\": \"SYN-QZ\", \"name\": \"qz\", \"source\": \"model.json\","
           " \"system\": \"cubic\", \"cell\": {\"a\": 5.409},"
           " \"hkl\": [[1,1,1],[2,2,0]],"
           " \"reference_intensities\": [100, 48],"
           " \"rir\": " + rirQz + "}"
           "]}";
}

/// Разбирает модель и возвращает список фаз.
std::vector<xrd::ReferencePhase> parseModel(const std::string& text) {
    std::string error;
    const xrd::Json root = xrd::Json::parse(text, &error);
    if (!error.empty()) return {};
    return xrd::parseReferencePhases(root);
}

}  // namespace

TEST(model_io_rir_object_value_and_source) {
    const xrd::Json node = xrd::Json::parse(
        "{\"value\": 100, \"source\": \"SYNTHETIC-TEACHING\"}");
    const xrd::RirValue value = xrd::readRirValue(node);
    CHECK(!value.malformed);
    CHECK(value.available);
    CHECK_NEAR(value.value, 100.0, 1e-12);
    CHECK_STR_EQ(value.source, "SYNTHETIC-TEACHING");
    CHECK(value.problem.empty());
}

TEST(model_io_rir_plain_number) {
    const xrd::Json node = xrd::Json::parse("46");
    const xrd::RirValue value = xrd::readRirValue(node);
    CHECK(!value.malformed);
    CHECK(value.available);
    CHECK_NEAR(value.value, 46.0, 1e-12);
}

TEST(model_io_rir_absent_is_not_a_problem) {
    // Поля нет — коэффициент неизвестен, но файл корректен.
    const xrd::Json node = xrd::Json::parse("null");
    const xrd::RirValue value = xrd::readRirValue(node);
    CHECK(!value.malformed);
    CHECK(!value.available);
    CHECK(value.problem.empty());
}

TEST(model_io_rir_null_value_keeps_reason) {
    // Формат «значение недоступно»: конкретная причина переносится из модели.
    const xrd::Json node = xrd::Json::parse(
        "{\"value\": null, \"source\": null, \"reason\": \"нет данных POW COD\"}");
    const xrd::RirValue value = xrd::readRirValue(node);
    CHECK(!value.malformed);
    CHECK(!value.available);
    CHECK_STR_EQ(value.reason, "нет данных POW COD");
}

TEST(model_io_rir_nested_object_is_malformed) {
    // Ошибка, найденная на реальном файле: объект записан внутри объекта.
    const xrd::Json node = xrd::Json::parse(
        "{\"value\": {\"value\": 100, \"source\": \"SYNTHETIC-TEACHING\"},"
        " \"source\": \"SYNTHETIC-TEACHING\"}");
    const xrd::RirValue value = xrd::readRirValue(node);
    CHECK(value.malformed);
    CHECK(!value.available);
    CHECK(value.problem.find("rir.value") != std::string::npos);
    CHECK(value.problem.find("объект") != std::string::npos);
}

TEST(model_io_rir_wrong_type_is_malformed) {
    const xrd::Json node = xrd::Json::parse("\"100\"");
    const xrd::RirValue value = xrd::readRirValue(node);
    CHECK(value.malformed);
    CHECK(value.problem.find("строка") != std::string::npos);
}

TEST(model_io_parses_phase_fields) {
    const std::vector<xrd::ReferencePhase> phases = parseModel(
        modelJson("{\"value\": 100, \"source\": \"SYNTHETIC-TEACHING\"}",
                  "{\"value\": 46, \"source\": \"SYNTHETIC-TEACHING\"}"));
    REQUIRE(phases.size() == 2);
    CHECK_STR_EQ(phases[0].phase_id, "SYN-NACL");
    CHECK_STR_EQ(phases[0].name, "nacl");
    CHECK_STR_EQ(phases[0].source, "model.json");
    CHECK_NEAR(phases[0].cell.a, 5.64, 1e-12);
    CHECK_NEAR(phases[0].cell.b, 5.64, 1e-12);
    CHECK_NEAR(phases[0].cell.c, 5.64, 1e-12);
    CHECK_NEAR(phases[0].cell.alpha, 90.0, 1e-12);
    REQUIRE(phases[0].hkl.size() == 3);
    CHECK_EQ(phases[0].hkl[0].h, 1);
    CHECK_EQ(phases[0].hkl[1].k, 0);
    CHECK_EQ(phases[0].hkl[2].l, 0);
    REQUIRE(phases[0].reference_intensities.size() == 3);
    CHECK_NEAR(phases[0].reference_intensities[1], 55.0, 1e-12);
    CHECK(phases[0].has_rir);
    CHECK_NEAR(phases[0].rir, 100.0, 1e-12);
    CHECK_STR_EQ(phases[0].rir_source, "SYNTHETIC-TEACHING");
    // вторая фаза: параметр «a» задан один — b и c наследуют его
    REQUIRE(phases.size() == 2);
    CHECK_NEAR(phases[1].cell.a, 5.409, 1e-12);
    CHECK_NEAR(phases[1].cell.b, 5.409, 1e-12);
    CHECK_NEAR(phases[1].cell.c, 5.409, 1e-12);
    CHECK(phases[1].has_rir);
    CHECK_NEAR(phases[1].rir, 46.0, 1e-12);
}

TEST(model_io_reports_malformed_rir_with_phase_id) {
    std::string error;
    const xrd::Json root = xrd::Json::parse(modelJson(
        "{\"value\": {\"value\": 100, \"source\": \"SYNTHETIC-TEACHING\"},"
        " \"source\": \"SYNTHETIC-TEACHING\"}",
        "{\"value\": 46}"));
    REQUIRE(error.empty());
    std::vector<xrd::PhaseRirProblem> problems;
    const std::vector<xrd::ReferencePhase> phases =
        xrd::parseReferencePhases(root, &problems);
    // фаза читается, но без коэффициента рассеяния
    REQUIRE(phases.size() == 2);
    CHECK(!phases[0].has_rir);
    CHECK_NEAR(phases[0].rir, 0.0, 1e-12);
    CHECK(!phases[0].rir_reason.empty());
    REQUIRE(problems.size() == 1);
    CHECK_STR_EQ(problems[0].phase_id, "SYN-NACL");
    CHECK(problems[0].reason.find("rir.value") != std::string::npos);
    // вторая фаза корректна — её проблем в списке нет
    CHECK(phases[1].has_rir);
    CHECK_NEAR(phases[1].rir, 46.0, 1e-12);
}

TEST(quantify_reports_specific_reason_for_malformed_rir) {
    const std::vector<xrd::ReferencePhase> phases = parseModel(modelJson(
        "{\"value\": {\"value\": 100, \"source\": \"SYNTHETIC-TEACHING\"},"
        " \"source\": \"SYNTHETIC-TEACHING\"}",
        "{\"value\": 46}"));
    REQUIRE(phases.size() == 2);
    std::vector<xrd::PhaseFit> fits;
    xrd::PhaseFit first;
    first.phase_id = "SYN-NACL";
    first.scale_factor = 1.0;
    first.has_scale_factor = true;
    fits.push_back(first);
    xrd::PhaseFit second;
    second.phase_id = "SYN-QZ";
    second.scale_factor = 0.46;
    second.has_scale_factor = true;
    fits.push_back(second);
    const xrd::Quantification quant = xrd::quantifyPhases(phases, fits);
    REQUIRE(quant.phases.size() == 2);
    // у первой фазы коэффициент не читается — причина конкретная
    CHECK(!quant.phases[0].has_w);
    CHECK_STR_EQ(quant.phases[0].status, "unavailable");
    CHECK(quant.phases[0].reason.find("rir.value") != std::string::npos);
    // у второй фазы доля в образце не определяется: коэффициент рассеяния
    // есть не у всех фаз (требование ТЗ, этап 6). Показана только доля
    // среди фаз с известным коэффициентом.
    CHECK(!quant.phases[1].has_w);
    CHECK(quant.phases[1].has_w_known_only);
    CHECK_NEAR(quant.phases[1].w_percent_known_only, 100.0, 1e-9);
    CHECK(std::isfinite(quant.denominator));
    CHECK(!quant.complete);
}

TEST(quantify_ignores_non_positive_rir) {
    // Неположительный коэффициент равносилен его отсутствию: он не должен
    // попадать в знаменатель нормировки (иначе он делит на ноль).
    std::vector<xrd::ReferencePhase> phases;
    xrd::ReferencePhase phase;
    phase.phase_id = "SYN-NACL";
    phase.rir = 0.0;
    phase.has_rir = false;
    phases.push_back(phase);
    std::vector<xrd::PhaseFit> fits;
    xrd::PhaseFit fit;
    fit.phase_id = "SYN-NACL";
    fit.scale_factor = 1.0;
    fit.has_scale_factor = true;
    fits.push_back(fit);
    const xrd::Quantification quant = xrd::quantifyPhases(phases, fits);
    REQUIRE(quant.phases.size() == 1);
    CHECK(!quant.phases[0].has_w);
    CHECK_STR_EQ(quant.phases[0].status, "unavailable");
    CHECK(std::isfinite(quant.denominator));
    CHECK_NEAR(quant.denominator, 0.0, 1e-12);
}
