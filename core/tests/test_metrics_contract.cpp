/**
 * @file test_metrics_contract.cpp
 * @brief Контрактные проверки метрик: единые определения, численный эталон,
 *        контроль угловых сеток и влияние схемы весов на результат подгонки.
 *
 * Численный эталон (задание этапа 3):
 *     Iнабл = [10, 20, 30], Iрасч = [8, 16, 30], σ = [1, 2, 1], P = 1
 *     ΔI = [2, 4, 0]
 *     SSE = ΣΔI² = 20
 *     w = 1/σ² = [1, 1/4, 1]
 *     χ² = ΣwΔI² = 4 + 4 + 0 = 8
 *     χ²red = χ²/(N − P) = 8/2 = 4
 *     Σw·Iнабл² = 100 + 100 + 900 = 1100
 *     Rexp = √((N − P)/Σw·Iнабл²) = √(2/1100) ≈ 0,04264
 *     Rwp = √(ΣwΔI² / Σw·Iнабл²) = √(8/1100)
 *     GOF = Rwp/Rexp = 2
 */

#include "test_main.hpp"

#include "xrd/engine.hpp"
#include "xrd/metrics.hpp"

#include <cmath>
#include <string>
#include <vector>

namespace {

/// Наблюдаемый профиль численного эталона.
const std::vector<double> kObserved = {10.0, 20.0, 30.0};
/// Расчётный профиль численного эталона.
const std::vector<double> kCalculated = {8.0, 16.0, 30.0};
/// Неопределённости численного эталона.
const std::vector<double> kSigma = {1.0, 2.0, 1.0};
/// Одинаковые угловые сетки численного эталона.
const std::vector<double> kGrid = {10.0, 20.0, 30.0};

/// Модельная кубическая фаза с единственным отражением (для Pawley).
xrd::ReferencePhase makeSingleReflectionPhase() {
  xrd::ReferencePhase phase;
  phase.phase_id = "SYN-ONE";
  phase.name = phase.phase_id;
  phase.system = xrd::CrystalSystem::Cubic;
  phase.cell.a = 5.64;
  phase.cell.b = 5.64;
  phase.cell.c = 5.64;
  xrd::Hkl hkl;
  hkl.h = 1;
  hkl.k = 1;
  hkl.l = 1;
  phase.hkl.push_back(hkl);
  phase.reference_intensities.push_back(100.0);
  return phase;
}

/// Профиль: фон, одна линия и «плечо», которого нет в модели (оно делает
/// минимум не вырожденным, поэтому веса влияют на ответ).
struct Model {
  std::vector<double> x, y, background;
};

Model buildSinglePeakProfile(double bump_two_theta) {
  Model model;
  for (int i = 0; i <= 1500; ++i) {
    const double angle = 10.0 + 0.02 * i;
    model.x.push_back(angle);
    model.background.push_back(20.0);
  }
  model.y = model.background;
  const xrd::ReferencePhase phase = makeSingleReflectionPhase();
  const double d = xrd::dSpacing(phase.system, phase.cell, phase.hkl.front());
  double two_theta = 0.0;
  xrd::twoThetaBragg(d, 1.5406, two_theta);
  for (std::size_t i = 0; i < model.x.size(); ++i) {
    model.y[i] += 120.0 * xrd::pseudoVoigt(model.x[i], two_theta, 0.15, 0.5);
  }
  for (std::size_t i = 0; i < model.x.size(); ++i) {
    model.y[i] += 30.0 * xrd::pseudoVoigt(model.x[i], bump_two_theta, 0.20, 0.5);
  }
  return model;
}

/// Конфигурация уточнения, в которой единственный свободный параметр —
/// площадь группы Pawley (фон, ширина и ячейка зафиксированы).
xrd::RefineConfig pawleyConfig() {
  xrd::RefineConfig cfg;
  cfg.method = "pawley";
  cfg.background_mode = "model";
  cfg.refine_background = false;
  cfg.refine_fwhm = false;
  cfg.refine_cell = false;
  cfg.refine_zero_shift = false;
  cfg.fwhm_deg = 0.15;
  cfg.mixing = 0.5;
  cfg.max_iterations = 200;
  return cfg;
}

/// Площадь группы Pawley, полученная уточнением.
double fittedArea(const xrd::RefineResult& result) {
  if (result.reflections.empty()) return 0.0;
  return result.reflections.front().intensity;
}

}  // namespace

TEST(metrics_contract_reference_values) {
  // Численный эталон этапа 3: одинаковые угловые сетки, σ известны.
  const xrd::QualityMetrics m =
      xrd::computeMetrics(kObserved, kCalculated, {}, &kSigma, 1);
  CHECK_NEAR(m.SSE, 20.0, 1e-12);
  CHECK_NEAR(m.weighted_SSE, 8.0, 1e-12);
  CHECK_NEAR(m.RMSE, std::sqrt(20.0 / 3.0), 1e-12);
  CHECK(m.has_chi2);
  CHECK_NEAR(m.chi2, 8.0, 1e-12);
  CHECK(m.has_chi2_red);
  CHECK_NEAR(m.chi2_red, 4.0, 1e-12);
  CHECK(m.has_Rexp);
  CHECK_NEAR(m.Rexp, std::sqrt(2.0 / 1100.0), 1e-12);
  CHECK(m.has_GOF);
  CHECK_NEAR(m.GOF, 2.0, 1e-12);
  CHECK_NEAR(m.Rwp, std::sqrt(8.0 / 1100.0), 1e-12);
  CHECK_NEAR(m.Rp, 6.0 / 60.0, 1e-12);
  CHECK_EQ(m.n_observations, 3);
  CHECK_EQ(m.n_independent_parameters, 1);
  CHECK_EQ(m.n_degrees_of_freedom, 2);
  CHECK_STR_EQ(m.weights_scheme, xrd::kWeightsFromSigma);
  // Rexp ≈ 0,04264.
  CHECK_NEAR(m.Rexp, 0.04264, 1e-5);
}

TEST(metrics_contract_perfect_fit) {
  // Идеальное совпадение: невязки нулевые, Rexp и GOF остаются определёнными.
  const xrd::QualityMetrics m =
      xrd::computeMetrics(kObserved, kObserved, {}, &kSigma, 1);
  CHECK_NEAR(m.SSE, 0.0, 1e-12);
  CHECK_NEAR(m.weighted_SSE, 0.0, 1e-12);
  CHECK_NEAR(m.RMSE, 0.0, 1e-12);
  CHECK_NEAR(m.Rp, 0.0, 1e-12);
  CHECK_NEAR(m.Rwp, 0.0, 1e-12);
  CHECK(m.has_chi2);
  CHECK_NEAR(m.chi2, 0.0, 1e-12);
  CHECK(m.has_chi2_red);
  CHECK_NEAR(m.chi2_red, 0.0, 1e-12);
  CHECK(m.has_Rexp);
  CHECK_NEAR(m.Rexp, std::sqrt(2.0 / 1100.0), 1e-12);
  CHECK(m.has_GOF);
  CHECK_NEAR(m.GOF, 0.0, 1e-12);
}

TEST(metrics_contract_degrees_of_freedom_not_positive) {
  // N = P: число степеней свободы не положительно, приведённые величины
  // недоступны, но причина указана.
  const xrd::QualityMetrics m =
      xrd::computeMetrics(kObserved, kCalculated, {}, &kSigma, 3);
  CHECK_EQ(m.n_degrees_of_freedom, 0);
  CHECK(!m.has_chi2_red);
  CHECK(!m.chi2_red_reason.empty());
  CHECK(!m.has_Rexp);
  CHECK(!m.Rexp_reason.empty());
  CHECK(!m.has_GOF);
  CHECK(!m.GOF_reason.empty());
  // χ² — сумма, она определена и при N = P.
  CHECK(m.has_chi2);
  CHECK_NEAR(m.chi2, 8.0, 1e-12);
  CHECK_NEAR(m.SSE, 20.0, 1e-12);
}

TEST(metrics_contract_without_sigma_uses_unit_weights) {
  // Без σ модель неопределённостей не подтверждена: статистические
  // величины недоступны с конкретной причиной, остальные считаются.
  const xrd::QualityMetrics m = xrd::computeMetrics(kObserved, kCalculated, {}, nullptr, 1);
  CHECK_STR_EQ(m.weights_scheme, xrd::kWeightsUnit);
  CHECK(!m.weights_scheme_label.empty());
  CHECK_NEAR(m.SSE, 20.0, 1e-12);
  CHECK_NEAR(m.weighted_SSE, 20.0, 1e-12);
  CHECK_NEAR(m.RMSE, std::sqrt(20.0 / 3.0), 1e-12);
  CHECK_NEAR(m.Rp, 6.0 / 60.0, 1e-12);
  CHECK(m.Rwp > 0.0);
  CHECK(!m.has_chi2);
  CHECK(!m.chi2_reason.empty());
  CHECK(!m.has_chi2_red);
  CHECK(!m.has_Rexp);
  CHECK(!m.Rexp_reason.empty());
  CHECK(!m.has_GOF);
  CHECK(!m.GOF_reason.empty());
}

TEST(metrics_contract_sigma_must_be_positive) {
  // Неположительная неопределённость не является моделью неопределённостей.
  const std::vector<double> broken = {1.0, 0.0, 1.0};
  const xrd::QualityMetrics m =
      xrd::computeMetrics(kObserved, kCalculated, {}, &broken, 1);
  CHECK(!m.has_chi2);
  CHECK(!m.chi2_reason.empty());
  CHECK(!m.has_Rexp);
  CHECK(!m.has_GOF);
  CHECK_NEAR(m.SSE, 20.0, 1e-12);
}

TEST(metrics_contract_angle_grids_must_match) {
  // Совпадения числа строк недостаточно: расчётная сетка сдвинута на 10°.
  std::vector<double> shifted = kGrid;
  for (double& angle : shifted) angle += 10.0;
  const xrd::AngleGridCheck check = xrd::checkAngleGrids(kGrid, shifted, {}, 1e-6);
  CHECK(!check.ok);
  CHECK_EQ(check.index, 0);
  CHECK_NEAR(check.observed_deg, 10.0, 1e-12);
  CHECK_NEAR(check.calculated_deg, 20.0, 1e-12);
  CHECK_NEAR(check.difference_deg, 10.0, 1e-12);
  CHECK(!check.error.empty());
  // В сообщении есть индекс и углы расходящейся точки.
  CHECK(check.error.find("точка 0") != std::string::npos);
  CHECK(check.error.find("10.000000") != std::string::npos);
  CHECK(check.error.find("20.000000") != std::string::npos);
  // Совпадающие сетки ошибок не дают.
  const xrd::AngleGridCheck same = xrd::checkAngleGrids(kGrid, kGrid, kGrid, 1e-6);
  CHECK(same.ok);
  CHECK(same.error.empty());
  // Расхождение сетки файла σ также обнаруживается.
  const xrd::AngleGridCheck sigma_check = xrd::checkAngleGrids(kGrid, kGrid, shifted, 1e-6);
  CHECK(!sigma_check.ok);
  CHECK_EQ(sigma_check.index, 0);
  CHECK_STR_EQ(sigma_check.source, "sigma");
}

TEST(metrics_contract_engine_and_command_share_definitions) {
  // Метрики уточнения и метрики команды metrics считаются одной функцией.
  const xrd::ReferencePhase phase = makeSingleReflectionPhase();
  const Model model = buildSinglePeakProfile(26.5);
  const xrd::RefineConfig cfg = pawleyConfig();
  const std::vector<xrd::SpectrumComponent> spectrum = [] {
    std::vector<xrd::SpectrumComponent> components;
    xrd::SpectrumComponent primary;
    primary.wavelength_A = 1.5406;
    primary.intensity_ratio = 1.0;
    primary.role = "primary";
    components.push_back(primary);
    return components;
  }();

  const xrd::RefineResult unit =
      xrd::refinePattern(model.x, model.y, {phase}, spectrum, cfg, nullptr,
                         &model.background);
  xrd::MetricsInput input;
  input.observed = &unit.observed;
  input.calculated = &unit.calculated;
  input.n_independent_parameters = unit.n_independent_parameters;
  input.weights_scheme = xrd::kWeightsUnit;
  const xrd::QualityMetrics same = xrd::computeMetricsCore(input);
  CHECK_NEAR(same.Rwp, unit.metrics.Rwp, 1e-12);
  CHECK_NEAR(same.Rp, unit.metrics.Rp, 1e-12);
  CHECK_NEAR(same.SSE, unit.metrics.SSE, 1e-6);
  CHECK_NEAR(same.RMSE, unit.metrics.RMSE, 1e-9);
  CHECK(!same.has_chi2);
  CHECK(!unit.metrics.has_chi2);

  // С σ: веса уточнения 1/σ² — те же, что и в общей реализации.
  std::vector<double> sigma(model.x.size(), 1.0);
  const xrd::RefineResult weighted =
      xrd::refinePattern(model.x, model.y, {phase}, spectrum, cfg, &sigma,
                         &model.background);
  xrd::MetricsInput sigma_input;
  sigma_input.observed = &weighted.observed;
  sigma_input.calculated = &weighted.calculated;
  sigma_input.sigma = &sigma;
  sigma_input.n_independent_parameters = weighted.n_independent_parameters;
  const xrd::QualityMetrics expected = xrd::computeMetricsCore(sigma_input);
  CHECK_NEAR(expected.Rwp, weighted.metrics.Rwp, 1e-9);
  CHECK_NEAR(expected.chi2, weighted.metrics.chi2, 1e-6);
  CHECK_NEAR(expected.Rexp, weighted.metrics.Rexp, 1e-9);
  CHECK_NEAR(expected.GOF, weighted.metrics.GOF, 1e-9);
  CHECK_STR_EQ(weighted.metrics.weights_scheme, xrd::kWeightsFromSigma);
}

TEST(metrics_contract_weights_change_the_fit) {
  // Неоднородные σ меняют веса уточнения, а значит и сам результат
  // подгонки. Проверяем аналитически: при фиксированной модели свободен
  // только параметр площади, поэтому оптимум — взвешенный МНК.
  const xrd::ReferencePhase phase = makeSingleReflectionPhase();
  const Model model = buildSinglePeakProfile(26.5);
  const xrd::RefineConfig cfg = pawleyConfig();
  const std::vector<xrd::SpectrumComponent> spectrum = [] {
    std::vector<xrd::SpectrumComponent> components;
    xrd::SpectrumComponent primary;
    primary.wavelength_A = 1.5406;
    primary.intensity_ratio = 1.0;
    primary.role = "primary";
    components.push_back(primary);
    return components;
  }();

  // σ = 1 везде: равномерные веса.
  std::vector<double> sigma_uniform(model.x.size(), 1.0);
  // σ = 0,05 в вершине «плеча»: вес этой точки в 400 раз больше.
  std::vector<double> sigma_peak = sigma_uniform;
  const std::size_t bump_index = 825;  // 2θ = 26,50°
  sigma_peak[bump_index] = 0.05;

  const xrd::RefineResult uniform =
      xrd::refinePattern(model.x, model.y, {phase}, spectrum, cfg, &sigma_uniform,
                         &model.background);
  const xrd::RefineResult heavy =
      xrd::refinePattern(model.x, model.y, {phase}, spectrum, cfg, &sigma_peak,
                         &model.background);

  // Взвешенный МНК по площади (профиль модели извлекается из результата).
  auto weightedLeastSquaresArea = [&](const xrd::RefineResult& result,
                                      const std::vector<double>& sigma) {
    const double area = fittedArea(result);
    if (!(area > 0.0)) return 0.0;
    double num = 0.0, den = 0.0;
    for (std::size_t i = 0; i < model.x.size(); ++i) {
      const double p = (result.calculated[i] - result.background[i]) / area;
      const double w = 1.0 / (sigma[i] * sigma[i]);
      const double d = model.y[i] - result.background[i];
      num += w * d * p;
      den += w * p * p;
    }
    return (den > 0.0) ? num / den : 0.0;
  };

  const double area_uniform = fittedArea(uniform);
  const double area_heavy = fittedArea(heavy);
  CHECK(area_uniform > 0.0);
  CHECK(area_heavy > 0.0);
  // Уточнение достигает оптимума взвешенного МНК для своих весов.
  CHECK_NEAR(area_uniform, weightedLeastSquaresArea(uniform, sigma_uniform),
             1e-3 * area_uniform);
  CHECK_NEAR(area_heavy, weightedLeastSquaresArea(heavy, sigma_peak),
             1e-3 * area_heavy);
  // Смена весов меняет сам результат подгонки.
  CHECK(std::fabs(area_heavy - area_uniform) > 0.01 * area_uniform);
}
