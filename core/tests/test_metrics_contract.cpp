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

// ---------------------------------------------------------------------------
// Этап 4: единый расчёт остатка и метрик по одному набору точек.
// ---------------------------------------------------------------------------

namespace {

/// Малый массив с заранее рассчитанным ответом (эталон этапа 4).
///
///   Iнабл = [4, 7, 6, 10], Iрасч = [5, 7, 9, 8]
///   ΔI   = [-1, 0, -3, 2]        (знаки: минус, ноль, минус, плюс)
///   SSE  = 1 + 0 + 9 + 4 = 14
///   RMSE = √(14/4) = 1,8708286933869707
///   Rp   = (1 + 0 + 3 + 2) / (4 + 7 + 6 + 10) = 6/27
///   Σw·Iнабл² = 16 + 49 + 36 + 100 = 201 (при равных весах)
///   Rwp  = √(14/201) = 0,26398140617190975
const std::vector<double> kSmallObserved = {4.0, 7.0, 6.0, 10.0};
const std::vector<double> kSmallCalculated = {5.0, 7.0, 9.0, 8.0};
/// Неоднородные σ: w = 1/σ² = [1, 1/4, 1, 1/16].
const std::vector<double> kSmallSigma = {1.0, 2.0, 1.0, 4.0};

}  // namespace

TEST(metrics_contract_small_array_reference) {
  // Знаки остатка и значения метрик — из ручного расчёта.
  const xrd::QualityMetrics m =
      xrd::computeMetrics(kSmallObserved, kSmallCalculated, {}, &kSmallSigma, 1);
  const std::vector<double> residual = {kSmallObserved[0] - kSmallCalculated[0],
                                        kSmallObserved[1] - kSmallCalculated[1],
                                        kSmallObserved[2] - kSmallCalculated[2],
                                        kSmallObserved[3] - kSmallCalculated[3]};
  CHECK(residual[0] < 0.0);
  CHECK_NEAR(residual[1], 0.0, 1e-12);
  CHECK(residual[2] < 0.0);
  CHECK(residual[3] > 0.0);
  CHECK_NEAR(m.SSE, 14.0, 1e-12);
  CHECK_NEAR(m.RMSE, std::sqrt(14.0 / 4.0), 1e-12);
  CHECK_NEAR(m.Rp, 6.0 / 27.0, 1e-12);
  // Взвешенная сумма: w = [1, 1/4, 1, 1/16] → 1 + 0 + 9 + 4/16 = 10,25.
  CHECK_NEAR(m.weighted_SSE, 10.25, 1e-12);
  CHECK_NEAR(m.chi2, 10.25, 1e-12);
  CHECK_EQ(m.n_observations, 4);
  CHECK_EQ(m.n_independent_parameters, 1);
  CHECK_EQ(m.n_degrees_of_freedom, 3);
}

TEST(metrics_contract_gof_equals_rwp_over_rexp) {
  // GOF = Rwp / Rexp и GOF² = χ²red — на синтетике с σ.
  const xrd::QualityMetrics m =
      xrd::computeMetrics(kSmallObserved, kSmallCalculated, {}, &kSmallSigma, 1);
  CHECK(m.has_Rexp);
  CHECK(m.has_GOF);
  CHECK(m.has_chi2);
  CHECK(m.has_chi2_red);
  // Σw·Iнабл² = 16 + 49/4 + 36 + 100/16 = 70,5.
  CHECK_NEAR(m.sum_weighted_observed_sq, 70.5, 1e-12);
  CHECK_NEAR(m.Rwp, std::sqrt(10.25 / 70.5), 1e-12);
  CHECK_NEAR(m.Rexp, std::sqrt(3.0 / 70.5), 1e-12);
  CHECK_NEAR(m.GOF, m.Rwp / m.Rexp, 1e-12);
  // GOF² = χ²red — тождество выполняется точно, потому что χ² берётся из
  // той же взвешенной суммы, что и Rwp.
  CHECK_NEAR(m.GOF * m.GOF, m.chi2_red, 1e-12);
  CHECK_NEAR(m.chi2_red, m.chi2 / 3.0, 1e-12);
  // Проверка независимым счётом: Σ(ΔIᵢ/σᵢ)² = χ².
  const double chi2_direct = 1.0 * 1.0 + 0.0 + 9.0 * 1.0 + 4.0 / 16.0;
  CHECK_NEAR(m.chi2, chi2_direct, 1e-12);
}

TEST(metrics_contract_unit_weights_block_statistics) {
  // σ есть, но веса уточнения равные: статистические величины не определены
  // (иначе GOF² ≠ χ²red), а взвешенная сумма остаётся и равна SSE.
  const std::vector<double> unit_weights(kSmallObserved.size(), 1.0);
  const xrd::QualityMetrics m = xrd::computeMetrics(
      kSmallObserved, kSmallCalculated, unit_weights, &kSmallSigma, 1);
  CHECK_STR_EQ(m.weights_scheme, xrd::kWeightsUnit);
  CHECK(!m.weights_match_sigma);
  CHECK_NEAR(m.SSE, 14.0, 1e-12);
  CHECK_NEAR(m.weighted_SSE, 14.0, 1e-12);
  CHECK(!m.has_chi2);
  CHECK(!m.has_chi2_red);
  CHECK(!m.has_Rexp);
  CHECK(!m.has_GOF);
  CHECK(!m.chi2_reason.empty());
  CHECK(!m.GOF_reason.empty());
  CHECK(m.chi2_reason.find("1/σ") != std::string::npos);
  // Значение целевой функции названо отдельно.
  CHECK(!m.objective_name.empty());
}

TEST(metrics_contract_poisson_counts_weights_are_consistent) {
  // Пуассоновская модель счётчиков: Var(Iᵢ) задана, σᵢ = √Var(Iᵢ),
  // веса = 1/Var(Iᵢ) — значит веса совпадают с 1/σᵢ², и статистика
  // определена, а GOF² = χ²red.
  const std::vector<double> variance = {4.0, 9.0, 16.0, 25.0};
  std::vector<double> sigma;
  std::vector<double> weights;
  for (const double value : variance) {
    sigma.push_back(std::sqrt(value));
    weights.push_back(1.0 / value);
  }
  const xrd::QualityMetrics m =
      xrd::computeMetrics(kSmallObserved, kSmallCalculated, weights, &sigma, 1);
  CHECK(m.weights_match_sigma);
  CHECK(m.has_chi2);
  CHECK(m.has_chi2_red);
  CHECK(m.has_Rexp);
  CHECK(m.has_GOF);
  CHECK_NEAR(m.GOF * m.GOF, m.chi2_red, 1e-9);
  CHECK_NEAR(m.GOF, m.Rwp / m.Rexp, 1e-12);
  // Σw·ΔI² = ΣΔI²/Var = 1/4 + 0 + 9/16 + 4/25.
  const double expected = 1.0 / 4.0 + 9.0 / 16.0 + 4.0 / 25.0;
  CHECK_NEAR(m.weighted_SSE, expected, 1e-12);
  CHECK_NEAR(m.chi2, expected, 1e-12);
}

TEST(metrics_contract_residual_and_metrics_same_points) {
  // Остаток и метрики уточнения считаются по одному и тому же набору
  // точек: SSE, посчитанная по массиву остатка, совпадает с SSE метрик,
  // а знак остатка совпадает со знаком Iнабл − Iрасч.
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
  const xrd::RefineResult result =
      xrd::refinePattern(model.x, model.y, {phase}, spectrum, cfg, nullptr,
                         &model.background);
  CHECK_EQ(result.residual.size(), model.x.size());
  double sse = 0.0;
  double sum_abs = 0.0;
  double sum_observed_abs = 0.0;
  for (std::size_t i = 0; i < result.residual.size(); ++i) {
    const double expected = result.observed[i] - result.calculated[i];
    CHECK_NEAR(result.residual[i], expected, 1e-9);
    sse += expected * expected;
    sum_abs += std::fabs(expected);
    sum_observed_abs += std::fabs(result.observed[i]);
  }
  CHECK_NEAR(result.metrics.SSE, sse, 1e-6 * (1.0 + sse));
  CHECK_NEAR(result.metrics.RMSE, std::sqrt(sse / static_cast<double>(result.residual.size())),
             1e-9 * (1.0 + result.metrics.RMSE));
  CHECK_NEAR(result.metrics.Rp, sum_abs / sum_observed_abs, 1e-9);
  CHECK_EQ(result.metrics.n_observations, static_cast<int>(result.residual.size()));
  // Шкала R-факторов и набор точек описаны — по ним видно, по чему считалось.
  CHECK(!result.r_factor_scale.empty());
  CHECK(!result.point_set_note.empty());
  CHECK(!result.metrics.objective_name.empty());
}
