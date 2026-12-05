/**
 * @file test_metrics.cpp
 * @brief Проверки метрик качества уточнения.
 */

#include "test_main.hpp"

#include "xrd/metrics.hpp"

#include <cmath>
#include <vector>

TEST(metrics_are_zero_for_identical_profiles) {
  const std::vector<double> profile = {10.0, 20.0, 30.0, 40.0};
  const xrd::QualityMetrics m = xrd::computeMetrics(profile, profile, {}, nullptr, 0);
  CHECK_NEAR(m.Rp, 0.0, 1e-12);
  CHECK_NEAR(m.Rwp, 0.0, 1e-12);
  CHECK_NEAR(m.SSE, 0.0, 1e-12);
  CHECK_EQ(m.n_observations, 4);
}

TEST(metrics_match_manual_formulas) {
  const std::vector<double> observed = {10.0, 20.0, 30.0, 40.0};
  const std::vector<double> calculated = {12.0, 18.0, 33.0, 38.0};
  const std::vector<double> weights = {1.0, 1.0, 1.0, 1.0};
  const xrd::QualityMetrics m =
      xrd::computeMetrics(observed, calculated, weights, nullptr, 0);
  const double rp = (2.0 + 2.0 + 3.0 + 2.0) / 100.0;
  const double sse = 4.0 + 4.0 + 9.0 + 4.0;
  const double rwp = std::sqrt(sse / (100.0 + 400.0 + 900.0 + 1600.0));
  CHECK_NEAR(m.Rp, rp, 1e-12);
  CHECK_NEAR(m.Rwp, rwp, 1e-12);
  // SSE — сумма квадратов невязок без весов.
  CHECK_NEAR(m.SSE, sse, 1e-12);
  CHECK_NEAR(m.RMSE, std::sqrt(sse / 4.0), 1e-12);
  // weighted_SSE — та же сумма с весами (здесь веса единичные).
  CHECK_NEAR(m.weighted_SSE, sse, 1e-12);
  CHECK_STR_EQ(m.weights_scheme, xrd::kWeightsUnit);
  CHECK(!m.weights_scheme_label.empty());
}

TEST(metrics_separate_unweighted_and_weighted_sums) {
  // SSE не зависит от весов, weighted_SSE — зависит; Rwp считается по весам.
  const std::vector<double> observed = {10.0, 20.0, 30.0};
  const std::vector<double> calculated = {8.0, 16.0, 30.0};
  const std::vector<double> weights = {1.0, 0.25, 1.0};
  const xrd::QualityMetrics m =
      xrd::computeMetrics(observed, calculated, weights, nullptr, 0);
  CHECK_NEAR(m.SSE, 20.0, 1e-12);
  CHECK_NEAR(m.weighted_SSE, 8.0, 1e-12);
  CHECK_NEAR(m.Rwp, std::sqrt(8.0 / 1100.0), 1e-12);
  CHECK_NEAR(m.sum_weighted_observed_sq, 1100.0, 1e-12);
  CHECK_EQ(m.n_degrees_of_freedom, 3);
}

TEST(metrics_without_sigma_report_reason) {
  const std::vector<double> observed = {10.0, 20.0};
  const std::vector<double> calculated = {11.0, 19.0};
  const xrd::QualityMetrics m = xrd::computeMetrics(observed, calculated, {}, nullptr, 1);
  CHECK(m.has_chi2 == false);
  CHECK(!m.chi2_reason.empty());
  CHECK(m.has_GOF == false);
  CHECK(!m.GOF_reason.empty());
  CHECK(m.has_Rexp == false);
  CHECK(!m.Rexp_reason.empty());
}

TEST(metrics_with_sigma_compute_chi2) {
  const std::vector<double> observed = {10.0, 20.0};
  const std::vector<double> calculated = {11.0, 19.0};
  const std::vector<double> sigma = {1.0, 1.0};
  const xrd::QualityMetrics m =
      xrd::computeMetrics(observed, calculated, {}, &sigma, 0);
  CHECK(m.has_chi2);
  CHECK_NEAR(m.chi2, 2.0, 1e-12);
  // χ²red = χ² / (N − p); при p = 0 и двух точках это 1
  CHECK_NEAR(m.chi2_red, 1.0, 1e-12);
}
