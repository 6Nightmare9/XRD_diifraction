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

TEST(local_residual_stats_match_manual_values) {
  // Углы 10, 20, 30, 40, 50°; остаток в окне [20, 40] — три точки.
  const std::vector<double> x = {10.0, 20.0, 30.0, 40.0, 50.0};
  const std::vector<double> observed = {100.0, 200.0, 300.0, 400.0, 500.0};
  const std::vector<double> calculated = {90.0, 210.0, 295.0, 380.0, 500.0};
  // Остаток: +10, −10, +5, +20, 0.
  const xrd::LocalResidualStats stats = xrd::computeLocalResidualStats(
      x, observed, calculated, 20.0, 40.0);
  REQUIRE(stats.valid);
  CHECK_EQ(stats.n_points, 3);
  CHECK_NEAR(stats.max_abs_delta, 20.0, 1e-12);
  CHECK_NEAR(stats.max_abs_delta_at_deg, 40.0, 1e-12);
  CHECK_NEAR(stats.min_delta, -10.0, 1e-12);
  CHECK_NEAR(stats.max_delta, 20.0, 1e-12);
  CHECK_NEAR(stats.sse, 100.0 + 25.0 + 400.0, 1e-12);
  CHECK_NEAR(stats.rmse, std::sqrt(525.0 / 3.0), 1e-12);
  // Общая сумма квадратов по всем точкам: 100 + 100 + 25 + 400 + 0 = 625.
  CHECK_NEAR(stats.share_of_sse, 525.0 / 625.0, 1e-12);
}

TEST(local_residual_stats_share_uses_given_total_sse) {
  const std::vector<double> x = {10.0, 20.0, 30.0};
  const std::vector<double> observed = {10.0, 20.0, 30.0};
  const std::vector<double> calculated = {12.0, 20.0, 30.0};
  const xrd::LocalResidualStats stats = xrd::computeLocalResidualStats(
      x, observed, calculated, 0.0, 15.0, 100.0);
  REQUIRE(stats.valid);
  CHECK_EQ(stats.n_points, 1);
  CHECK_NEAR(stats.sse, 4.0, 1e-12);
  // Доля считается от переданной общей суммы квадратов, а не от суммы по
  // переданному массиву.
  CHECK_NEAR(stats.share_of_sse, 0.04, 1e-12);
}

TEST(local_residual_stats_empty_window_is_invalid) {
  const std::vector<double> x = {10.0, 20.0, 30.0};
  const std::vector<double> observed = {10.0, 20.0, 30.0};
  const std::vector<double> calculated = {12.0, 18.0, 30.0};
  const xrd::LocalResidualStats stats = xrd::computeLocalResidualStats(
      x, observed, calculated, 100.0, 200.0);
  CHECK(!stats.valid);
  CHECK_EQ(stats.n_points, 0);
  CHECK_NEAR(stats.max_abs_delta, 0.0, 1e-12);
  CHECK_NEAR(stats.share_of_sse, 0.0, 1e-12);
}

TEST(local_residual_stats_reject_mismatched_lengths) {
  const std::vector<double> x = {10.0, 20.0, 30.0};
  const std::vector<double> observed = {10.0, 20.0};
  const std::vector<double> calculated = {12.0, 18.0, 30.0};
  const xrd::LocalResidualStats stats = xrd::computeLocalResidualStats(
      x, observed, calculated, 0.0, 100.0);
  CHECK(!stats.valid);
  CHECK_EQ(stats.n_points, 0);
}

TEST(local_residual_stats_window_boundaries_are_inclusive) {
  const std::vector<double> x = {10.0, 20.0, 30.0};
  const std::vector<double> observed = {10.0, 20.0, 30.0};
  const std::vector<double> calculated = {10.0, 20.0, 30.0};
  const xrd::LocalResidualStats stats = xrd::computeLocalResidualStats(
      x, observed, calculated, 20.0, 30.0);
  REQUIRE(stats.valid);
  CHECK_EQ(stats.n_points, 2);
  CHECK_NEAR(stats.max_abs_delta, 0.0, 1e-12);
}
