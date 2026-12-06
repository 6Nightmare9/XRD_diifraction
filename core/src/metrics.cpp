/**
 * @file metrics.cpp
 * @brief Реализация публичной функции расчёта метрик качества уточнения.
 *
 * Формулы определены в xrd/metrics.hpp (computeMetricsCore) — там же, где
 * живёт общий для команды metrics и для движка уточнения код. Здесь только
 * тонкая обёртка над общей реализацией: так определения метрик не могут
 * разойтись между отчётами.
 */

#include "xrd/metrics.hpp"

namespace xrd {

QualityMetrics computeMetrics(const std::vector<double>& observed,
                               const std::vector<double>& calculated,
                               const std::vector<double>& weights,
                               const std::vector<double>* sigma,
                               int n_independent_parameters) {
  MetricsInput input;
  input.observed = &observed;
  input.calculated = &calculated;
  input.weights = &weights;
  input.sigma = sigma;
  input.n_independent_parameters = n_independent_parameters;
  if (sigma == nullptr || sigma->empty()) {
    input.sigma_reason =
        "в данных нет столбца σ и подтверждённой модели неопределённостей";
  }
  // Схему весов общая реализация определяет сама: явные веса — как заданы,
  // иначе 1/σᵢ² при известных σ и единичные в остальных случаях.
  return computeMetricsCore(input);
}

LocalResidualStats computeLocalResidualStats(const std::vector<double>& two_theta_deg,
                                              const std::vector<double>& observed,
                                              const std::vector<double>& calculated,
                                              double from_deg,
                                              double to_deg,
                                              double total_sse) {
  LocalResidualStats stats;
  stats.from_deg = from_deg;
  stats.to_deg = to_deg;
  if (two_theta_deg.size() != observed.size() ||
      two_theta_deg.size() != calculated.size()) {
    return stats;
  }
  const std::size_t n = two_theta_deg.size();
  if (from_deg > to_deg) {
    return stats;
  }
  double window_sse = 0.0;
  double full_sse = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double difference = observed[i] - calculated[i];
    const double square = difference * difference;
    full_sse += square;
    if (two_theta_deg[i] < from_deg || two_theta_deg[i] > to_deg) {
      continue;
    }
    ++stats.n_points;
    window_sse += square;
    if (std::fabs(difference) > stats.max_abs_delta) {
      stats.max_abs_delta = std::fabs(difference);
      stats.max_abs_delta_at_deg = two_theta_deg[i];
    }
    if (stats.n_points == 1 || difference < stats.min_delta) {
      stats.min_delta = difference;
    }
    if (stats.n_points == 1 || difference > stats.max_delta) {
      stats.max_delta = difference;
    }
  }
  if (stats.n_points == 0) {
    return stats;
  }
  stats.valid = true;
  stats.sse = window_sse;
  stats.rmse = std::sqrt(window_sse / static_cast<double>(stats.n_points));
  const double denominator = (total_sse >= 0.0) ? total_sse : full_sse;
  stats.share_of_sse = (denominator > 0.0) ? (window_sse / denominator) : 0.0;
  return stats;
}

}  // namespace xrd
