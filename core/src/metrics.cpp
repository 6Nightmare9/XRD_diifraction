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

}  // namespace xrd
