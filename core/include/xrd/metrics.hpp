// Метрики качества полнопрофильного уточнения.
//
// Единственное место, где определены формулы метрик: и команда metrics, и
// движок полнопрофильного уточнения (xrd/engine.hpp) считают их одной и той
// же функцией computeMetricsCore(), поэтому расхождений между отчётами быть
// не может.
//
// ЕДИНЫЙ НАБОР ТОЧЕК
//
// Остаток и все метрики считаются по одному и тому же набору точек S:
// это точки профиля, переданные в уточнение (после маски и окна 2θ).
// Для каждой точки S:
//
//   ΔIᵢ = Iнабл,i − Iрасч,i,   Iнабл,i = Iсигнал,i + Δфона,i,
//                                  Iрасч,i = Iмодель,i + Δфона,i,
//
// где Δфона,i — фон, вычтенный на этапе предобработки (в режиме «фон в
// модели» он равен нулю). Фон входит в Iрасч аддитивно (к Iмодель,i), а в
// режиме «фон вычтен» прибавляется к обеим сторонам и потому в остаток не
// попадает. Остаток, SSE, RMSE и Rp считаются по этим же точкам S.
//
// ШКАЛА R-ФАКТОРОВ
//
// Rp и Rwp считаются в «шкале R-факторов»: Iнабл,i = Iсигнал,i + Δфона,i.
// Это исходная шкала измерения (в режиме «фон вычтен» фон возвращён), и она
// не зависит от того, вычитался фон перед уточнением или нет. Остаток при
// этом не меняется: вычитание фона из обеих сторон сокращается.
//
// ОПРЕДЕЛЕНИЯ (N — число точек набора S, P — число независимых параметров
// модели, wᵢ — вес точки, σᵢ — стандартная неопределённость интенсивности,
// ΔIᵢ = Iнабл,i − Iрасч,i):
//
//   SSE          = Σ ΔIᵢ²                     — без весов;
//   RMSE         = √(SSE / N);
//   weighted_SSE = Σ wᵢ ΔIᵢ²                 — с весами фактического уточнения;
//                  это и есть значение целевой функции оптимизатора;
//   Rp           = Σ|ΔIᵢ| / Σ|Iнабл,i|;
//   Rwp          = √(weighted_SSE / Σ wᵢ Iнабл,i²);
//   χ²           = Σ wᵢ ΔIᵢ² = weighted_SSE   — при wᵢ = 1/σᵢ²;
//   χ²red        = χ² / (N − P);
//   Rexp         = √((N − P) / Σ wᵢ Iнабл,i²);
//   GOF          = Rwp / Rexp.
//
// При wᵢ = 1/σᵢ² выполняется тождество GOF² = χ²red (и GOF = Rwp/Rexp):
//   GOF² = Rwp²/Rexp² = (weighted_SSE / ΣwI²)·(ΣwI²/(N−P)) = weighted_SSE/(N−P) = χ²red.
//
// СТАТИСТИЧЕСКИЙ БЛОК
//
// χ², χ²red, Rexp и GOF определены только при подтверждённой модели
// неопределённостей (столбец σ или пуассоновская модель счётчиков) И при
// том, что веса уточнения совпадают с 1/σᵢ². Иначе эти величины
// недоступны: в отчёте — null и конкретная причина. При равных весах
// (wᵢ = 1) отдельно называется значение целевой функции weighted_SSE,
// а статистические величины недоступны.
//
// Реализация метрик — в заголовке (inline), потому что её используют и
// библиотека xrdcore (команда metrics), и библиотека xrdcore_engine
// (движок уточнения), а между ними не должно быть циклической зависимости.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

namespace xrd {

/// Машинные имена схем весов точек профиля.
inline constexpr const char* kWeightsUnit = "unit";
inline constexpr const char* kWeightsFromSigma = "poisson_from_sigma";
inline constexpr const char* kWeightsFromCounts = "poisson_from_counts";

/// Подпись схемы весов для отчёта (человекочитаемая).
inline std::string weightsSchemeLabel(const std::string& scheme) {
    if (scheme == kWeightsFromSigma) {
        return "веса 1/σᵢ² (столбец неопределённостей интенсивности)";
    }
    if (scheme == kWeightsFromCounts) {
        return "веса 1/Var(Iᵢ) (пуассоновская модель счётчиков)";
    }
    if (scheme == kWeightsUnit) {
        return "равные веса (wᵢ = 1)";
    }
    return "схема весов «" + scheme + "»";
}

/// Метрики уточнения. Недоступные величины — признак has_* = false и причина.
struct QualityMetrics {
  double Rp = 0.0;              ///< Σ|yнабл − yрасч| / Σ|yнабл|
  double Rwp = 0.0;             ///< √(Σw·Δy² / Σw·yнабл²)
  double SSE = 0.0;             ///< ΣΔy² — без весов
  double RMSE = 0.0;            ///< √(SSE / N)
  double weighted_SSE = 0.0;    ///< Σw·Δy² — с весами фактического уточнения
  bool has_Rexp = false;
  double Rexp = 0.0;
  std::string Rexp_reason;
  bool has_GOF = false;
  double GOF = 0.0;
  std::string GOF_reason;
  bool has_chi2 = false;
  double chi2 = 0.0;
  bool has_chi2_red = false;    ///< χ²red требует положительного числа степеней свободы
  double chi2_red = 0.0;
  std::string chi2_reason;
  std::string chi2_red_reason;
  int n_observations = 0;
  int n_independent_parameters = 0;
  int n_degrees_of_freedom = 0;     ///< N − P
  /// Фактическая схема весов (машинное имя) и её подпись для отчёта.
  std::string weights_scheme = kWeightsUnit;
  std::string weights_scheme_label;
  /// Совпадают ли веса уточнения с 1/σᵢ²: условие того, что статистические
  /// величины (χ², χ²red, Rexp, GOF) определены и согласованы между собой.
  bool weights_match_sigma = false;
  /// Название значения целевой функции уточнения (weighted_SSE).
  std::string objective_name;
  /// Описание шкалы, в которой посчитаны Rp и Rwp.
  std::string r_factor_scale;
  /// Описание набора точек, по которому посчитаны остаток и метрики.
  std::string point_set_note;
  /// Примечание к схеме весов: равные веса, применимость пуассоновской
  /// модели счётов, влияние обработки на интерпретацию неопределённостей.
  std::string weights_note;
  /// Причины, по которым величины недоступны или искажены.
  std::string sigma_reason;             ///< нет подтверждённой модели неопределённостей
  std::string size_reason;              ///< разошлись длины входных массивов
  std::string weights_reason;           ///< разошлись длины весов и точек
  std::string Rp_reason;                ///< вырожденный знаменатель Rp
  std::string Rwp_reason;               ///< вырожденный знаменатель Rwp
  double sum_weighted_observed_sq = 0.0;///< Σw·yнабл² — знаменатель Rwp и Rexp
};

/// Входные данные расчёта метрик.
struct MetricsInput {
  const std::vector<double>* observed = nullptr;    ///< Iнабл
  const std::vector<double>* calculated = nullptr;  ///< Iрасч
  const std::vector<double>* weights = nullptr;     ///< явные веса; nullptr — вывести из σ
  const std::vector<double>* sigma = nullptr;       ///< σ; nullptr — модели неопределённостей нет
  int n_independent_parameters = 0;                 ///< P
  std::string weights_scheme;   ///< машинное имя схемы весов (пусто — определить автоматически)
  std::string sigma_reason;     ///< причина отсутствия модели неопределённостей
  /// Описание шкалы R-факторов (для отчёта).
  std::string r_factor_scale;
  /// Описание набора точек, по которому посчитаны метрики (для отчёта).
  std::string point_set_note;
  /// Примечание к схеме весов (для отчёта): равные веса, применимость
  /// пуассоновской модели счётов, влияние обработки профиля.
  std::string weights_note;
};

namespace detail {

/// Пригоден ли список σ: все значения конечны и строго положительны.
inline bool sigmaUsable(const std::vector<double>& sigma, std::size_t n) {
  if (n == 0 || sigma.size() != n) return false;
  for (double value : sigma) {
    if (!std::isfinite(value) || !(value > 0.0)) return false;
  }
  return true;
}

/// Совпадают ли веса уточнения с 1/σᵢ².
///
/// Статистические величины (χ², χ²red, Rexp, GOF) определены только когда
/// веса уточнения — это веса модели неопределённостей. Сравнение по
/// относительному допуску: пуассоновская модель даёт σᵢ = √Var(Iᵢ), и
/// 1/σᵢ² совпадает с 1/Var(Iᵢ) лишь с точностью округления.
inline bool weightsMatchSigma(const std::vector<double>& weights,
                              const std::vector<double>& sigma, std::size_t n) {
  if (!sigmaUsable(sigma, n) || weights.size() < n) return false;
  for (std::size_t i = 0; i < n; ++i) {
    const double target = 1.0 / (sigma[i] * sigma[i]);
    const double scale = std::max(1.0, std::fabs(target));
    if (std::fabs(weights[i] - target) > 1e-9 * scale) return false;
  }
  return true;
}

/// Текст причины недоступности статистических величин: подтверждённой
/// модели неопределённостей нет.
inline std::string statisticsUnavailableReason(const std::string& base) {
  return "Недоступно: " + base +
         " — нужны стандартные неопределённости интенсивностей (σ) или "
         "пуассоновская модель счётчиков";
}

/// Число с шестью знаками после запятой (для сообщений об ошибках).
inline std::string formatNumber(double value) {
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), "%.6f", value);
  return std::string(buffer);
}

}  // namespace detail

/// Единый расчёт метрик: команда metrics и уточнение используют эту
/// функцию, поэтому определения метрик не могут разойтись.
inline QualityMetrics computeMetricsCore(const MetricsInput& input) {
  QualityMetrics metrics;
  static const std::vector<double> kEmpty;
  const std::vector<double>& observed = (input.observed != nullptr) ? *input.observed : kEmpty;
  const std::vector<double>& calculated =
      (input.calculated != nullptr) ? *input.calculated : kEmpty;
  const std::vector<double>& explicit_weights =
      (input.weights != nullptr) ? *input.weights : kEmpty;
  const std::vector<double>& sigma = (input.sigma != nullptr) ? *input.sigma : kEmpty;

  metrics.n_independent_parameters = input.n_independent_parameters;
  const std::size_t n = std::min(observed.size(), calculated.size());
  metrics.n_observations = static_cast<int>(n);
  if (observed.size() != calculated.size()) {
    metrics.size_reason = "число точек наблюдаемого и расчётного профилей различается: " +
                          std::to_string(observed.size()) + " и " +
                          std::to_string(calculated.size()) + "; метрики посчитаны по " +
                          std::to_string(n) + " точкам";
  }

  // --- веса точек --------------------------------------------------------
  const bool have_sigma = detail::sigmaUsable(sigma, n);
  std::vector<double> weights(n, 1.0);
  std::string scheme = input.weights_scheme;
  if (!explicit_weights.empty()) {
    for (std::size_t i = 0; i < n; ++i) {
      weights[i] = (i < explicit_weights.size()) ? explicit_weights[i] : 1.0;
    }
    if (explicit_weights.size() != n) {
      metrics.weights_reason = "число весов (" + std::to_string(explicit_weights.size()) +
                               ") не совпадает с числом точек (" + std::to_string(n) +
                               "); недостающие точки получили вес 1";
    }
    if (scheme.empty()) scheme = kWeightsUnit;
  } else if (have_sigma) {
    for (std::size_t i = 0; i < n; ++i) weights[i] = 1.0 / (sigma[i] * sigma[i]);
    if (scheme.empty()) scheme = kWeightsFromSigma;
  } else {
    if (scheme.empty()) scheme = kWeightsUnit;
  }
  metrics.weights_scheme = scheme;
  metrics.weights_scheme_label = weightsSchemeLabel(scheme);
  metrics.r_factor_scale = input.r_factor_scale;
  metrics.point_set_note = input.point_set_note;
  metrics.weights_note = input.weights_note;
  metrics.objective_name = "Σwᵢ·ΔIᵢ² (значение целевой функции уточнения)";
  if (metrics.weights_note.empty()) {
    if (scheme == kWeightsUnit) {
      metrics.weights_note =
          "равные веса (wᵢ = 1): в качестве целевой функции оптимизатора "
          "минимизируется ΣΔIᵢ² (= weighted_SSE); пуассоновская модель счётов "
          "не применяется";
    } else {
      metrics.weights_note =
          "веса 1/σᵢ²: в качестве целевой функции оптимизатора "
          "минимизируется Σwᵢ·ΔIᵢ² (= weighted_SSE = χ²)";
    }
  }

  if (n == 0) {
    metrics.sigma_reason = input.sigma_reason.empty()
                               ? std::string("нет данных: профиль пуст")
                               : input.sigma_reason;
    metrics.chi2_reason = detail::statisticsUnavailableReason(metrics.sigma_reason);
    metrics.chi2_red_reason = metrics.chi2_reason;
    metrics.Rexp_reason = metrics.chi2_reason;
    metrics.GOF_reason = metrics.chi2_reason;
    return metrics;
  }

  // --- суммы -------------------------------------------------------------
  double sum_abs = 0.0;
  double sum_observed_abs = 0.0;
  double sse = 0.0;
  double weighted_sse = 0.0;
  double sum_weighted_observed_sq = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double difference = observed[i] - calculated[i];
    sum_abs += std::fabs(difference);
    sum_observed_abs += std::fabs(observed[i]);
    sse += difference * difference;
    weighted_sse += weights[i] * difference * difference;
    sum_weighted_observed_sq += weights[i] * observed[i] * observed[i];
  }
  metrics.SSE = sse;
  metrics.RMSE = std::sqrt(sse / static_cast<double>(n));
  metrics.weighted_SSE = weighted_sse;
  metrics.sum_weighted_observed_sq = sum_weighted_observed_sq;

  if (sum_observed_abs > 0.0) {
    metrics.Rp = sum_abs / sum_observed_abs;
  } else {
    metrics.Rp = std::numeric_limits<double>::quiet_NaN();
    metrics.Rp_reason = "знаменатель Rp (Σ|yнабл|) равен нулю — Rp не определён";
  }
  if (sum_weighted_observed_sq > 0.0) {
    metrics.Rwp = std::sqrt(weighted_sse / sum_weighted_observed_sq);
  } else {
    metrics.Rwp = std::numeric_limits<double>::quiet_NaN();
    metrics.Rwp_reason = "знаменатель Rwp (Σw·yнабл²) равен нулю — Rwp не определён";
  }

  // --- статистика (нужна подтверждённая модель неопределённостей) --------
  //
  // Статистические величины (χ², χ²red, Rexp, GOF) определены только когда
  // одновременно выполнены два условия:
  //   1) подтверждена модель неопределённостей (σ или пуассоновские счёты);
  //   2) веса уточнения совпадают с 1/σᵢ².
  // Второе условие не формальность: при других весах χ²red и GOF считаются
  // по разным суммам, и тождество GOF² = χ²red перестаёт выполняться.
  const int degrees = metrics.n_observations - metrics.n_independent_parameters;
  metrics.n_degrees_of_freedom = degrees;
  metrics.weights_match_sigma = detail::weightsMatchSigma(weights, sigma, n);
  if (!have_sigma) {
    metrics.sigma_reason =
        input.sigma_reason.empty()
            ? std::string("в файле нет столбца σ и подтверждённой модели неопределённостей")
            : input.sigma_reason;
    metrics.chi2_reason = detail::statisticsUnavailableReason(metrics.sigma_reason);
    metrics.chi2_red_reason = metrics.chi2_reason;
    metrics.Rexp_reason = metrics.chi2_reason;
    metrics.GOF_reason = metrics.chi2_reason;
    return metrics;
  }
  if (!metrics.weights_match_sigma) {
    metrics.sigma_reason = "веса уточнения (схема «" + scheme +
                           "») не совпадают с 1/σᵢ²";
    metrics.chi2_reason =
        "Недоступно: " + metrics.sigma_reason +
        " — статистические величины χ², χ²red, Rexp и GOF определены только "
        "для весов 1/σᵢ²; в качестве целевой функции приведено значение "
        "weighted_SSE";
    metrics.chi2_red_reason = metrics.chi2_reason;
    metrics.Rexp_reason = metrics.chi2_reason;
    metrics.GOF_reason = metrics.chi2_reason;
    return metrics;
  }
  // При wᵢ = 1/σᵢ² сумма Σwᵢ·ΔIᵢ² совпадает с Σ(ΔIᵢ/σᵢ)²; берётся именно
  // взвешенная сумма — она же является значением целевой функции, поэтому
  // тождество GOF² = χ²red выполняется точно, а не с точностью округления.
  const double chi2 = weighted_sse;
  metrics.has_chi2 = true;
  metrics.chi2 = chi2;
  if (degrees > 0) {
    metrics.has_chi2_red = true;
    metrics.chi2_red = chi2 / static_cast<double>(degrees);
    if (sum_weighted_observed_sq > 0.0) {
      metrics.has_Rexp = true;
      metrics.Rexp = std::sqrt(static_cast<double>(degrees) / sum_weighted_observed_sq);
      if (metrics.Rexp > 0.0 && std::isfinite(metrics.Rwp)) {
        metrics.has_GOF = true;
        metrics.GOF = metrics.Rwp / metrics.Rexp;
      } else {
        metrics.GOF_reason = "недоступно: Rwp или Rexp не определены";
      }
    } else {
      metrics.Rexp_reason = "недоступно: знаменатель Rexp (Σw·yнабл²) равен нулю";
      metrics.GOF_reason = metrics.Rexp_reason;
    }
  } else {
    const std::string dof_reason =
        "недоступно: число степеней свободы (N − P) не положительно: N=" +
        std::to_string(metrics.n_observations) + ", P=" +
        std::to_string(metrics.n_independent_parameters);
    metrics.chi2_red_reason = dof_reason;
    metrics.Rexp_reason = dof_reason;
    metrics.GOF_reason = dof_reason;
  }
  return metrics;
}

/// Результат сверки угловых сеток профилей.
struct AngleGridCheck {
  bool ok = true;
  std::string error;            ///< понятное сообщение о расхождении
  int index = -1;               ///< индекс первой расходящейся точки
  double observed_deg = 0.0;    ///< угол наблюдаемого профиля в этой точке
  double calculated_deg = 0.0;  ///< угол расчётного профиля в этой точке
  double sigma_deg = 0.0;       ///< угол файла σ в этой точке
  double difference_deg = 0.0;  ///< величина расхождения, °
  double tolerance_deg = 0.0;   ///< допуск, °
  std::string source;           ///< что расходится: calculated | sigma
};

/// Сверяет угловые координаты наблюдаемого профиля, расчётного профиля и
/// (если задан) файла неопределённостей. Совпадения числа строк
/// недостаточно: расхождение углов — ошибка с указанием индекса и углов
/// первой расходящейся точки.
inline AngleGridCheck checkAngleGrids(const std::vector<double>& observed_x,
                                      const std::vector<double>& calculated_x,
                                      const std::vector<double>& sigma_x,
                                      double tolerance_deg = 1e-6) {
  AngleGridCheck check;
  check.tolerance_deg = tolerance_deg;
  if (observed_x.size() != calculated_x.size()) {
    check.ok = false;
    check.error = "число точек наблюдаемого и расчётного профилей различается: " +
                  std::to_string(observed_x.size()) + " и " +
                  std::to_string(calculated_x.size());
    return check;
  }
  const std::size_t n = observed_x.size();
  for (std::size_t i = 0; i < n; ++i) {
    const double difference = std::fabs(observed_x[i] - calculated_x[i]);
    if (difference > tolerance_deg) {
      check.ok = false;
      check.index = static_cast<int>(i);
      check.observed_deg = observed_x[i];
      check.calculated_deg = calculated_x[i];
      check.difference_deg = difference;
      check.source = "calculated";
      check.error = "расхождение угловых сеток: точка " + std::to_string(i) +
                    " — наблюдаемый угол " + detail::formatNumber(observed_x[i]) +
                    "°, расчётный угол " + detail::formatNumber(calculated_x[i]) +
                    "° (расхождение " + detail::formatNumber(difference) +
                    "°, допуск " + detail::formatNumber(tolerance_deg) + "°)";
      return check;
    }
  }
  if (!sigma_x.empty()) {
    if (sigma_x.size() != n) {
      check.ok = false;
      check.error = "число неопределённостей (" + std::to_string(sigma_x.size()) +
                    ") не совпадает с числом точек профиля (" + std::to_string(n) + ")";
      return check;
    }
    for (std::size_t i = 0; i < n; ++i) {
      const double difference = std::fabs(observed_x[i] - sigma_x[i]);
      if (difference > tolerance_deg) {
        check.ok = false;
        check.index = static_cast<int>(i);
        check.observed_deg = observed_x[i];
        check.sigma_deg = sigma_x[i];
        check.difference_deg = difference;
        check.source = "sigma";
        check.error = "расхождение угловых сеток: точка " + std::to_string(i) +
                      " — наблюдаемый угол " + detail::formatNumber(observed_x[i]) +
                      "°, угол файла неопределённостей " +
                      detail::formatNumber(sigma_x[i]) + "° (расхождение " +
                      detail::formatNumber(difference) + "°, допуск " +
                      detail::formatNumber(tolerance_deg) + "°)";
        return check;
      }
    }
  }
  return check;
}

/// Локальная статистика остатка в окне 2θ.
///
/// Нужна для разбора расхождения по участкам диапазона: где именно модель
/// расходится с измерением и какую долю общей суммы квадратов даёт этот
/// участок. Определения те же, что у остальных метрик: ΔIᵢ = Iнабл,i − Iрасч,i
/// по тому же набору точек, что и SSE, RMSE, Rp и Rwp; веса в этой сводке не
/// участвуют, как и в SSE/RMSE.
struct LocalResidualStats {
  double from_deg = 0.0;              ///< нижняя граница окна 2θ, °
  double to_deg = 0.0;                ///< верхняя граница окна 2θ, °
  int n_points = 0;                   ///< число точек в окне
  double max_abs_delta = 0.0;         ///< max |ΔI| в окне, counts
  double max_abs_delta_at_deg = 0.0;  ///< 2θ, где достигнут max |ΔI|, °
  double min_delta = 0.0;             ///< min ΔI в окне, counts
  double max_delta = 0.0;             ///< max ΔI в окне, counts
  double rmse = 0.0;                  ///< локальный RMSE = √(Σ ΔI² / N), counts
  double sse = 0.0;                   ///< Σ ΔI² в окне
  double share_of_sse = 0.0;          ///< доля окна в общей сумме квадратов (0..1)
  bool valid = false;                 ///< в окне есть точки и массивы согласованы
};

/// Локальная статистика остатка в окне 2θ [from_deg, to_deg].
///
/// total_sse — общая сумма квадратов остатка по всему набору точек: по ней
/// считается доля окна (share_of_sse). Если значение меньше нуля, берётся
/// сумма квадратов по переданным массивам целиком.
///
/// Если длины массивов различаются или в окне нет ни одной точки, результат
/// помечается как недействительный (valid = false), а числа остаются нулевыми.
LocalResidualStats computeLocalResidualStats(const std::vector<double>& two_theta_deg,
                                              const std::vector<double>& observed,
                                              const std::vector<double>& calculated,
                                              double from_deg,
                                              double to_deg,
                                              double total_sse = -1.0);

/// Считает метрики по наблюдаемому и расчётному профилю.
/// weights — веса точек (пусто → единичные; если задан σ и веса не заданы,
/// берутся веса 1/σ²).
/// sigma — неопределённости; если их нет, статистические величины недоступны
/// и получают конкретную причину.
QualityMetrics computeMetrics(const std::vector<double>& observed,
                               const std::vector<double>& calculated,
                               const std::vector<double>& weights,
                               const std::vector<double>* sigma,
                               int n_independent_parameters);

}  // namespace xrd
