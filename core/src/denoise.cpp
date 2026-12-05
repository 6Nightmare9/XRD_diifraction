#include "xrd/denoise.hpp"

#include <algorithm>
#include <cmath>

#include "xrd/linalg.hpp"

namespace xrd {
namespace {

/// Минимальное число точек в окне сглаживания.
constexpr int kMinWindowPoints = 3;

/// Медиана вектора (копия сортируется).
double medianOf(std::vector<double> values) {
  if (values.empty()) return 0.0;
  std::sort(values.begin(), values.end());
  const std::size_t n = values.size();
  if (n % 2 == 1) return values[n / 2];
  return 0.5 * (values[n / 2 - 1] + values[n / 2]);
}

/// Ближайшее нечётное число точек не меньше minimum.
///
/// Чётное округляется вверх до следующего нечётного: округление вниз сузило
/// бы заданную угловую ширину окна.
int nearestOdd(int value, int minimum) {
  if (value < minimum) value = minimum;
  if (value % 2 == 0) ++value;
  return value;
}

/// Фактическое число точек окна для сигнала из n точек.
///
/// Окно не может быть длиннее сигнала: берётся наибольшее нечётное число
/// точек сигнала. Для сигнала короче трёх точек окна нет (0).
int effectiveWindowPoints(int n, int requested) {
  if (n < kMinWindowPoints) return 0;
  int window = nearestOdd(requested, kMinWindowPoints);
  const int max_window = (n % 2 == 1) ? n : n - 1;
  if (window > max_window) window = max_window;
  return window;
}

/// Веса сглаживания Савицкого–Голэя.
struct SgWeights {
  int window = 0;
  int half = 0;
  /// weights[p][j] — вес j-й точки окна при оценке полинома в позиции p.
  std::vector<std::vector<double>> weights;
};

/// Считает веса сглаживания для окна из window точек и полинома порядка order.
///
/// Веса считаются один раз на всё окно: для внутренних точек это свёртка с
/// одним и тем же ядром, а для краёв — тот же полином, продолженный на
/// крайние точки окна (края сигнала не обрезаются).
///
/// Базис — степени (j − half), то есть центр окна в нуле: нормальная матрица
/// близка к ортогональной, и подгонка устойчива даже для широких окон.
bool computeSgWeights(int window, int order, SgWeights& out) {
  const int half = window / 2;
  const int m = order + 1;
  std::vector<std::vector<double>> design(window, std::vector<double>(m, 0.0));
  for (int j = 0; j < window; ++j) {
    const double t = static_cast<double>(j - half);
    double power = 1.0;
    for (int k = 0; k < m; ++k) {
      design[j][k] = power;
      power *= t;
    }
  }

  // Нормальная матрица AᵀA.
  std::vector<double> normal(m * m, 0.0);
  for (int r = 0; r < m; ++r) {
    for (int c = 0; c < m; ++c) {
      double sum = 0.0;
      for (int j = 0; j < window; ++j) sum += design[j][r] * design[j][c];
      normal[r * m + c] = sum;
    }
  }

  out.window = window;
  out.half = half;
  out.weights.assign(window, std::vector<double>(window, 0.0));
  for (int p = 0; p < window; ++p) {
    // Правая часть Aᵀ·e_p — значения базисных полиномов в позиции p.
    std::vector<double> rhs(m, 0.0);
    const double t = static_cast<double>(p - half);
    double power = 1.0;
    for (int k = 0; k < m; ++k) {
      rhs[k] = power;
      power *= t;
    }
    std::vector<double> solution;
    if (!solveLinearSystem(normal, rhs, solution)) return false;
    for (int j = 0; j < window; ++j) {
      double sum = 0.0;
      for (int k = 0; k < m; ++k) sum += solution[k] * design[j][k];
      out.weights[p][j] = sum;
    }
  }
  return true;
}

}  // namespace

int denoiseWindowPoints(double width_deg, double step_deg, int requested_points) {
  if (width_deg > 0.0 && step_deg > 0.0) {
    const double raw = std::min(width_deg / step_deg, 1.0e9);
    const int points = static_cast<int>(std::lround(raw));
    return nearestOdd(points, kMinWindowPoints);
  }
  return nearestOdd(requested_points, kMinWindowPoints);
}

double estimateNoiseSigma(const std::vector<double>& signal) {
  if (signal.size() < 3) return 0.0;
  std::vector<double> diff;
  diff.reserve(signal.size() - 1);
  for (std::size_t i = 1; i < signal.size(); ++i) {
    diff.push_back(signal[i] - signal[i - 1]);
  }
  const double med = medianOf(diff);
  std::vector<double> deviations;
  deviations.reserve(diff.size());
  for (const double value : diff) deviations.push_back(std::fabs(value - med));
  const double mad = medianOf(deviations);
  return 1.4826 * mad / std::sqrt(2.0);
}

std::vector<double> savitzkyGolay(const std::vector<double>& signal, int window_points,
                                  int poly_order) {
  const int n = static_cast<int>(signal.size());
  std::vector<double> out = signal;
  if (n < kMinWindowPoints) return out;

  const int window = effectiveWindowPoints(n, window_points);
  if (window < kMinWindowPoints) return out;
  // Порядок полинома строго меньше числа точек окна.
  const int order = std::min(std::max(poly_order, 0), window - 1);

  SgWeights weights;
  if (!computeSgWeights(window, order, weights)) return out;
  const int half = weights.half;

  for (int i = 0; i < n; ++i) {
    int begin = 0;
    int position = 0;
    if (i < half) {
      // Левый край: полином по первому окну, продолженный на край.
      begin = 0;
      position = i;
    } else if (i >= n - half) {
      // Правый край: полином по последнему окну, продолженный на край.
      begin = n - window;
      position = i - begin;
    } else {
      // Внутренняя точка: значение полинома в центре окна.
      begin = i - half;
      position = half;
    }
    const std::vector<double>& w = weights.weights[position];
    double value = 0.0;
    for (int j = 0; j < window; ++j) value += w[j] * signal[begin + j];
    out[i] = value;
  }
  return out;
}

DenoiseResult denoiseSignal(const std::vector<double>& signal,
                             const DenoiseOptions& options) {
  DenoiseResult result;
  result.smoothed = signal;
  result.removed.assign(signal.size(), 0.0);
  result.noise_sigma = estimateNoiseSigma(signal);
  if (!options.enabled) {
    // Фильтр выключен: сигнал возвращается как есть, окно не применялось.
    result.window_points_used = 0;
    return result;
  }
  result.smoothed = savitzkyGolay(signal, options.window_points, options.poly_order);
  result.window_points_used =
      effectiveWindowPoints(static_cast<int>(signal.size()), options.window_points);
  for (std::size_t i = 0; i < signal.size(); ++i) {
    result.removed[i] = signal[i] - result.smoothed[i];
  }
  return result;
}

}  // namespace xrd
