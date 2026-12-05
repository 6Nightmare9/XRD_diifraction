#include "xrd/peaks.hpp"

#include <algorithm>
#include <cmath>

#include "xrd/linalg.hpp"
#include "xrd/profile.hpp"

namespace xrd {
namespace {

/// Медиана вектора (копия сортируется).
double medianOf(std::vector<double> values) {
  if (values.empty()) return 0.0;
  std::sort(values.begin(), values.end());
  const size_t n = values.size();
  if (n % 2 == 1) return values[n / 2];
  return 0.5 * (values[n / 2 - 1] + values[n / 2]);
}

/// Подгонка полинома к отрезку сигнала (для сглаживания Savitzky–Golay).
bool fitPolynomial(const std::vector<double>& y, size_t begin, size_t end, int order,
                   std::vector<double>& coefficients) {
  if (end <= begin || end > y.size()) return false;
  const size_t count = end - begin;
  if (count < static_cast<size_t>(order) + 2) return false;
  std::vector<std::vector<double>> design;
  std::vector<double> values;
  for (size_t i = 0; i < count; ++i) {
    std::vector<double> row(order + 1, 1.0);
    for (int k = 1; k <= order; ++k) row[k] = row[k - 1] * static_cast<double>(i);
    design.push_back(row);
    values.push_back(y[begin + i]);
  }
  return leastSquares(design, values, coefficients);
}

/// Дно по склону: спуск от вершины, пока сигнал убывает.
/// Идём от вершины в сторону direction (-1 — влево, +1 — вправо) и
/// запоминаем самую низкую точку спуска; спуск заканчивается, как только
/// сигнал начал расти или достигнут край массива.
double valleyLevel(const std::vector<double>& y, int index, int direction) {
  const int n = static_cast<int>(y.size());
  double lowest = y[index];
  int j = index;
  while (true) {
    const int nj = j + direction;
    if (nj < 0 || nj >= n) break;
    const double value = y[nj];
    if (value < lowest) {
      lowest = value;
      j = nj;
      continue;
    }
    if (value == lowest) {
      j = nj;
      continue;
    }
    break;
  }
  return lowest;
}

/// Значимость пика: высота минус большее из двух ден (по склонам).
/// Правило общее для ядра C++ и Python-конвейера (docs/CONTRACTS_RU.md).
double prominenceAt(const std::vector<double>& y, int index) {
  const double top = y[index];
  const double left = valleyLevel(y, index, -1);
  const double right = valleyLevel(y, index, +1);
  return top - std::max(left, right);
}

/// Локальные максимумы сигнала с учётом плоских вершин (scipy.signal.find_peaks).
std::vector<int> findLocalMaxima(const std::vector<double>& y) {
  std::vector<int> result;
  const int n = static_cast<int>(y.size());
  if (n < 3) return result;
  int i = 1;
  while (i < n - 1) {
    if (y[i] > y[i - 1]) {
      int j = i;
      while (j + 1 < n - 1 && y[j + 1] == y[i]) ++j;
      if (y[j] > y[j + 1]) {
        result.push_back((i + j) / 2);
      }
      i = j + 1;
      continue;
    }
    ++i;
  }
  return result;
}

/// Пересечения уровня с сигналом слева и справа от вершины (с интерполяцией).
/// Границы, где уровень не пересекается, помечаются NaN.
struct Crossings {
  double left = 0.0;
  double right = 0.0;
  int left_index = 0;
  int right_index = 0;
  bool left_found = false;
  bool right_found = false;
};

Crossings crossingsAtLevel(const std::vector<double>& x, const std::vector<double>& y,
                           int index, double level) {
  Crossings result;
  const int n = static_cast<int>(y.size());
  for (int i = index; i > 0; --i) {
    if (y[i] <= level && level <= y[i + 1]) {
      const double y0 = y[i];
      const double y1 = y[i + 1];
      result.left = (y1 == y0)
                        ? x[i]
                        : x[i] + (level - y0) * (x[i + 1] - x[i]) / (y1 - y0);
      result.left_index = i;
      result.left_found = true;
      break;
    }
  }
  for (int i = index; i + 1 < n; ++i) {
    if (y[i] >= level && level >= y[i + 1]) {
      const double y0 = y[i];
      const double y1 = y[i + 1];
      result.right = (y1 == y0)
                         ? x[i]
                         : x[i] + (level - y0) * (x[i + 1] - x[i]) / (y1 - y0);
      result.right_index = i;
      result.right_found = true;
      break;
    }
  }
  return result;
}

/// Ширина на половине высоты относительно локального базиса.
/// Базис — минимум сигнала в окне вокруг половины высоты, но не выше уровня
/// «вершина − значимость»; границы берутся интерполяцией по пересечениям.
struct HalfWidth {
  double fwhm = 0.0;
  double left = 0.0;
  double right = 0.0;
  bool valid = false;
};

HalfWidth halfHeightWidth(const std::vector<double>& x, const std::vector<double>& y,
                           int index, double prominence) {
  HalfWidth result;
  const int n = static_cast<int>(y.size());
  if (n < 3 || index < 0 || index >= n) return result;
  const double top = y[index];

  // Первая оценка: дно по склонам (общее правило с Python-конвейером).
  const double left_min = valleyLevel(y, index, -1);
  const double right_min = valleyLevel(y, index, +1);
  const double valley = std::max(left_min, right_min);
  const double first_level = valley + 0.5 * (top - valley);
  const Crossings first = crossingsAtLevel(x, y, index, first_level);

  // Окно для оценки локального базиса: границы половины высоты ± 3 точки.
  int lo = first.left_found ? std::max(0, first.left_index - 3) : std::max(0, index - 5);
  int hi = first.right_found ? std::min(n, first.right_index + 4) : std::min(n, index + 6);
  if (hi <= lo) {
    lo = std::max(0, index - 5);
    hi = std::min(n, index + 6);
  }
  double base = y[index];
  for (int i = lo; i < hi; ++i) base = std::min(base, y[i]);
  const double level = (prominence > 0.0) ? (top - prominence) : base;
  base = std::min(base, level);

  const double half = base + 0.5 * (top - base);
  const Crossings cross = crossingsAtLevel(x, y, index, half);
  if (!cross.left_found || !cross.right_found) return result;
  result.left = cross.left;
  result.right = cross.right;
  result.fwhm = cross.right - cross.left;
  result.valid = true;
  return result;
}

}  // namespace

std::vector<double> savgolSmooth(const std::vector<double>& y, int window_points,
                                  int polyorder) {
  const int n = static_cast<int>(y.size());
  if (n < 5) return y;
  int window = window_points;
  if (window % 2 == 0) window += 1;
  window = std::max(5, std::min(window, n - (1 - n % 2)));
  const int poly = std::min(std::max(polyorder, 1), window - 1);
  const int half = window / 2;
  std::vector<double> out(y.size(), 0.0);

  std::vector<double> coefficients;
  if (fitPolynomial(y, 0, window, poly, coefficients)) {
    for (int i = 0; i < half && i < n; ++i) {
      double value = 0.0;
      for (int k = 0; k <= poly; ++k) value += coefficients[k] * std::pow(i, k);
      out[i] = value;
    }
  }
  std::vector<double> last;
  if (fitPolynomial(y, n - window, n, poly, last)) {
    for (int i = n - half; i < n; ++i) {
      const int offset = i - (n - window);
      double value = 0.0;
      for (int k = 0; k <= poly; ++k) value += last[k] * std::pow(offset, k);
      out[i] = value;
    }
  }
  for (int i = half; i < n - half; ++i) {
    std::vector<double> coefficients_mid;
    if (!fitPolynomial(y, i - half, i + half + 1, poly, coefficients_mid)) {
      out[i] = y[i];
      continue;
    }
    double value = 0.0;
    for (int k = 0; k <= poly; ++k) value += coefficients_mid[k] * std::pow(half, k);
    out[i] = value;
  }
  return out;
}

double noiseSigmaFromDifferences(const std::vector<double>& y) {
  if (y.size() < 3) return 0.0;
  std::vector<double> diff;
  diff.reserve(y.size() - 1);
  for (size_t i = 1; i < y.size(); ++i) diff.push_back(y[i] - y[i - 1]);
  const double med = medianOf(diff);
  std::vector<double> deviations;
  deviations.reserve(diff.size());
  for (const double value : diff) deviations.push_back(std::fabs(value - med));
  const double mad = medianOf(deviations);
  return 1.4826 * mad / std::sqrt(2.0);
}

double noiseSigmaMad(const std::vector<double>& y) {
  if (y.empty()) return 0.0;
  const double med = medianOf(y);
  std::vector<double> deviations;
  deviations.reserve(y.size());
  for (const double value : y) deviations.push_back(std::fabs(value - med));
  return 1.4826 * medianOf(deviations);
}

double estimateNoiseGain(const std::vector<double>& before,
                         const std::vector<double>& after) {
  const double before_level = noiseSigmaFromDifferences(before);
  const double after_level = noiseSigmaFromDifferences(after);
  if (before_level <= 0.0) return 1.0;
  return std::min(std::max(after_level / before_level, 1e-3), 1.0);
}

std::vector<Peak> detectPeaks(const std::vector<double>& x,
                               const std::vector<double>& y,
                               const std::vector<double>& corrected,
                               const std::vector<double>& detection,
                               const std::vector<double>& background,
                               const PeakConfig& config, double wavelength_A) {
  std::vector<Peak> peaks;
  const size_t n = detection.size();
  if (n < 3 || x.size() != n) return peaks;

  // Пороги отсчитываются от максимума сигнала детекции.
  double maximum = detection[0];
  for (const double value : detection) maximum = std::max(maximum, value);
  const double height_threshold =
      (config.threshold_mode == "absolute") ? config.min_height_absolute
                                            : config.min_height_fraction * maximum;
  const double prominence_threshold = config.min_prominence_fraction * maximum;

  // Шум: по «сырому» сигналу и по сигналу детекции, оба — относительно фона.
  std::vector<double> raw_minus_background(y.size(), 0.0);
  for (size_t i = 0; i < y.size(); ++i) {
    raw_minus_background[i] = y[i] - (i < background.size() ? background[i] : 0.0);
  }
  std::vector<double> detection_minus_background(detection.size(), 0.0);
  for (size_t i = 0; i < detection.size(); ++i) {
    detection_minus_background[i] =
        detection[i] - (i < background.size() ? background[i] : 0.0);
  }
  const double noise_before = noiseSigmaMad(raw_minus_background);
  const double noise_after = noiseSigmaMad(detection_minus_background);

  // Отбор кандидатов: локальные максимумы не ниже порога высоты и с
  // значимостью не ниже порога значимости.
  const std::vector<int> maxima = findLocalMaxima(detection);
  std::vector<int> candidates;
  for (const int index : maxima) {
    if (detection[index] < height_threshold) continue;
    if (prominenceAt(detection, index) < prominence_threshold) continue;
    candidates.push_back(index);
  }

  // Фильтр по расстоянию: из близких пиков остаётся самый высокий.
  double step = 1.0;
  if (x.size() > 1) {
    std::vector<double> deltas;
    deltas.reserve(x.size() - 1);
    for (size_t i = 1; i < x.size(); ++i) deltas.push_back(x[i] - x[i - 1]);
    step = medianOf(deltas);
  }
  const int distance_points =
      std::max(1, static_cast<int>(std::lround(config.min_distance_deg / std::max(step, 1e-9))));
  std::vector<int> by_height = candidates;
  std::sort(by_height.begin(), by_height.end(), [&](int a, int b) {
    if (detection[a] != detection[b]) return detection[a] > detection[b];
    return a < b;
  });
  std::vector<int> kept;
  for (const int index : by_height) {
    bool close = false;
    for (const int other : kept) {
      if (std::abs(index - other) < distance_points) {
        close = true;
        break;
      }
    }
    if (!close) kept.push_back(index);
  }
  std::sort(kept.begin(), kept.end());

  for (const int index : kept) {
    Peak peak;
    peak.index = static_cast<int>(peaks.size());
    peak.two_theta_deg = x[index];
    peak.intensity = detection[index];
    peak.prominence = prominenceAt(detection, index);
    const HalfWidth width = halfHeightWidth(x, detection, index, peak.prominence);
    peak.fwhm_deg = width.fwhm;
    peak.left_base_two_theta_deg = width.left;
    peak.right_base_two_theta_deg = width.right;
    peak.d_A = braggD(peak.two_theta_deg, wavelength_A);
    if (index < static_cast<int>(y.size())) peak.intensity_raw = y[index];
    if (index < static_cast<int>(background.size())) peak.background = background[index];
    if (index < static_cast<int>(corrected.size())) {
      peak.intensity_corrected = corrected[index];
    }
    const double before_signal =
        peak.intensity_raw - peak.background;
    peak.snr_before = (noise_before > 0.0) ? before_signal / noise_before : 0.0;
    peak.snr_after = (noise_after > 0.0) ? peak.intensity / noise_after : 0.0;
    peaks.push_back(peak);
  }
  return peaks;
}

}  // namespace xrd
