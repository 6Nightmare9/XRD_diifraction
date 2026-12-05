// Замер эффекта сглаживания Савицкого–Голэя на дифрактограммах.
//
// Инструмент печатает, как фильтр меняет измеряемые величины: ошибку
// определения центра пика, ширину на половине высоты и площадь. Фильтр берётся
// из ядра (xrd/denoise.hpp) — второй копии формулы в инструменте нет.
//
// Проверяются три случая (узкий пик, слабый пик, пара перекрывающихся пиков)
// на двух сетках — 0,02° и 0,01° — при ОДИНАКОВОЙ заданной угловой ширине
// окна. Каждый случай повторяется на нескольких реализациях шума: печатаются
// средние значения и разброс.
//
// Использование:
//     denoise_effect [ширина окна, ° 2θ] [порядок полинома] [σ шума, counts]
//
// Пример:
//     denoise_effect 0.22 3 50

#include "xrd/denoise.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {

/// Константа π (своя, чтобы не зависеть от M_PI).
constexpr double kPi = 3.14159265358979323846;

/// Генератор псевдослучайных чисел: замеры должны быть воспроизводимыми.
class Random {
 public:
  explicit Random(unsigned long long seed) : state_(seed) {}

  /// Равномерное распределение на [0; 1).
  double uniform() {
    state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
    const double unit =
        static_cast<double>((state_ >> 11) & ((1ULL << 53) - 1ULL));
    return unit / static_cast<double>(1ULL << 53);
  }

  /// Нормальное распределение (Бокс–Мюллер).
  double normal() {
    const double u1 = uniform() > 1e-12 ? uniform() : 1e-12;
    const double u2 = uniform();
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * kPi * u2);
  }

 private:
  unsigned long long state_;
};

/// Гауссов пик: FWHM → σ.
double sigmaFromFwhm(double fwhm_deg) { return fwhm_deg / 2.354820045030949; }

/// Один пик модели.
struct Peak {
  double center = 0.0;
  double fwhm = 0.0;
  double height = 0.0;
};

/// Модельный профиль: пики на равномерной сетке плюс линейный фон.
struct Model {
  std::vector<double> x;
  std::vector<double> clean;       ///< пики без фона и шума
  std::vector<double> background;  ///< линейный фон
};

/// Собирает профиль модели на сетке с заданным шагом.
Model buildModel(const std::vector<Peak>& peaks, double from_deg, double to_deg,
                 double step_deg) {
  Model model;
  const int count =
      static_cast<int>(std::lround((to_deg - from_deg) / step_deg)) + 1;
  model.x.reserve(static_cast<std::size_t>(count));
  for (int i = 0; i < count; ++i) {
    model.x.push_back(from_deg + step_deg * static_cast<double>(i));
  }
  model.clean.assign(model.x.size(), 0.0);
  model.background.assign(model.x.size(), 0.0);
  for (std::size_t i = 0; i < model.x.size(); ++i) {
    const double xx = model.x[i];
    double value = 0.0;
    for (const Peak& peak : peaks) {
      const double t = (xx - peak.center) / sigmaFromFwhm(peak.fwhm);
      value += peak.height * std::exp(-0.5 * t * t);
    }
    model.clean[i] = value;
    model.background[i] = 120.0 + 4.0 * (xx - 20.0);
  }
  return model;
}

/// Добавляет шум к профилю модели.
std::vector<double> addNoise(const Model& model, double sigma,
                              unsigned long long seed) {
  Random random(seed);
  std::vector<double> noisy = model.background;
  for (std::size_t i = 0; i < model.x.size(); ++i) {
    noisy[i] += model.clean[i] + sigma * random.normal();
  }
  return noisy;
}

/// Индекс точки, ближайшей к заданному углу.
int indexOfAngle(const std::vector<double>& x, double angle) {
  if (x.empty()) return 0;
  int best = 0;
  double best_distance = std::fabs(x[0] - angle);
  for (std::size_t i = 1; i < x.size(); ++i) {
    const double distance = std::fabs(x[i] - angle);
    if (distance < best_distance) {
      best_distance = distance;
      best = static_cast<int>(i);
    }
  }
  return best;
}

/// Индекс максимума рядом с модельным центром пика.
int findPeakIndex(const std::vector<double>& x, const std::vector<double>& y,
                  double center_model, double half_range_deg, double step_deg) {
  const int center = indexOfAngle(x, center_model);
  const int span = std::max(2, static_cast<int>(std::lround(half_range_deg / step_deg)));
  const int begin = std::max(0, center - span);
  const int end = std::min(static_cast<int>(y.size()), center + span + 1);
  int best = begin;
  for (int i = begin + 1; i < end; ++i) {
    if (y[i] > y[best]) best = i;
  }
  return best;
}

/// Центр максимума с параболической интерполяцией по трём точкам.
double peakCenter(const std::vector<double>& x, const std::vector<double>& y, int index) {
  if (index <= 0 || index + 1 >= static_cast<int>(y.size())) return x[index];
  const double left = y[index - 1];
  const double middle = y[index];
  const double right = y[index + 1];
  const double denominator = left - 2.0 * middle + right;
  if (denominator == 0.0) return x[index];
  const double shift = 0.5 * (left - right) / denominator;
  return x[index] + shift * (x[index + 1] - x[index]);
}

/// Линейный базис под пиком: средние по боковым участкам, соединённые прямой.
struct Baseline {
  double left_value = 0.0;
  double right_value = 0.0;
  double left_x = 0.0;
  double right_x = 0.0;
  bool valid = false;

  double at(double xx) const {
    if (!valid) return 0.0;
    const double span = right_x - left_x;
    if (span == 0.0) return left_value;
    const double t = (xx - left_x) / span;
    return left_value + t * (right_value - left_value);
  }
};

/// Базис по боковым участкам пика: слева от left_index и справа от
/// right_index, на расстоянии 1,2…2,0 FWHM от центра пика.
Baseline flankBaseline(const std::vector<double>& x, const std::vector<double>& y,
                       int left_index, int right_index, double fwhm_model,
                       double step_deg) {
  Baseline base;
  const int span =
      std::max(1, static_cast<int>(std::lround(0.4 * fwhm_model / step_deg)));
  const int gap =
      std::max(1, static_cast<int>(std::lround(1.2 * fwhm_model / step_deg)));
  const int n = static_cast<int>(y.size());
  const int left_begin = std::max(0, left_index - gap - span);
  const int left_end = std::max(left_begin + 1, left_index - gap);
  const int right_begin = std::min(n - 1, right_index + gap);
  const int right_end = std::min(n, right_index + gap + span + 1);
  if (left_end <= left_begin || right_end <= right_begin) return base;
  double left_sum = 0.0;
  for (int i = left_begin; i < left_end; ++i) left_sum += y[i];
  double right_sum = 0.0;
  for (int i = right_begin; i < right_end; ++i) right_sum += y[i];
  base.left_value = left_sum / static_cast<double>(left_end - left_begin);
  base.right_value = right_sum / static_cast<double>(right_end - right_begin);
  base.left_x = 0.5 * (x[left_begin] + x[left_end - 1]);
  base.right_x = 0.5 * (x[right_begin] + x[right_end - 1]);
  base.valid = true;
  return base;
}

/// Пересечение уровня слева от index (интерполяция по двум точкам).
bool crossingLeft(const std::vector<double>& x, const std::vector<double>& y, int index,
                  double level, double& position) {
  for (int i = index; i > 0; --i) {
    if (y[i] <= level && level <= y[i + 1]) {
      const double y0 = y[i];
      const double y1 = y[i + 1];
      position = (y1 == y0) ? x[i]
                            : x[i] + (level - y0) * (x[i + 1] - x[i]) / (y1 - y0);
      return true;
    }
  }
  return false;
}

/// Пересечение уровня справа от index (интерполяция по двум точкам).
bool crossingRight(const std::vector<double>& x, const std::vector<double>& y, int index,
                   double level, double& position) {
  const int n = static_cast<int>(y.size());
  for (int i = index; i + 1 < n; ++i) {
    if (y[i] >= level && level >= y[i + 1]) {
      const double y0 = y[i];
      const double y1 = y[i + 1];
      position = (y1 == y0) ? x[i]
                            : x[i] + (level - y0) * (x[i + 1] - x[i]) / (y1 - y0);
      return true;
    }
  }
  return false;
}

/// Ширина на половине высоты над базисом (для одного пика).
double halfHeightWidth(const std::vector<double>& x, const std::vector<double>& y,
                       int index, const Baseline& base) {
  const double top = y[index];
  const double level = base.at(x[index]) + 0.5 * (top - base.at(x[index]));
  double left = 0.0;
  double right = 0.0;
  if (!crossingLeft(x, y, index, level, left)) return 0.0;
  if (!crossingRight(x, y, index, level, right)) return 0.0;
  return right - left;
}

/// Площадь сигнала над базисом в интервале [from; to].
double areaAbove(const std::vector<double>& x, const std::vector<double>& y,
                 const Baseline& base, double from_deg, double to_deg) {
  double area = 0.0;
  for (std::size_t i = 1; i < x.size(); ++i) {
    const double x0 = x[i - 1];
    const double x1 = x[i];
    if (x1 < from_deg || x0 > to_deg) continue;
    const double y0 = y[i - 1] - base.at(x0);
    const double y1 = y[i] - base.at(x1);
    area += 0.5 * (y0 + y1) * (x1 - x0);
  }
  return area;
}

/// Уровень дна между двумя пиками над базисом.
double valleyAboveBase(const std::vector<double>& x, const std::vector<double>& y,
                       int first, int second, const Baseline& base) {
  double lowest = y[first] - base.at(x[first]);
  for (int i = first; i <= second; ++i) {
    lowest = std::min(lowest, y[i] - base.at(x[i]));
  }
  return lowest;
}

/// Накопление среднего и разброса по повторам.
struct Accumulator {
  int count = 0;
  double sum = 0.0;
  double sum_sq = 0.0;

  void add(double value) {
    ++count;
    sum += value;
    sum_sq += value * value;
  }

  double mean() const { return count > 0 ? sum / static_cast<double>(count) : 0.0; }

  /// Стандартное отклонение выборки.
  double deviation() const {
    if (count < 2) return 0.0;
    const double m = mean();
    const double variance = (sum_sq - static_cast<double>(count) * m * m) /
                           static_cast<double>(count - 1);
    return variance > 0.0 ? std::sqrt(variance) : 0.0;
  }
};

/// Выводит пару «до → после» с изменением в процентах.
void printMetric(const char* label, double before, double after, int decimals,
                 const char* unit) {
  const double change = (before != 0.0) ? 100.0 * (after - before) / before : 0.0;
  std::printf("  %-22s %10.*f → %10.*f   (%+8.2f %%)  %s\n", label, decimals, before,
              decimals, after, change, unit);
}

/// Сценарий замера.
struct Scenario {
  const char* name;
  std::vector<Peak> peaks;
  double fwhm_model;
  bool doublet;
  double search_range;  ///< половина окна поиска максимума, ° 2θ
};

/// Замер одного сценария на одной сетке.
void measureScenario(const Scenario& scenario, double step_deg, double window_deg,
                     int poly_order, double noise_sigma, int repeats) {
  const Model model = buildModel(scenario.peaks, 20.0, 40.0, step_deg);
  const int points = xrd::denoiseWindowPoints(window_deg, step_deg);
  const double spacing = model.x.size() > 1 ? model.x[1] - model.x[0] : step_deg;
  const std::size_t components = scenario.peaks.size();

  std::vector<Accumulator> error_before(components), error_after(components);
  std::vector<Accumulator> fwhm_before(components), fwhm_after(components);
  Accumulator area_before, area_after;
  Accumulator sigma_before, sigma_after;
  Accumulator valley_before, valley_after;
  Accumulator pair_fwhm_before, pair_fwhm_after;

  const double area_from = scenario.peaks.front().center - 1.5 * scenario.fwhm_model;
  const double area_to = scenario.doublet
                             ? scenario.peaks.back().center + 1.5 * scenario.fwhm_model
                             : scenario.peaks.front().center + 1.5 * scenario.fwhm_model;

  // Эталонные величины модели (без шума и фона): с собственным базисом.
  const Baseline base_model = flankBaseline(
      model.x, model.clean, indexOfAngle(model.x, scenario.peaks.front().center),
      indexOfAngle(model.x, scenario.peaks.back().center), scenario.fwhm_model, spacing);
  const double model_fwhm =
      halfHeightWidth(model.x, model.clean,
                      findPeakIndex(model.x, model.clean, scenario.peaks.front().center,
                                    scenario.search_range, spacing),
                      base_model);
  const double model_area = areaAbove(model.x, model.clean, base_model, area_from, area_to);
  const double model_valley =
      valleyAboveBase(model.x, model.clean, indexOfAngle(model.x, scenario.peaks.front().center),
                      indexOfAngle(model.x, scenario.peaks.back().center), base_model);

  for (int repeat = 0; repeat < repeats; ++repeat) {
    const std::vector<double> noisy =
        addNoise(model, noise_sigma,
                 20240600ULL + static_cast<unsigned long long>(repeat));
    xrd::DenoiseOptions options;
    options.enabled = true;
    options.window_points = points;
    options.poly_order = poly_order;
    const xrd::DenoiseResult result = xrd::denoiseSignal(noisy, options);

    std::vector<int> index_before(components), index_after(components);
    for (std::size_t c = 0; c < components; ++c) {
      index_before[c] =
          findPeakIndex(model.x, noisy, scenario.peaks[c].center, scenario.search_range, spacing);
      index_after[c] = findPeakIndex(model.x, result.smoothed, scenario.peaks[c].center,
                                     scenario.search_range, spacing);
      const double center_before = peakCenter(model.x, noisy, index_before[c]);
      const double center_after = peakCenter(model.x, result.smoothed, index_after[c]);
      error_before[c].add(center_before - scenario.peaks[c].center);
      error_after[c].add(center_after - scenario.peaks[c].center);
      const Baseline base_before =
          flankBaseline(model.x, noisy, index_before[c], index_before[c], scenario.fwhm_model,
                        spacing);
      const Baseline base_after = flankBaseline(model.x, result.smoothed, index_after[c],
                                                index_after[c], scenario.fwhm_model, spacing);
      fwhm_before[c].add(halfHeightWidth(model.x, noisy, index_before[c], base_before));
      fwhm_after[c].add(halfHeightWidth(model.x, result.smoothed, index_after[c], base_after));
    }

    // Общий базис пары: боковые участки от краёв до краёв.
    const Baseline base_pair_before =
        flankBaseline(model.x, noisy, index_before.front(), index_before.back(),
                      scenario.fwhm_model, spacing);
    const Baseline base_pair_after =
        flankBaseline(model.x, result.smoothed, index_after.front(), index_after.back(),
                      scenario.fwhm_model, spacing);
    area_before.add(areaAbove(model.x, noisy, base_pair_before, area_from, area_to));
    area_after.add(areaAbove(model.x, result.smoothed, base_pair_after, area_from, area_to));

    if (scenario.doublet) {
      const double top_before = std::max(noisy[index_before[0]], noisy[index_before[1]]);
      const double level_before = base_pair_before.at(model.x[index_before[0]]) +
                                  0.5 * (top_before - base_pair_before.at(model.x[index_before[0]]));
      double left = 0.0;
      double right = 0.0;
      if (crossingLeft(model.x, noisy, index_before[0], level_before, left) &&
          crossingRight(model.x, noisy, index_before[1], level_before, right)) {
        pair_fwhm_before.add(right - left);
      }
      const double top_after =
          std::max(result.smoothed[index_after[0]], result.smoothed[index_after[1]]);
      const double level_after = base_pair_after.at(model.x[index_after[0]]) +
                                 0.5 * (top_after - base_pair_after.at(model.x[index_after[0]]));
      if (crossingLeft(model.x, result.smoothed, index_after[0], level_after, left) &&
          crossingRight(model.x, result.smoothed, index_after[1], level_after, right)) {
        pair_fwhm_after.add(right - left);
      }
      valley_before.add(
          valleyAboveBase(model.x, noisy, index_before[0], index_before[1], base_pair_before));
      valley_after.add(valleyAboveBase(model.x, result.smoothed, index_after[0], index_after[1],
                                       base_pair_after));
    }

    sigma_before.add(xrd::estimateNoiseSigma(noisy));
    sigma_after.add(xrd::estimateNoiseSigma(result.smoothed));
  }

  std::printf("\n%s\n", scenario.name);
  std::printf("  сетка: шаг %.3f°, точек %zu; окно %.3f° → %d точек, порядок %d\n", step_deg,
              model.x.size(), window_deg, points, poly_order);
  for (std::size_t c = 0; c < components; ++c) {
    std::printf(
        "  центр %zu (истинный %.4f°): до %+.4f° ± %.4f° → после %+.4f° ± %.4f°  "
        "(сдвиг %+.4f°)\n",
        c + 1, scenario.peaks[c].center, error_before[c].mean(), error_before[c].deviation(),
        error_after[c].mean(), error_after[c].deviation(),
        error_after[c].mean() - error_before[c].mean());
  }
  printMetric("FWHM пика", fwhm_before[0].mean(), fwhm_after[0].mean(), 4, "°");
  printMetric("площадь", area_before.mean(), area_after.mean(), 3, "counts·°");
  std::printf("  %-22s %10.4f  (FWHM модели, %.4f°)\n", "площадь модели", model_area,
              model_fwhm);
  if (scenario.doublet) {
    printMetric("FWHM пары", pair_fwhm_before.mean(), pair_fwhm_after.mean(), 4, "°");
    std::printf("  %-22s %10.2f → %10.2f counts  (модель %.2f)\n", "дно седловины",
                valley_before.mean(), valley_after.mean(), model_valley);
  }
  std::printf("  %-22s %10.3f → %10.3f counts  (подавление в %.1f раза)\n", "шум σ",
              sigma_before.mean(), sigma_after.mean(),
              sigma_before.mean() > 0.0 ? sigma_before.mean() / std::max(sigma_after.mean(), 1e-9) : 0.0);
}

}  // namespace

int main(int argc, char** argv) {
  double window_deg = 0.22;
  int poly_order = 3;
  double noise_sigma = 50.0;
  if (argc > 1) window_deg = std::atof(argv[1]);
  if (argc > 2) poly_order = std::atoi(argv[2]);
  if (argc > 3) noise_sigma = std::atof(argv[3]);
  const int repeats = 20;

  const Scenario narrow{"Узкий пик: FWHM 0,080°, высота 5000 counts",
                        {{30.0, 0.08, 5000.0}}, 0.08, false, 0.25};
  const Scenario weak{"Слабый пик: FWHM 0,120°, высота 200 counts (SNR ≈ 4)",
                      {{30.0, 0.12, 200.0}}, 0.12, false, 0.25};
  const Scenario doublet{
      "Пара перекрывающихся пиков: 30,000° и 30,250°, FWHM 0,120°",
      {{30.0, 0.12, 3000.0}, {30.25, 0.12, 2500.0}}, 0.12, true, 0.10};

  std::printf(
      "Шумоподавление: замер эффекта фильтра (окно %.3f°, порядок %d, σ шума %.1f "
      "counts, повторов %d)\n",
      window_deg, poly_order, noise_sigma, repeats);

  for (const double step : {0.02, 0.01}) {
    measureScenario(narrow, step, window_deg, poly_order, noise_sigma, repeats);
    measureScenario(weak, step, window_deg, poly_order, noise_sigma, repeats);
    measureScenario(doublet, step, window_deg, poly_order, noise_sigma, repeats);
  }
  return 0;
}
