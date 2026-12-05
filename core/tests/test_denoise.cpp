/**
 * @file test_denoise.cpp
 * @brief Проверки шумоподавления: пересчёт окна из градусов 2θ в точки,
 *        оценку шума и сглаживание Савицкого–Голэя.
 */

#include "test_main.hpp"

#include "xrd/denoise.hpp"
#include "xrd/peaks.hpp"

#include <cmath>
#include <cstdint>
#include <vector>

namespace {

/// Генератор псевдослучайных чисел: проверки должны быть воспроизводимыми.
class Random {
 public:
  explicit Random(std::uint64_t seed) : state_(seed) {}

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
    return std::sqrt(-2.0 * std::log(u1)) *
           std::cos(2.0 * 3.14159265358979323846 * u2);
  }

 private:
  std::uint64_t state_;
};

/// Гауссов пик на равномерной сетке: значение в точке i.
double gaussian(int i, double center, double sigma, double height) {
  const double t = (static_cast<double>(i) - center) / sigma;
  return height * std::exp(-0.5 * t * t);
}

/// Максимальное отклонение двух рядов.
double maxDifference(const std::vector<double>& a, const std::vector<double>& b) {
  double worst = 0.0;
  const std::size_t n = std::min(a.size(), b.size());
  for (std::size_t i = 0; i < n; ++i) {
    worst = std::max(worst, std::fabs(a[i] - b[i]));
  }
  return worst;
}

}  // namespace

TEST(denoise_window_points_from_degrees) {
  // 0,22° при шаге 0,02° → 11 точек; та же ширина при шаге 0,01° → 23.
  CHECK_EQ(xrd::denoiseWindowPoints(0.22, 0.02), 11);
  CHECK_EQ(xrd::denoiseWindowPoints(0.22, 0.01), 23);
  CHECK_EQ(xrd::denoiseWindowPoints(0.30, 0.02), 15);
}

TEST(denoise_window_points_even_rounds_up) {
  // Чётное число точек округляется вверх до нечётного: окно не уже заданного.
  CHECK_EQ(xrd::denoiseWindowPoints(0.20, 0.02), 11);
  CHECK_EQ(xrd::denoiseWindowPoints(0.21, 0.02), 11);
  // Ровно половина между двумя числами (9,5) — берётся большее: окно шире,
  // а не уже заданной угловой ширины.
  CHECK_EQ(xrd::denoiseWindowPoints(0.19, 0.02), 11);
  CHECK_EQ(xrd::denoiseWindowPoints(0.18, 0.02), 9);
  // Минимум — три точки.
  CHECK_EQ(xrd::denoiseWindowPoints(0.001, 0.02), 3);
}

TEST(denoise_window_points_fallback) {
  // Без угловой ширины или без шага берётся запрошенное число точек.
  CHECK_EQ(xrd::denoiseWindowPoints(0.0, 0.02), 11);
  CHECK_EQ(xrd::denoiseWindowPoints(0.22, 0.0), 11);
  CHECK_EQ(xrd::denoiseWindowPoints(0.0, 0.0, 10), 11);
  CHECK_EQ(xrd::denoiseWindowPoints(0.0, 0.0, 1), 3);
}

TEST(denoise_noise_sigma_on_constant_signal) {
  const std::vector<double> signal(200, 42.0);
  CHECK_NEAR(xrd::estimateNoiseSigma(signal), 0.0, 1e-12);
}

TEST(denoise_noise_sigma_on_white_noise) {
  Random random(20240601ULL);
  std::vector<double> signal(4000);
  for (double& value : signal) value = 100.0 + 50.0 * random.normal();
  const double sigma = xrd::estimateNoiseSigma(signal);
  // Оценка по разностям: 1,4826·MAD(Δy)/√2 ≈ σ.
  CHECK(sigma > 40.0);
  CHECK(sigma < 60.0);
}

TEST(denoise_noise_sigma_ignores_peak) {
  Random random(20240602ULL);
  std::vector<double> signal(2000);
  for (std::size_t i = 0; i < signal.size(); ++i) {
    signal[i] = 50.0 * random.normal() + gaussian(static_cast<int>(i), 1000.0, 40.0, 5000.0);
  }
  const double sigma = xrd::estimateNoiseSigma(signal);
  // Пик высотой 5000 counts не должен завышать оценку шума.
  CHECK(sigma < 100.0);
}

TEST(denoise_savgol_reproduces_polynomial) {
  // Полином степени ниже порядка воспроизводится точно — в том числе на краях.
  std::vector<double> signal(500);
  for (std::size_t i = 0; i < signal.size(); ++i) {
    const double t = static_cast<double>(i);
    signal[i] = 3.0 - 0.5 * t + 0.25 * t * t;
  }
  const std::vector<double> smoothed = xrd::savitzkyGolay(signal, 11, 3);
  CHECK(maxDifference(signal, smoothed) < 1e-6);
}

TEST(denoise_savgol_even_window_becomes_odd) {
  std::vector<double> signal(300);
  for (std::size_t i = 0; i < signal.size(); ++i) {
    signal[i] = std::sin(0.05 * static_cast<double>(i));
  }
  const std::vector<double> a = xrd::savitzkyGolay(signal, 10, 3);
  const std::vector<double> b = xrd::savitzkyGolay(signal, 11, 3);
  CHECK(maxDifference(a, b) < 1e-12);
}

TEST(denoise_savgol_reduces_noise) {
  Random random(20240603ULL);
  std::vector<double> signal(4000);
  for (double& value : signal) value = 100.0 + 50.0 * random.normal();
  const std::vector<double> smoothed = xrd::savitzkyGolay(signal, 11, 3);
  const double before = xrd::estimateNoiseSigma(signal);
  const double after = xrd::estimateNoiseSigma(smoothed);
  CHECK(before > 40.0);
  CHECK(after < 0.6 * before);
}

TEST(denoise_signal_disabled_keeps_data) {
  Random random(20240604ULL);
  std::vector<double> signal(500);
  for (double& value : signal) value = 100.0 + 50.0 * random.normal();
  xrd::DenoiseOptions options;
  options.enabled = false;
  const xrd::DenoiseResult result = xrd::denoiseSignal(signal, options);
  CHECK_EQ(result.smoothed.size(), signal.size());
  CHECK(maxDifference(result.smoothed, signal) == 0.0);
  CHECK_EQ(result.window_points_used, 0);
  CHECK(result.noise_sigma > 0.0);
}

TEST(denoise_signal_reports_removed_part) {
  Random random(20240605ULL);
  std::vector<double> signal(1000);
  for (double& value : signal) value = 100.0 + 50.0 * random.normal();
  xrd::DenoiseOptions options;
  options.window_points = 11;
  options.poly_order = 3;
  const xrd::DenoiseResult result = xrd::denoiseSignal(signal, options);
  CHECK_EQ(result.smoothed.size(), signal.size());
  CHECK_EQ(result.removed.size(), signal.size());
  CHECK_EQ(result.window_points_used, 11);
  CHECK(result.noise_sigma > 0.0);
  double worst = 0.0;
  for (std::size_t i = 0; i < signal.size(); ++i) {
    worst = std::max(worst, std::fabs(result.removed[i] -
                                       (signal[i] - result.smoothed[i])));
  }
  CHECK(worst < 1e-9);
  // Исходный сигнал не меняется.
  CHECK(xrd::estimateNoiseSigma(signal) > 0.0);
}

TEST(denoise_savgol_matches_peaks_smoothing) {
  // Формула пока продублирована в core/src/peaks.cpp (xrd::savgolSmooth).
  // Проверка следит за совпадением: после переноса peaks.cpp на
  // xrd::savitzkyGolay результат не изменится.
  Random random(20240606ULL);
  std::vector<double> signal(2000);
  for (std::size_t i = 0; i < signal.size(); ++i) {
    signal[i] = 100.0 + 20.0 * random.normal() +
                gaussian(static_cast<int>(i), 900.0, 35.0, 3000.0);
  }
  const std::vector<double> a = xrd::savitzkyGolay(signal, 11, 3);
  const std::vector<double> b = xrd::savgolSmooth(signal, 11, 3);
  CHECK(maxDifference(a, b) < 1e-6);
}
