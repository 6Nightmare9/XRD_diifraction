/**
 * @file test_peaks.cpp
 * @brief Проверки поиска пиков и ширины на половине высоты.
 */

#include "test_main.hpp"

#include "xrd/peaks.hpp"

#include <cmath>
#include <vector>

namespace {

/// Число пи (своя константа, чтобы не зависеть от M_PI).
constexpr double kPi = 3.14159265358979323846;


/// Синтетический профиль с двумя гауссовыми пиками.
struct Curve {
  std::vector<double> x;
  std::vector<double> y;
};

Curve makeCurve() {
  Curve curve;
  for (int i = 0; i < 2001; ++i) {
    const double x = 10.0 + 0.02 * i;
    // Гауссовы пики в стандартной форме exp(−t² / 2σ²): FWHM = 2,3548·σ.
    const double g1 = 1000.0 * std::exp(-0.5 * std::pow((x - 30.0) / 0.12, 2.0));
    const double g2 = 500.0 * std::exp(-0.5 * std::pow((x - 42.0) / 0.18, 2.0));
    curve.x.push_back(x);
    curve.y.push_back(50.0 + g1 + g2);
  }
  return curve;
}

}  // namespace

TEST(peaks_detect_known_positions) {
  const Curve curve = makeCurve();
  std::vector<double> background(curve.x.size(), 50.0);
  std::vector<double> corrected(curve.y.size(), 0.0);
  for (std::size_t i = 0; i < corrected.size(); ++i) {
    corrected[i] = curve.y[i] - background[i];
  }
  xrd::PeakConfig config;
  config.smoothing_window_points = 11;
  config.smoothing_polyorder = 3;
  config.min_height_fraction = 0.05;
  config.min_prominence_fraction = 0.05;
  config.min_distance_deg = 0.5;
  // Ширину проверяем на несглаженном сигнале: сглаживание Савицкого–Голэя
  // при σ = 0.12° заметно сужает пик (окно 0.22°).
  const std::vector<double> detection = curve.y;
  const std::vector<xrd::Peak> peaks = xrd::detectPeaks(
      curve.x, curve.y, corrected, detection, background, config, 1.54184);

  CHECK_EQ(peaks.size(), static_cast<std::size_t>(2));
  if (peaks.size() != 2) return;
  CHECK_NEAR(peaks[0].two_theta_deg, 30.0, 0.03);
  CHECK_NEAR(peaks[1].two_theta_deg, 42.0, 0.03);
  CHECK(peaks[0].intensity > peaks[1].intensity);
  CHECK(peaks[0].prominence > 0.0);
  CHECK(peaks[0].fwhm_deg > 0.0);
  // FWHM гауссиана с sigma=0.12 по оси 2θ: 2.355·sigma ≈ 0.283°
  CHECK_NEAR(peaks[0].fwhm_deg, 2.3548 * 0.12, 0.06);
  // Межплоскостное расстояние для λ=1.54184 при 2θ=30°
  CHECK_NEAR(peaks[0].d_A, 1.54184 / (2.0 * std::sin(15.0 * kPi / 180.0)), 1e-3);
}

TEST(peaks_reports_noise_level) {
  const Curve curve = makeCurve();
  std::vector<double> background(curve.x.size(), 50.0);
  std::vector<double> corrected(curve.y.size(), 0.0);
  for (std::size_t i = 0; i < corrected.size(); ++i) {
    corrected[i] = curve.y[i] - background[i];
  }
  // Добавляем детерминированный шум, чтобы оценивать отношение сигнал/шум.
  Curve noisy = makeCurve();
  for (std::size_t i = 0; i < noisy.y.size(); ++i) {
    const double phase = 0.37 * static_cast<double>(i);
    noisy.y[i] += 2.0 * std::sin(phase) + 1.0 * std::sin(3.1 * phase);
  }
  std::vector<double> noisy_corrected(noisy.y.size(), 0.0);
  for (std::size_t i = 0; i < noisy_corrected.size(); ++i) {
    noisy_corrected[i] = noisy.y[i] - background[i];
  }
  xrd::PeakConfig config;
  const std::vector<double> detection = noisy.y;
  const std::vector<xrd::Peak> peaks = xrd::detectPeaks(
      noisy.x, noisy.y, noisy_corrected, detection, background, config, 1.54184);
  CHECK(!peaks.empty());
  for (const xrd::Peak& peak : peaks) {
    CHECK(peak.snr_after > 0.0);
    CHECK(peak.intensity_raw > 0.0);
    CHECK_NEAR(peak.background, 50.0, 1e-9);
  }
}

TEST(noise_sigma_of_constant_signal_is_zero) {
  const std::vector<double> flat(100, 7.0);
  CHECK_NEAR(xrd::noiseSigmaMad(flat), 0.0, 1e-12);
}

TEST(savgol_preserves_constant_signal) {
  const std::vector<double> flat(100, 3.0);
  const std::vector<double> smoothed = xrd::savgolSmooth(flat, 11, 3);
  CHECK_EQ(smoothed.size(), flat.size());
  for (const double value : smoothed) CHECK_NEAR(value, 3.0, 1e-9);
}
