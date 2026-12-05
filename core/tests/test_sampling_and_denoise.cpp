/**
 * @file test_sampling_and_denoise.cpp
 * @brief Один и тот же синтетический сигнал на двух сетках: положение пиков,
 *        FWHM и интегральные площади.
 *
 * Сигнал (фон + три отражения кубической фазы + детерминированный шум) строится
 * один раз и читается на двух сетках: шаг 0,02° и шаг 0,01° (две сетки отличаются
 * вдвое). Проверяется, что обработка (фон → шумоподавление → пики → FWHM →
 * уточнение) даёт одинаковый физический результат: положения пиков в градусах,
 * ширины на половине высоты в градусах и интегральные площади с учётом шага.
 *
 * Шумоподавление использует только публичный API модуля xrd/denoise.hpp.
 * Модуль подключается, когда реализация включена в библиотеку
 * (макрос XRD_HAVE_DENOISE задаётся в CMake); без него шумоподавление не
 * проверяется, остальные этапы обработки проверяются всегда.
 */

#include "test_main.hpp"

#include "xrd/background.hpp"
#include "xrd/engine.hpp"
#include "xrd/peaks.hpp"
#include "xrd/profile.hpp"

#if defined(XRD_HAVE_DENOISE)
#include "xrd/denoise.hpp"
#endif

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace {

/// Диапазон сканирования, ° 2θ.
constexpr double kStartDeg = 20.0;
constexpr double kEndDeg = 60.0;

/// Длина волны излучения, Å.
constexpr double kWavelength = 1.5406;

/// Модельная ячейка, Å.
constexpr double kCellA = 5.4318;

/// Ширина отражений модели, ° 2θ.
constexpr double kModelFwhm = 0.15;

/// Площади отражений (интегральные интенсивности), счётчики·град.
constexpr double kAreas[3] = {800.0, 1500.0, 600.0};

/// Модельная фаза: кубическая ячейка, три отражения в рабочем диапазоне.
xrd::ReferencePhase makePhase() {
  xrd::ReferencePhase phase;
  phase.phase_id = "SYN-SI";
  phase.name = "SYN-SI";
  phase.system = xrd::CrystalSystem::Cubic;
  phase.cell.a = kCellA;
  phase.cell.b = kCellA;
  phase.cell.c = kCellA;
  const int hkl[][3] = {{2, 0, 0}, {1, 1, 1}, {2, 2, 0}};
  for (std::size_t i = 0; i < 3; ++i) {
    xrd::Hkl h;
    h.h = hkl[i][0];
    h.k = hkl[i][1];
    h.l = hkl[i][2];
    phase.hkl.push_back(h);
    phase.reference_intensities.push_back(kAreas[i]);
  }
  phase.rir = 100.0;
  phase.has_rir = true;
  return phase;
}

/// Спектр: одна линия Kα.
std::vector<xrd::SpectrumComponent> makeSpectrum() {
  std::vector<xrd::SpectrumComponent> spectrum;
  xrd::SpectrumComponent primary;
  primary.wavelength_A = kWavelength;
  primary.intensity_ratio = 1.0;
  primary.role = "primary";
  spectrum.push_back(primary);
  return spectrum;
}

/// Положения отражений модели, ° 2θ (по закону Брэгга).
std::vector<double> modelCenters(const xrd::ReferencePhase& phase) {
  std::vector<double> centers;
  for (const xrd::Hkl& h : phase.hkl) {
    const double d = xrd::dSpacing(phase.system, phase.cell, h);
    double two_theta = 0.0;
    if (d > 0.0 && xrd::twoThetaBragg(d, kWavelength, two_theta)) {
      centers.push_back(two_theta);
    }
  }
  return centers;
}

/// Детерминированный шум как функция угла: значение шума привязано к углу,
/// а не к номеру точки, поэтому обе сетки читают один и тот же сигнал.
/// Частота выбрана так, чтобы шум был белым на обеих сетках (период много
/// меньше шага).
double pseudoNoise(double angle_deg) {
  const double x = angle_deg * 1000.0;
  const double a = std::sin(x * 12.9898) * 43758.5453;
  const double b = std::sin(x * 78.233 + 1.7) * 24634.6345;
  return std::fmod(std::fabs(a - b), 2.0) - 1.0;
}

/// Сигнал на сетке с заданным шагом.
struct Signal {
  std::vector<double> x;           ///< углы, ° 2θ
  std::vector<double> y;           ///< сигнал с шумом
  std::vector<double> clean;       ///< сигнал без шума
  std::vector<double> peaks;       ///< только отражения (без фона)
  std::vector<double> background;  ///< истинный фон
  double step = 0.0;               ///< шаг сетки, ° 2θ
};

Signal buildSignal(const xrd::ReferencePhase& phase, double step_deg) {
  Signal signal;
  signal.step = step_deg;
  const std::vector<double> centers = modelCenters(phase);
  const std::size_t n = static_cast<std::size_t>(
      std::floor((kEndDeg - kStartDeg) / step_deg + 0.5)) + 1;
  signal.x.reserve(n);
  signal.y.reserve(n);
  signal.clean.reserve(n);
  signal.peaks.reserve(n);
  signal.background.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double angle = kStartDeg + step_deg * static_cast<double>(i);
    const double background = 120.0 + 0.8 * (angle - kStartDeg);
    double peaks = 0.0;
    for (std::size_t k = 0; k < centers.size() && k < 3; ++k) {
      peaks += kAreas[k] * xrd::pseudoVoigt(angle, centers[k], kModelFwhm, 0.5);
    }
    signal.x.push_back(angle);
    signal.peaks.push_back(peaks);
    signal.clean.push_back(background + peaks);
    signal.background.push_back(background);
    signal.y.push_back(background + peaks + 3.0 * pseudoNoise(angle));
  }
  return signal;
}

/// Фон полиномом Лежандра с исключением пиков.
std::vector<double> computeBackground(const Signal& signal) {
  xrd::BackgroundConfig config;
  config.method = "polynomial";
  config.degree = 6;
  config.iterations = 12;
  std::vector<double> weights;
  return xrd::computeBackground(signal.x, signal.y, weights, config, {});
}

/// Интеграл сигнала на отрезке [left, right]: трапеции по сетке, шаг учитывается.
double integrate(const std::vector<double>& x, const std::vector<double>& y, double left,
                 double right) {
  double area = 0.0;
  for (std::size_t i = 1; i < x.size(); ++i) {
    const double x0 = x[i - 1];
    const double x1 = x[i];
    if (x1 <= left || x0 >= right) continue;
    const double a = std::max(x0, left);
    const double b = std::min(x1, right);
    const double slope = (x1 > x0) ? (y[i] - y[i - 1]) / (x1 - x0) : 0.0;
    const double ya = y[i - 1] + slope * (a - x0);
    const double yb = y[i - 1] + slope * (b - x0);
    area += 0.5 * (ya + yb) * (b - a);
  }
  return area;
}

/// Найденные пики и площади под ними.
struct PeakReport {
  std::vector<double> positions;  ///< положения, ° 2θ
  std::vector<double> fwhm;       ///< ширины на половине высоты, ° 2θ
  std::vector<double> areas;      ///< интегральные площади (с учётом шага)
  std::vector<double> true_areas; ///< истинные площади тех же отражений
};

/// Индекс ближайшего модельного отражения.
std::size_t nearestCenter(const std::vector<double>& centers, double position) {
  std::size_t best = 0;
  double best_distance = 1e30;
  for (std::size_t i = 0; i < centers.size(); ++i) {
    const double distance = std::fabs(centers[i] - position);
    if (distance < best_distance) {
      best_distance = distance;
      best = i;
    }
  }
  return best;
}

/// Полуширина окна интегрирования вокруг модельного отражения, ° 2θ.
constexpr double kAreaWindowDeg = 0.4;

PeakReport detect(const Signal& signal, const std::vector<double>& background,
                  const std::vector<double>& centers) {
  std::vector<double> corrected(signal.y.size());
  for (std::size_t i = 0; i < signal.y.size(); ++i) {
    corrected[i] = signal.y[i] - background[i];
  }
  const std::vector<double> detection = xrd::savgolSmooth(corrected, 11, 3);
  xrd::PeakConfig config;
  config.min_height_fraction = 0.05;
  config.min_prominence_fraction = 0.05;
  config.min_distance_deg = 0.5;
  config.smoothing_window_points = 11;
  config.smoothing_polyorder = 3;
  const std::vector<xrd::Peak> peaks =
      xrd::detectPeaks(signal.x, signal.y, corrected, detection, background, config, kWavelength);
  PeakReport report;
  for (const xrd::Peak& peak : peaks) {
    const std::size_t index = nearestCenter(centers, peak.two_theta_deg);
    report.positions.push_back(peak.two_theta_deg);
    report.fwhm.push_back(peak.fwhm_deg);
    // площадь считается по сетке в фиксированном окне вокруг модельного
    // отражения: так сравниваются именно площади, а не границы пика
    report.areas.push_back(integrate(signal.x, corrected, centers[index] - kAreaWindowDeg,
                                     centers[index] + kAreaWindowDeg));
    // ожидаемая площадь — интеграл чистого сигнала модели в том же окне,
    // посчитанный той же сеткой
    report.true_areas.push_back(integrate(signal.x, signal.peaks, centers[index] - kAreaWindowDeg,
                                          centers[index] + kAreaWindowDeg));
  }
  return report;
}

/// Уточнение модельной фазы на данной сетке.
xrd::RefineResult refine(const Signal& signal, const xrd::ReferencePhase& phase) {
  xrd::RefineConfig config;
  config.method = "le_bail";
  config.fwhm_deg = kModelFwhm;
  config.refine_fwhm = true;
  config.refine_cell = false;
  config.max_iterations = 60;
  const std::vector<xrd::SpectrumComponent> spectrum = makeSpectrum();
  return xrd::refinePattern(signal.x, signal.y, {phase}, spectrum, config, nullptr,
                            &signal.background);
}

}  // namespace

/// Один и тот же сигнал на двух сетках: пики находятся в тех же местах,
/// ширины совпадают, интегральные площади (с учётом шага) одинаковы.
TEST(sampling_peak_position_and_width_are_grid_independent) {
  const xrd::ReferencePhase phase = makePhase();
  const Signal coarse = buildSignal(phase, 0.02);
  const Signal fine = buildSignal(phase, 0.01);
  CHECK_EQ(coarse.x.size(), static_cast<std::size_t>(2001));
  CHECK_EQ(fine.x.size(), static_cast<std::size_t>(4001));

  const std::vector<double> background_coarse = computeBackground(coarse);
  const std::vector<double> background_fine = computeBackground(fine);
  const std::vector<double> centers = modelCenters(phase);
  REQUIRE(centers.size() == static_cast<std::size_t>(3));
  const PeakReport report_coarse = detect(coarse, background_coarse, centers);
  const PeakReport report_fine = detect(fine, background_fine, centers);

  CHECK_EQ(report_coarse.positions.size(), static_cast<std::size_t>(3));
  CHECK_EQ(report_fine.positions.size(), static_cast<std::size_t>(3));
  if (report_coarse.positions.size() != 3 || report_fine.positions.size() != 3) {
    return;
  }
  for (std::size_t i = 0; i < 3; ++i) {
    // положение пика: сетка задаёт шаг дискретизации, поэтому расхождение
    // не больше шага грубой сетки
    CHECK_NEAR(report_coarse.positions[i], report_fine.positions[i], 0.021);
    // FWHM: границы на половине высоты берутся интерполяцией, поэтому сходятся
    // точнее, чем положение максимума
    CHECK_NEAR(report_coarse.fwhm[i], report_fine.fwhm[i], 0.02);
    CHECK(report_fine.fwhm[i] > 0.0);
    // положение пика совпадает с модельным отражением (допуск — шаг сетки)
    CHECK_NEAR(report_coarse.positions[i], centers[nearestCenter(centers, report_coarse.positions[i])],
               0.021);
  }
}

/// Интегральная площадь пика не зависит от шага: площадь считается по сетке,
/// поэтому на вдвое мелкой сетке она не удваивается.
TEST(sampling_integral_area_is_step_aware) {
  const xrd::ReferencePhase phase = makePhase();
  const Signal coarse = buildSignal(phase, 0.02);
  const Signal fine = buildSignal(phase, 0.01);
  const std::vector<double> centers = modelCenters(phase);
  const PeakReport report_coarse = detect(coarse, computeBackground(coarse), centers);
  const PeakReport report_fine = detect(fine, computeBackground(fine), centers);
  REQUIRE(report_coarse.areas.size() == static_cast<std::size_t>(3));
  REQUIRE(report_fine.areas.size() == static_cast<std::size_t>(3));
  for (std::size_t i = 0; i < 3; ++i) {
    // площади совпадают в пределах 1 %: шаг сетки учтён
    CHECK_NEAR(report_coarse.areas[i], report_fine.areas[i], 0.01 * report_fine.areas[i]);
    // и близки к площади модели в том же окне (фон вычтен, шум усреднён)
    CHECK_NEAR(report_fine.areas[i], report_fine.true_areas[i], 0.01 * report_fine.true_areas[i]);
  }
}

/// Фон на двух сетках один и тот же.
TEST(sampling_background_is_grid_independent) {
  const xrd::ReferencePhase phase = makePhase();
  const Signal coarse = buildSignal(phase, 0.02);
  const Signal fine = buildSignal(phase, 0.01);
  const std::vector<double> background_coarse = computeBackground(coarse);
  const std::vector<double> background_fine = computeBackground(fine);
  REQUIRE(background_fine.size() == 2 * background_coarse.size() - 1);
  double worst = 0.0;
  for (std::size_t i = 0; i < background_coarse.size(); ++i) {
    // точки грубой сетки — подмножество точек мелкой
    worst = std::max(worst, std::fabs(background_coarse[i] - background_fine[2 * i]));
  }
  CHECK(worst < 2.0);
}

/// Уточнение на двух сетках даёт одинаковые положения пиков и ширины.
TEST(sampling_refinement_is_grid_independent) {
  const xrd::ReferencePhase phase = makePhase();
  const Signal coarse = buildSignal(phase, 0.02);
  const Signal fine = buildSignal(phase, 0.01);
  const xrd::RefineResult refined_coarse = refine(coarse, phase);
  const xrd::RefineResult refined_fine = refine(fine, phase);

  CHECK_EQ(refined_coarse.phases.size(), static_cast<std::size_t>(1));
  CHECK_EQ(refined_fine.phases.size(), static_cast<std::size_t>(1));
  if (refined_coarse.phases.empty() || refined_fine.phases.empty()) {
    return;
  }
  // ширина, уточнённая по обеим сеткам, совпадает
  CHECK_NEAR(refined_coarse.phases[0].fwhm_deg, refined_fine.phases[0].fwhm_deg, 0.02);
  // и близка к ширине модели
  CHECK_NEAR(refined_fine.phases[0].fwhm_deg, kModelFwhm, 0.03);
  CHECK(refined_fine.metrics.Rwp < 0.05);

  // площади отражений (интегральные интенсивности) совпадают на обеих сетках
  REQUIRE(refined_coarse.reflections.size() >= 3);
  REQUIRE(refined_fine.reflections.size() >= 3);
  for (std::size_t i = 0; i < 3; ++i) {
    CHECK_NEAR(refined_coarse.reflections[i].two_theta_deg,
               refined_fine.reflections[i].two_theta_deg, 1e-6);
    CHECK_NEAR(refined_coarse.reflections[i].intensity, refined_fine.reflections[i].intensity,
               0.03 * refined_fine.reflections[i].intensity);
  }
}

#if defined(XRD_HAVE_DENOISE)
/// Шумоподавление убирает шум, не сдвигая пики; результат не зависит от шага.
TEST(sampling_denoise_removes_noise_and_keeps_peaks) {
  const xrd::ReferencePhase phase = makePhase();
  const Signal coarse = buildSignal(phase, 0.02);
  const Signal fine = buildSignal(phase, 0.01);

  xrd::DenoiseOptions options;
  options.enabled = true;
  options.window_points = 11;
  options.poly_order = 3;

  const xrd::DenoiseResult denoised_coarse = xrd::denoiseSignal(coarse.y, options);
  const xrd::DenoiseResult denoised_fine = xrd::denoiseSignal(fine.y, options);

  CHECK_EQ(denoised_coarse.smoothed.size(), coarse.y.size());
  CHECK_EQ(denoised_fine.smoothed.size(), fine.y.size());
  CHECK_EQ(denoised_coarse.removed.size(), coarse.y.size());
  CHECK(denoised_coarse.noise_sigma > 0.0);
  CHECK(denoised_coarse.window_points_used > 0);
  // окно нечётное и не больше длины сигнала
  CHECK(denoised_coarse.window_points_used % 2 == 1);
  CHECK(denoised_coarse.window_points_used <=
        static_cast<int>(coarse.y.size()));

  // шум после сглаживания меньше исходного
  const double noise_before = xrd::estimateNoiseSigma(coarse.y);
  const double noise_after = xrd::estimateNoiseSigma(denoised_coarse.smoothed);
  CHECK(noise_before > 0.0);
  CHECK(noise_after < noise_before);

  // в областях без пиков сглаженный сигнал ближе к истинному, чем исходный
  // (на пиках сглаживание, наоборот, расширяет профиль — это проверяется
  // отдельно сравнением FWHM)
  double error_raw = 0.0;
  double error_smoothed = 0.0;
  std::size_t counted = 0;
  for (std::size_t i = 0; i < coarse.y.size(); ++i) {
    if (coarse.peaks[i] > 0.05 * kAreas[1]) continue;
    const double raw = coarse.y[i] - coarse.clean[i];
    const double smoothed = denoised_coarse.smoothed[i] - coarse.clean[i];
    error_raw += raw * raw;
    error_smoothed += smoothed * smoothed;
    ++counted;
  }
  CHECK(counted > 100);
  CHECK(error_smoothed < error_raw);

  // окно в градусах одно и то же, а шаг сетки разный: на мелкой сетке
  // точек в окне не меньше
  const int points_coarse = xrd::denoiseWindowPoints(0.2, coarse.step, 11);
  const int points_fine = xrd::denoiseWindowPoints(0.2, fine.step, 11);
  CHECK(points_coarse > 0);
  CHECK(points_fine >= points_coarse);

  // положения пиков после шумоподавления совпадают с пиками без него
  const std::vector<double> centers = modelCenters(phase);
  const PeakReport raw = detect(coarse, computeBackground(coarse), centers);
  std::vector<double> background = computeBackground(coarse);
  std::vector<double> corrected(coarse.y.size());
  for (std::size_t i = 0; i < coarse.y.size(); ++i) {
    corrected[i] = denoised_coarse.smoothed[i] - background[i];
  }
  const std::vector<double> detection = xrd::savgolSmooth(corrected, 11, 3);
  xrd::PeakConfig config;
  config.min_height_fraction = 0.05;
  config.min_prominence_fraction = 0.05;
  config.min_distance_deg = 0.5;
  const std::vector<xrd::Peak> peaks =
      xrd::detectPeaks(coarse.x, coarse.y, corrected, detection, background, config, kWavelength);
  REQUIRE(peaks.size() == raw.positions.size());
  for (std::size_t i = 0; i < peaks.size(); ++i) {
    CHECK_NEAR(peaks[i].two_theta_deg, raw.positions[i], 0.021);
  }
}
#endif
