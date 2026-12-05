// Самопроверка панели «Шумоподавление» без дисплея.
//
// Проверяется контракт панели:
//   * фактическое нечётное число точек окна для активного файла;
//   * кнопки «Оценить шум», «Предпросмотр», «Применить», «Сбросить»;
//   * исходные данные не меняются: «Применить» отдаёт результат сигналом
//     applied, «Сбросить» возвращает исходные данные;
//   * результат совпадает с расчётом ядра (xrd/denoise.hpp).
//
// Запуск (без дисплея):
//     QT_QPA_PLATFORM=offscreen xrdtoolkit-qt-selftest-denoise
//
// Возвращает 0, если все проверки пройдены, иначе — число неудачных проверок.

#include <QApplication>
#include <QLabel>
#include <QPushButton>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

#include "panels/denoise_panel.hpp"
#include "xrd/denoise.hpp"

namespace {

int g_failures = 0;

/// Проверка с печатью результата.
void check(bool condition, const std::string& what) {
  if (condition) {
    std::cout << "  [ок]    " << what << "\n";
  } else {
    std::cout << "  [СБОЙ]  " << what << "\n";
    ++g_failures;
  }
}

/// Модельный профиль: два гауссовых пика на равномерной сетке 0,02°.
xrd::Profile makeProfile() {
  xrd::Profile profile;
  profile.sample_id = "selftest";
  profile.source_kind = "text";
  const double from = 20.0;
  const double step = 0.02;
  const int count = 1001;
  profile.two_theta_deg.reserve(static_cast<std::size_t>(count));
  profile.intensity.reserve(static_cast<std::size_t>(count));
  for (int i = 0; i < count; ++i) {
    const double x = from + step * static_cast<double>(i);
    const double t1 = (x - 30.0) / 0.08;
    const double t2 = (x - 32.0) / 0.12;
    const double value = 120.0 + 3000.0 * std::exp(-0.5 * t1 * t1) +
                         800.0 * std::exp(-0.5 * t2 * t2) +
                         20.0 * std::sin(37.0 * x);
    profile.two_theta_deg.push_back(x);
    profile.intensity.push_back(value);
  }
  return profile;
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

int main(int argc, char** argv) {
  QApplication app(argc, argv);

  const xrd::Profile profile = makeProfile();
  const std::vector<double> original = profile.intensity;

  xrdqt::DenoisePanel panel;
  panel.setProfile(profile);

  // --- кнопки ---
  check(panel.findChild<QPushButton*>("denoiseEstimateButton") != nullptr,
        "есть кнопка «Оценить шум»");
  check(panel.findChild<QPushButton*>("denoisePreviewButton") != nullptr,
        "есть кнопка «Предпросмотр»");
  check(panel.findChild<QPushButton*>("denoiseApplyButton") != nullptr,
        "есть кнопка «Применить»");
  check(panel.findChild<QPushButton*>("denoiseResetButton") != nullptr,
        "есть кнопка «Сбросить»");

  // --- окно в точках для активного файла ---
  panel.setWindowWidthDeg(0.22);
  check(panel.stepDeg() > 0.0199 && panel.stepDeg() < 0.0201,
        "шаг сетки взят из профиля (0,02°)");
  check(panel.windowPointsUsed() == 11,
        "окно 0,22° при шаге 0,02° → 11 точек");
  panel.setWindowWidthDeg(0.30);
  check(panel.windowPointsUsed() == 15, "окно 0,30° при шаге 0,02° → 15 точек");
  panel.setWindowWidthDeg(0.22);

  // --- оценка шума ---
  const double sigma = panel.noiseSigma();
  check(std::fabs(sigma - xrd::estimateNoiseSigma(profile.intensity)) < 1e-12,
        "оценка шума панели совпадает с ядром");
  check(sigma > 0.0, "оценка шума положительна");
  panel.onEstimateNoise();
  const QLabel* noise_label = panel.findChild<QLabel*>("denoiseNoiseLabel");
  check(noise_label != nullptr && !noise_label->text().isEmpty(),
        "после «Оценить шум» показана оценка");

  // --- предпросмотр ---
  panel.onPreview();
  const xrd::DenoiseResult preview = panel.denoiseSignal();
  check(preview.smoothed.size() == profile.intensity.size(),
        "предпросмотр возвращает сигнал той же длины");
  check(preview.window_points_used == 11, "применено окно из 11 точек");
  check(maxDifference(original, profile.intensity) == 0.0,
        "исходные данные панель не меняет");

  // --- применение ---
  xrd::DenoiseResult applied_result;
  int applied_count = 0;
  QObject::connect(&panel, &xrdqt::DenoisePanel::applied,
                   [&applied_result, &applied_count](const xrd::DenoiseResult& result) {
                     applied_result = result;
                     ++applied_count;
                   });
  panel.onApply();
  check(applied_count == 1, "«Применить» отдаёт результат сигналом applied");
  check(applied_result.smoothed.size() == profile.intensity.size(),
        "applied отдаёт сглаженный сигнал");
  check(applied_result.window_points_used == 11, "applied содержит число точек окна");
  double worst = 0.0;
  for (std::size_t i = 0; i < original.size() && i < applied_result.removed.size(); ++i) {
    worst = std::max(worst, std::fabs(applied_result.removed[i] -
                                       (original[i] - applied_result.smoothed[i])));
  }
  check(worst < 1e-9, "removed = исходное − сглаженное");

  // --- результат совпадает с прямым расчётом ядра ---
  xrd::DenoiseOptions options;
  options.enabled = true;
  options.window_points = 11;
  options.poly_order = 3;
  const xrd::DenoiseResult direct = xrd::denoiseSignal(original, options);
  check(maxDifference(direct.smoothed, applied_result.smoothed) < 1e-12,
        "панель считает ровно то же, что ядро");

  // --- выключенное сглаживание ---
  panel.setFilteringEnabled(false);
  const xrd::DenoiseResult off = panel.denoiseSignal();
  check(maxDifference(off.smoothed, original) == 0.0,
        "при выключенном сглаживании сигнал не меняется");
  check(off.window_points_used == 0, "при выключенном сглаживании окно не применялось");
  panel.setFilteringEnabled(true);

  // --- сброс ---
  int reset_count = 0;
  QObject::connect(&panel, &xrdqt::DenoisePanel::reset,
                   [&reset_count]() { ++reset_count; });
  panel.onReset();
  check(reset_count == 1, "«Сбросить» возвращает исходные данные");
  check(maxDifference(original, profile.intensity) == 0.0,
        "после сброса исходные данные не изменены");

  std::cout << (g_failures == 0 ? "Панель «Шумоподавление»: все проверки пройдены\n"
                                : "Панель «Шумоподавление»: есть неудачные проверки\n");
  return g_failures;
}
