/**
 * @file test_background.cpp
 * @brief Проверки расчёта фона.
 */

#include "test_main.hpp"

#include "xrd/background.hpp"

#include <cmath>
#include <vector>

namespace {

/// Синтетический профиль: плоский фон 100 и два гауссовых пика.
struct Curve {
  std::vector<double> x;
  std::vector<double> y;
};

Curve makeCurve() {
  Curve curve;
  for (int i = 0; i < 901; ++i) {
    const double x = 10.0 + 0.05 * i;
    const double g1 = 500.0 * std::exp(-std::pow((x - 30.0) / 0.15, 2.0));
    const double g2 = 300.0 * std::exp(-std::pow((x - 45.0) / 0.20, 2.0));
    curve.x.push_back(x);
    curve.y.push_back(100.0 + g1 + g2);
  }
  return curve;
}

}  // namespace

TEST(background_polynomial_follows_flat_level) {
  const Curve curve = makeCurve();
  std::vector<double> weights;
  const std::vector<double> bg =
      xrd::backgroundPolynomial(curve.x, curve.y, weights, 6, 12, 2.0);
  CHECK_EQ(bg.size(), curve.y.size());
  // В областях, свободных от пиков, фон должен быть близок к 100.
  double worst = 0.0;
  for (std::size_t i = 0; i < bg.size(); ++i) {
    const double distance = std::fabs(curve.x[i] - 30.0);
    const double distance2 = std::fabs(curve.x[i] - 45.0);
    if (distance < 1.0 || distance2 < 1.0) continue;
    worst = std::max(worst, std::fabs(bg[i] - 100.0));
  }
  CHECK(worst < 15.0);
}

TEST(background_polynomial_excludes_peaks) {
  const Curve curve = makeCurve();
  std::vector<double> weights;
  const std::vector<double> bg =
      xrd::backgroundPolynomial(curve.x, curve.y, weights, 6, 12, 2.0);
  // Под пиком фон не должен уходить далеко вверх: он остаётся около 100.
  std::size_t peak_index = 0;
  for (std::size_t i = 0; i < curve.x.size(); ++i) {
    if (std::fabs(curve.x[i] - 30.0) < 0.03) peak_index = i;
  }
  CHECK_NEAR(bg[peak_index], 100.0, 25.0);
}

TEST(background_manual_passes_through_anchors) {
  const Curve curve = makeCurve();
  std::vector<xrd::BackgroundAnchor> anchors;
  anchors.push_back({20.0, 95.0});
  anchors.push_back({40.0, 105.0});
  const std::vector<double> bg =
      xrd::backgroundManual(curve.x, anchors, "linear", "clamp");
  CHECK_EQ(bg.size(), curve.x.size());
  for (std::size_t i = 0; i < curve.x.size(); ++i) {
    if (std::fabs(curve.x[i] - 20.0) < 1e-9) CHECK_NEAR(bg[i], 95.0, 1e-9);
    if (std::fabs(curve.x[i] - 40.0) < 1e-9) CHECK_NEAR(bg[i], 105.0, 1e-9);
  }
}

TEST(background_manual_with_single_anchor_does_not_crash) {
    // Одна опорная точка: наклоны интерполяции не определены. Раньше здесь
    // читались элементы вне пустых векторов, и окно падало при первом
    // щелчке «Править опорные точки».
    const Curve curve = makeCurve();
    std::vector<xrd::BackgroundAnchor> anchors;
    anchors.push_back({30.0, 100.0});
    for (const std::string& interpolation : {"pchip", "cubic", "linear"}) {
        const std::vector<double> bg =
            xrd::backgroundManual(curve.x, anchors, interpolation, "clamp");
        CHECK_EQ(bg.size(), curve.x.size());
    }
    // Без опорных точек фон тоже должен считаться, а не падать.
    const std::vector<double> empty =
        xrd::backgroundManual(curve.x, {}, "pchip", "clamp");
    CHECK_EQ(empty.size(), curve.x.size());
}

TEST(background_snip_below_signal) {
  const Curve curve = makeCurve();
  std::vector<double> weights;
  xrd::BackgroundConfig config;
  config.method = "snip";
  config.snip_iterations = 15;
  config.snip_window_deg = 1.0;
  const std::vector<double> bg =
      xrd::computeBackground(curve.x, curve.y, weights, config, {});
  CHECK_EQ(bg.size(), curve.y.size());
  for (std::size_t i = 0; i < bg.size(); ++i) {
    CHECK(bg[i] <= curve.y[i] + 1e-9);
  }
}

TEST(background_compute_dispatches_manual_method) {
  const Curve curve = makeCurve();
  std::vector<xrd::BackgroundAnchor> anchors;
  anchors.push_back({10.0, 100.0});
  anchors.push_back({55.0, 100.0});
  xrd::BackgroundConfig config;
  config.method = "manual";
  config.interpolation = "linear";
  const std::vector<double> bg =
      xrd::computeBackground(curve.x, curve.y, {}, config, anchors);
  CHECK_EQ(bg.size(), curve.y.size());
  CHECK_NEAR(bg.front(), 100.0, 1e-9);
}
