// Проверка падения ядра при одной опорной точке фона (метод manual).
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "xrd/background.hpp"

int main(int argc, char** argv) {
  const std::string kind = (argc > 1) ? argv[1] : "pchip";
  std::vector<double> x;
  std::vector<double> y;
  for (int i = 0; i < 50; ++i) {
    x.push_back(5.0 + 0.02 * i);
    y.push_back(100.0 + 10.0 * std::sin(i * 0.3));
  }
  xrd::BackgroundConfig config;
  config.method = "manual";
  config.interpolation = kind;
  xrd::BackgroundAnchor anchor;
  anchor.two_theta_deg = 20.0;
  anchor.intensity = 150.0;
  std::vector<xrd::BackgroundAnchor> anchors{anchor};
  std::printf("интерполяция: %s, опорных точек: 1 — считаю фон...\n", kind.c_str());
  std::fflush(stdout);
  const std::vector<double> background =
      xrd::computeBackground(x, y, std::vector<double>(), config, anchors);
  std::printf("фон посчитан, точек: %zu, первое значение: %f\n", background.size(),
              background.empty() ? 0.0 : background.front());
  return 0;
}