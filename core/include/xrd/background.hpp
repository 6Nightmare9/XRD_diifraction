// Фон профиля: полином Лежандра, SNIP, ручные опорные точки.
#pragma once

#include <string>
#include <vector>

#include "xrd/profile.hpp"

namespace xrd {

/// Опорная точка ручного фона.
struct BackgroundAnchor {
  double two_theta_deg = 0.0;
  double intensity = 0.0;
};

/// Параметры расчёта фона.
struct BackgroundConfig {
  std::string method = "polynomial";   ///< polynomial | snip | manual
  int degree = 8;                      ///< степень полинома
  int iterations = 12;                 ///< итерации исключения пиков
  double exclude_sigma = 1.5;          ///< порог отбрасывания точек (в σ)
  int snip_iterations = 25;            ///< итерации SNIP
  double snip_window_deg = 1.0;        ///< окно SNIP, ° 2θ
  std::string interpolation = "pchip";  ///< linear | pchip | cubic
  std::string boundary = "clamp";       ///< clamp | extrapolate
};

/// Фон по полиному Лежандра с итеративным исключением пиков.
/// weights — веса точек (пусто → равные); исключаются точки выше подгонки.
std::vector<double> backgroundPolynomial(const std::vector<double>& x,
                                          const std::vector<double>& y,
                                          const std::vector<double>& weights,
                                          int degree, int iterations,
                                          double exclude_sigma);

/// Фон SNIP: нижняя огибающая сглаженного профиля.
std::vector<double> backgroundSnip(const std::vector<double>& x,
                                   const std::vector<double>& y, int iterations,
                                   double window_deg);

/// Фон по ручным опорным точкам (сплайн между ними).
/// anchors должны быть отсортированы по 2θ; при пустом списке фон нулевой.
std::vector<double> backgroundManual(const std::vector<double>& x,
                                     const std::vector<BackgroundAnchor>& anchors,
                                     const std::string& interpolation,
                                     const std::string& boundary);

/// Расчёт фона по конфигурации; method — имя метода.
std::vector<double> computeBackground(const std::vector<double>& x,
                                      const std::vector<double>& y,
                                      const std::vector<double>& weights,
                                      const BackgroundConfig& config,
                                      const std::vector<BackgroundAnchor>& anchors);

}  // namespace xrd
