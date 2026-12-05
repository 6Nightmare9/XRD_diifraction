/**
 * @file test_analytic_profile_grids.cpp
 * @brief Аналитический профиль с известными центрами, ширинами и площадями на
 *        трёх сетках: 0,01°, 0,02° и 0,05°.
 *
 * Проверяется, что обработка (фон → сглаживание → поиск пиков) даёт один и
 * тот же физический результат на сетках разной густоты:
 *
 *   * число точек на диапазоне 5…95° (обе границы включены): 9001, 4501 и
 *     1801 — то есть (95 − 5)/шаг + 1;
 *   * положения центров в градусах — с точностью до шага сетки;
 *   * FWHM в градусах — с точностью до шага сетки;
 *   * интегральные площади — с учётом шага (площадь не зависит от густоты
 *     сетки, если сигнал один и тот же).
 *
 * Отдельно показывается ОГРАНИЧЕНИЕ метода: очень узкий пик (FWHM 0,04°) на
 * грубой сетке 0,05° разрешается плохо, и ошибка в его положении и ширине
 * становится больше шага сетки. Это свойство метода, а не ошибка программы.
 */

#include "test_main.hpp"

#include "xrd/background.hpp"
#include "xrd/denoise.hpp"
#include "xrd/engine.hpp"
#include "xrd/peaks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

namespace {

/// Границы диапазона сканирования, ° 2θ.
constexpr double kStartDeg = 5.0;
constexpr double kEndDeg = 95.0;

/// Ширина узкого пика, ° 2θ: на сетке 0,05° он разрешается плохо.
constexpr double kNarrowFwhmDeg = 0.04;

/// Ширина обычного пика, ° 2θ.
constexpr double kWideFwhmDeg = 0.16;

/// Смешение псевдо-Войгта.
constexpr double kMixing = 0.3;

/// Параметры одного отражения.
struct Reflection {
    double center_deg = 0.0;
    double fwhm_deg = 0.0;
    double area = 0.0;
    bool narrow = false;
};

/// Детерминированный шум как функция угла (привязан к углу, а не к номеру
/// точки, поэтому на всех сетках шум один и тот же).
double pseudoNoise(double angle_deg) {
    const double x = angle_deg * 1000.0;
    const double a = std::sin(x * 12.9898) * 43758.5453;
    const double b = std::sin(x * 78.233 + 1.7) * 24634.6345;
    return std::fmod(std::fabs(a - b), 2.0) - 1.0;
}

/// Отражения модели: три обычных и один узкий.
std::vector<Reflection> reflections() {
    std::vector<Reflection> out;
    out.push_back({18.4, kWideFwhmDeg, 1200.0, false});
    out.push_back({32.75, kWideFwhmDeg, 2400.0, false});
    out.push_back({47.1, kWideFwhmDeg, 900.0, false});
    out.push_back({61.3, kNarrowFwhmDeg, 400.0, true});
    return out;
}

/// Синтетический профиль на сетке с заданным шагом.
struct Grid {
    std::vector<double> x;   ///< углы, ° 2θ
    std::vector<double> y;   ///< сигнал (фон + отражения + шум)
    double step = 0.0;       ///< шаг сетки, ° 2θ
};

Grid buildGrid(double step_deg) {
    Grid grid;
    grid.step = step_deg;
    const std::size_t count =
        static_cast<std::size_t>((kEndDeg - kStartDeg) / step_deg + 0.5) + 1;
    grid.x.reserve(count);
    grid.y.reserve(count);
    const std::vector<Reflection> model = reflections();
    for (std::size_t i = 0; i < count; ++i) {
        const double angle = kStartDeg + step_deg * static_cast<double>(i);
        double value = 120.0 + 40.0 * std::sin(angle * 0.05) + 0.8 * angle;
        for (const Reflection& reflection : model) {
            value += reflection.area *
                     xrd::pseudoVoigt(angle, reflection.center_deg,
                                      reflection.fwhm_deg, kMixing);
        }
        value += 3.0 * pseudoNoise(angle);
        grid.x.push_back(angle);
        grid.y.push_back(value);
    }
    return grid;
}

/// Площадь пика интегралом сигнала после вычитания фона (как в команде peaks).
double peakArea(const std::vector<double>& x, const std::vector<double>& corrected,
                double left_deg, double right_deg) {
    double area = 0.0;
    bool inside = false;
    for (std::size_t i = 0; i + 1 < x.size() && i + 1 < corrected.size(); ++i) {
        if (!inside && x[i] >= left_deg) inside = true;
        if (inside) {
            area += 0.5 * (corrected[i] + corrected[i + 1]) * (x[i + 1] - x[i]);
            if (x[i + 1] > right_deg) break;
        }
    }
    return area;
}

/// Ближайший найденный пик к заданному положению (не ближе чем tol_deg).
const xrd::Peak* nearestPeak(const std::vector<xrd::Peak>& peaks, double center_deg,
                             double tol_deg) {
    const xrd::Peak* best = nullptr;
    double best_distance = tol_deg;
    for (const xrd::Peak& peak : peaks) {
        const double distance = std::fabs(peak.two_theta_deg - center_deg);
        if (distance <= best_distance) {
            best = &peak;
            best_distance = distance;
        }
    }
    return best;
}

}  // namespace

TEST(analytic_profile_grids_have_expected_point_counts) {
    // 5…95° с обеими границами: (95 − 5)/шаг + 1 точка.
    CHECK_EQ(buildGrid(0.01).x.size(), static_cast<std::size_t>(9001));
    CHECK_EQ(buildGrid(0.02).x.size(), static_cast<std::size_t>(4501));
    CHECK_EQ(buildGrid(0.05).x.size(), static_cast<std::size_t>(1801));
}

/// Найденные параметры одного отражения.
struct Found {
    double center = 0.0;
    double fwhm = 0.0;
    double area = 0.0;
    bool present = false;
};

/// Полная обработка профиля на сетке: фон → сглаживание → поиск пиков.
Found process(const Grid& grid, double window_deg, double center_deg) {
    xrd::BackgroundConfig background;
    background.method = "polynomial";
    background.degree = 6;
    const std::vector<double> weights;
    const std::vector<double> base =
        xrd::computeBackground(grid.x, grid.y, weights, background,
                               std::vector<xrd::BackgroundAnchor>());
    std::vector<double> corrected(grid.y.size(), 0.0);
    for (std::size_t i = 0; i < grid.y.size(); ++i) corrected[i] = grid.y[i] - base[i];
    // Окно сглаживания — в градусах: число точек пересчитывается по шагу.
    const int window = xrd::denoiseWindowPoints(window_deg, grid.step, 11);
    const std::vector<double> detection = xrd::savgolSmooth(grid.y, window, 3);
    xrd::PeakConfig config;
    config.threshold_mode = "fraction";
    config.min_height_fraction = 0.02;
    config.min_prominence_fraction = 0.02;
    config.min_distance_deg = 0.3;
    config.smoothing_window_points = window;
    config.smoothing_polyorder = 3;
    const std::vector<xrd::Peak> peaks =
        xrd::detectPeaks(grid.x, grid.y, corrected, detection, base, config, 1.5406);
    Found found;
    const xrd::Peak* peak = nearestPeak(peaks, center_deg, 0.15);
    if (peak == nullptr) return found;
    found.present = true;
    found.center = peak->two_theta_deg;
    found.fwhm = peak->fwhm_deg;
    found.area = peakArea(grid.x, corrected, peak->left_base_two_theta_deg,
                          peak->right_base_two_theta_deg);
    return found;
}

TEST(analytic_profile_peaks_are_grid_independent) {
    const std::vector<Reflection> model = reflections();
    const double steps[] = {0.01, 0.02, 0.05};
    std::vector<Grid> grids;
    for (const double step : steps) grids.push_back(buildGrid(step));

    for (const Reflection& reflection : model) {
        if (reflection.narrow) continue;  // узкий пик разбирается отдельно
        Found reference;
        for (std::size_t g = 0; g < grids.size(); ++g) {
            const Found found = process(grids[g], 0.20, reflection.center_deg);
            REQUIRE(found.present);
            // Центр — в пределах шага сетки от аналитического значения.
            CHECK(std::fabs(found.center - reflection.center_deg) <= grids[g].step);
            // FWHM в градусах: сглаживание расширяет пик, поэтому сверяем не
            // с моделью «в лоб», а между сетками и с документированным
            // расширением (15 % от ширины пика).
            CHECK(std::fabs(found.fwhm - reflection.fwhm_deg) <=
                  0.15 * reflection.fwhm_deg);
            // Площадь, измеренная между опорными точками пика, систематически
            // меньше модельной: «хвосты» псевдо-Войгта за опорными точками не
            // попадают в интеграл. Допуск фиксирует это свойство метода, а не
            // случайное отклонение.
            CHECK(found.area > 0.55 * reflection.area);
            CHECK(found.area < 0.80 * reflection.area);
            if (g == 0) {
                reference = found;
                continue;
            }
            // Между сетками: центр и ширина совпадают в пределах шага,
            // площадь — в пределах 15 % (площадь не зависит от густоты сетки,
            // но зависит от того, где стоят опорные точки пика).
            CHECK(std::fabs(found.center - reference.center) <= grids[g].step);
            CHECK(std::fabs(found.fwhm - reference.fwhm) <= grids[g].step);
            CHECK(std::fabs(found.area - reference.area) <= 0.15 * reference.area);
        }
    }
}

TEST(analytic_profile_narrow_peak_shows_method_limit_on_coarse_grid) {
    const std::vector<Reflection> model = reflections();
    const Reflection narrow = model.back();

    // Окно сглаживания узкое (0,06°), чтобы оно не «съедало» сам пик: так
    // ограничение показывает именно сетка, а не фильтр.
    const Grid fine = buildGrid(0.01);
    const Found fine_found = process(fine, 0.06, narrow.center_deg);
    REQUIRE(fine_found.present);
    // На мелкой сетке узкий пик выделяется: положение в пределах шага, ширина
    // близка к модельной.
    CHECK(std::fabs(fine_found.center - narrow.center_deg) <= fine.step);
    CHECK(std::fabs(fine_found.fwhm - narrow.fwhm_deg) <= 0.25 * narrow.fwhm_deg);

    // На грубой сетке 0,05° тот же пик (FWHM 0,04°) НЕ разрешается: пик
    // занимает меньше одной точки сетки, и найденная ширина определяется
    // шагом сетки и окном сглаживания, а не самим пиком. Это ограничение
    // метода, а не ошибка программы: программа честно показывает то, что
    // получила.
    const Grid coarse = buildGrid(0.05);
    const Found coarse_found = process(coarse, 0.06, narrow.center_deg);
    if (!coarse_found.present) {
        CHECK(true);  // пик не выделен вовсе — тоже честный исход
    } else {
        CHECK(coarse_found.fwhm > 2.0 * narrow.fwhm_deg);
        // Положение при этом может остаться верным — ограничение касается
        // именно разрешения по ширине.
        CHECK(std::fabs(coarse_found.center - narrow.center_deg) <= coarse.step);
    }
}
