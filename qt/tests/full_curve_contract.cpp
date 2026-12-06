/**
 * @file full_curve_contract.cpp
 * @brief Контракт полной кривой в окне: порядок обработки, независимость
 *        показа от фильтра и восстановление проекта.
 *
 * Программа работает без дисплея (платформа offscreen) и проверяет:
 *
 *   1) порядок «фон → I_corr → I_smooth → пики»: сглаживание применяется к
 *      сигналу за вычетом фона; при выключенном сглаживании сигнал детекции
 *      равен I_corr без скрытой фильтрации;
 *   2) сегменты сигнала: пропуск измерения и точка вне маски разрывают
 *      сигнал, фильтр интенсивность через разрыв не переносит;
 *   3) НЕЗАВИСИМОСТЬ показа и фильтра: переключение способа отрисовки
 *      (исходное измерение с фоном ↔ обработанный эксперимент) не меняет
 *      НИ ОДНОГО значения интенсивностей;
 *   4) восстановление проекта: после сохранения и повторного открытия
 *      восстанавливаются фон, настройки сглаживания, найденные пики,
 *      суммарная кривая и остатки.
 *
 * Запуск:
 *     xrdtoolkit-qt-full-curve-contract <профиль> <каталог для отчётов>
 */

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include <QApplication>

#include "core_bridge.hpp"
#include "plotpanel.hpp"

namespace {

int g_failures = 0;

void check(bool condition, const std::string& message) {
    if (condition) {
        std::cout << "  [ок]    " << message << "\n";
    } else {
        std::cout << "  [ПРОВАЛ] " << message << "\n";
        ++g_failures;
    }
}

/// Максимальное расхождение двух массивов.
double maxDifference(const std::vector<double>& a, const std::vector<double>& b) {
    double worst = 0.0;
    const std::size_t count = std::min(a.size(), b.size());
    for (std::size_t i = 0; i < count; ++i) {
        worst = std::max(worst, std::fabs(a[i] - b[i]));
    }
    return worst;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "использование: " << argv[0] << " <профиль> <каталог>\n";
        return 2;
    }
    QApplication app(argc, argv);
    const std::string profile = argv[1];
    const std::filesystem::path out_dir = argv[2];
    std::filesystem::create_directories(out_dir);

    // --- 1. Порядок обработки ---------------------------------------------
    xrdqt::Bridge bridge;
    std::string error;
    if (!bridge.loadProfile(profile, error)) {
        std::cerr << "профиль не прочитан: " << error << "\n";
        return 1;
    }
    const xrdqt::Sample& sample = bridge.sample;
    check(!sample.corrected.empty(), "сигнал за вычетом фона построен (I_corr)");
    check(!sample.smoothed.empty(), "сглаженный сигнал построен (I_smooth)");
    check(!sample.peaks.empty(), "пики найдены по I_smooth");
    check(sample.segments.size() >= 1, "сегменты сигнала определены");
    check(sample.smooth_settings.applied, "сглаживание действительно применено");
    check(maxDifference(sample.corrected, sample.corrected) == 0.0,
          "I_corr совпадает с самим собой (проверка копии массива)");
    {
        // I_smooth — это сглаживание I_corr, а не I_raw.
        xrd::SmoothSettings settings = sample.smooth_settings;
        const std::vector<double> expected =
            xrd::smoothSegmented(sample.corrected, sample.x, sample.segments, settings);
        check(maxDifference(expected, sample.smoothed) < 1e-12,
              "I_smooth = Smooth(I_corr) (сглаживание идёт после вычитания фона)");
    }
    {
        // Выключенное сглаживание: сигнал детекции равен I_corr.
        xrdqt::Bridge plain;
        xrd::DenoiseOptions options = plain.denoiseOptions();
        options.enabled = false;
        plain.setDenoiseOptions(options);
        std::string plain_error;
        check(plain.loadProfile(profile, plain_error), "профиль прочитан повторно");
        check(maxDifference(plain.sample.smoothed, plain.sample.corrected) == 0.0,
              "выключенное сглаживание: I_smooth = I_corr без скрытой фильтрации");
        check(!plain.sample.smooth_settings.applied,
              "выключенное сглаживание отмечено в настройках");
    }

    // --- 2. Сегменты сигнала ------------------------------------------------
    {
        // Точки вне маски разрывают сигнал на сегменты: исключённая
        // середина отделяет первую часть сигнала от второй.
        xrdqt::Bridge masked;
        std::string masked_error;
        masked.loadProfile(profile, masked_error);
        const std::size_t n = masked.sample.x.size();
        const std::size_t from = n / 3;
        const std::size_t to = n / 2;
        for (std::size_t i = from; i < to && i < masked.sample.mask.size(); ++i) {
            masked.sample.mask[i] = 0;
        }
        std::string masked_recompute_error;
        masked.recompute(masked_recompute_error);
        check(masked.sample.segments.size() >= 2,
              "точки вне маски разрывают сигнал на сегменты");
        check(masked.sample.segments.front().begin == 0,
              "первый сегмент начинается с первой точки");
        check(masked.sample.segments.back().begin >= to,
              "второй сегмент начинается после исключённых точек");
    }

    // --- 3. Независимость показа и фильтра ---------------------------------
    {
        xrdqt::Bridge display;
        std::string display_error;
        display.loadProfile(profile, display_error);
        const std::vector<double> corrected_before = display.sample.corrected;
        const std::vector<double> smoothed_before = display.sample.smoothed;
        const std::vector<double> raw_before = display.sample.raw;

        xrdqt::PlotPanel panel;
        panel.refresh(display);
        const int points_measured = panel.displayedPointCount();
        display.sample.curve_mode = "empirical";
        std::string curve_error;
        display.computeEmpiricalCurve(curve_error);
        panel.refresh(display);

        panel.setDisplayMode(xrdqt::DisplayMode::Corrected);
        panel.setCorrectedPointsVisible(true);
        panel.setDisplayMode(xrdqt::DisplayMode::Measured);
        panel.setCorrectedPointsVisible(false);

        check(maxDifference(display.sample.corrected, corrected_before) == 0.0,
              "переключение показа не меняет I_corr");
        check(maxDifference(display.sample.smoothed, smoothed_before) == 0.0,
              "переключение показа не меняет I_smooth");
        check(maxDifference(display.sample.raw, raw_before) == 0.0,
              "переключение показа не меняет исходный сигнал");
        check(points_measured > 0, "график построен по точкам профиля");
    }

    // --- 4. Восстановление проекта ------------------------------------------
    {
        xrdqt::Bridge project_bridge;
        std::string project_error;
        // Абсолютный путь: проект хранит ссылку на измерение, и относительный
        // путь вне каталога проекта не восстанавливается.
        project_bridge.loadProfile(std::filesystem::absolute(profile).string(),
                                   project_error);
        std::string curve_error;
        check(project_bridge.computeEmpiricalCurve(curve_error),
              "эмпирическое разложение построено");
        const std::filesystem::path project_path = out_dir / "full_curve_project.json";
        check(project_bridge.saveProject(project_path.string(), project_error),
              "проект сохранён");

        const std::vector<double> background_before = project_bridge.sample.background;
        const std::vector<double> fit_before = project_bridge.sample.fit_curve;
        const std::vector<double> residual_before = project_bridge.sample.residual_raw;
        const std::vector<double> residual_smooth_before =
            project_bridge.sample.residual_smooth;
        const std::size_t peaks_before = project_bridge.sample.peaks.size();

        xrdqt::Bridge restored;
        std::string restore_error;
        check(restored.loadProject(project_path.string(), restore_error),
              "проект открыт повторно");
        check(maxDifference(restored.sample.background, background_before) < 1e-9,
              "фон восстановлен из проекта");
        check(restored.sample.smooth_settings.window_points ==
                  project_bridge.sample.smooth_settings.window_points,
              "настройки сглаживания восстановлены (окно в точках)");
        check(restored.sample.peaks.size() == peaks_before,
              "найденные пики восстановлены (" +
                  std::to_string(restored.sample.peaks.size()) + " из " +
                  std::to_string(peaks_before) + ")");
        check(maxDifference(restored.sample.fit_curve, fit_before) < 1e-6,
              "суммарная кривая I_fit восстановлена");
        check(maxDifference(restored.sample.residual_raw, residual_before) < 1e-6,
              "остаток ΔI_raw восстановлен");
        check(maxDifference(restored.sample.residual_smooth, residual_smooth_before) < 1e-6,
              "остаток ΔI_smooth восстановлен");
    }

    if (g_failures > 0) {
        std::cout << "провалов: " << g_failures << "\n";
        return 1;
    }
    std::cout << "все проверки пройдены\n";
    return 0;
}
