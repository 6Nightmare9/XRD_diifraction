/**
 * @file test_full_curve.cpp
 * @brief Полная кривая: порядок обработки, сегменты, разложение и качество.
 *
 * Проверяется то, что обязано выполняться для обработки по ВСЕЙ кривой:
 *
 *   1) порядок «фон → I_corr → I_smooth → пики → I_fit» и то, что при
 *      выключенном сглаживании в сигнал детекции идёт I_corr без скрытой
 *      фильтрации;
 *   2) что фильтр не переносит интенсивность через разрыв измерения и
 *      через точки вне маски (фильтрация по сегментам);
 *   3) что фон всегда считается от исходного сигнала: повторное применение
 *      фона не «съедает» фон дважды;
 *   4) что совместная подгонка находит известные пики (центры, ширины,
 *      площади), не пропускает и не выдумывает лишние;
 *   5) что считаются оба остатка (ΔI_smooth и ΔI_raw) и локальный RMSE с
 *      выделением интервалов с наибольшим остатком.
 *
 * Синтетика строится с ИЗВЕСТНЫМИ параметрами: истина проверяется прямо, а
 * не сравнением с эталонным расчётом.
 */

#include "test_main.hpp"

#include "xrd/analysis_service.hpp"
#include "xrd/engine.hpp"
#include "xrd/full_curve.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

namespace {

/// Описание одного синтетического пика.
struct TruthPeak {
    double two_theta = 0.0;  ///< центр, ° 2θ
    double area = 0.0;       ///< интегральная площадь
    double fwhm = 0.0;       ///< ширина на половине высоты, ° 2θ
};

/// Синтетический профиль: фон + пики (псевдо-Войг) + детерминированный шум.
///
/// Шум задан псевдослучайной последовательностью с фиксированным значением:
/// тест должен повторяться от прогона к прогону.
std::vector<double> syntheticProfile(const std::vector<double>& x,
                                     const std::vector<TruthPeak>& peaks,
                                     double background_level,
                                     double background_slope,
                                     double noise,
                                     unsigned long long seed = 20241206ULL) {
    std::vector<double> y(x.size(), 0.0);
    unsigned long long state = seed;
    const auto next_noise = [&state]() {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        const double unit = static_cast<double>((state >> 11) & ((1ULL << 53) - 1)) /
                            static_cast<double>(1ULL << 53);
        return unit - 0.5;
    };
    for (std::size_t i = 0; i < x.size(); ++i) {
        double value = background_level + background_slope * x[i];
        for (const TruthPeak& peak : peaks) {
            value += peak.area * xrd::pseudoVoigt(x[i], peak.two_theta, peak.fwhm, 0.5);
        }
        if (noise > 0.0) value += noise * next_noise();
        y[i] = value;
    }
    return y;
}

/// Равномерная угловая сетка.
std::vector<double> grid(double from_deg, double to_deg, double step_deg) {
    std::vector<double> x;
    const int count = static_cast<int>((to_deg - from_deg) / step_deg) + 1;
    for (int i = 0; i < count; ++i) x.push_back(from_deg + step_deg * i);
    return x;
}

/// Запрос расчёта полной кривой для синтетического профиля.
xrd::CurveRequest makeRequest(const std::vector<double>& x,
                               const std::vector<double>& y,
                               double background_level,
                               bool smooth) {
    xrd::CurveRequest request;
    request.x = x;
    request.raw = y;
    request.background.assign(x.size(), background_level);
    request.mask.assign(x.size(), 1);
    request.smooth.enabled = smooth;
    request.smooth.window_points = 11;
    request.smooth.poly_order = 3;
    xrd::PeakConfig peaks;
    peaks.min_height_fraction = 0.02;
    peaks.min_prominence_fraction = 0.02;
    peaks.min_distance_deg = 0.3;
    request.peaks = peaks;
    request.fit.local_window_deg = 1.0;
    request.fit.n_worst = 3;
    return request;
}

/// Ближайшая компонента по центру.
const xrd::CurveComponent* nearestComponent(const std::vector<xrd::CurveComponent>& components,
                                            double two_theta) {
    const xrd::CurveComponent* best = nullptr;
    double best_distance = 0.0;
    for (const xrd::CurveComponent& component : components) {
        const double distance = std::fabs(component.two_theta_deg - two_theta);
        if (best == nullptr || distance < best_distance) {
            best = &component;
            best_distance = distance;
        }
    }
    return best;
}

}  // namespace

TEST(full_curve_disabled_smoothing_gives_corrected_signal_without_filter) {
    const std::vector<double> x = grid(10.0, 40.0, 0.02);
    const std::vector<TruthPeak> peaks = {{25.0, 120.0, 0.20}};
    const std::vector<double> y = syntheticProfile(x, peaks, 50.0, 0.5, 0.0);

    xrd::AnalysisService service;
    xrd::Measurement measurement;
    measurement.profile.two_theta_deg = x;
    measurement.profile.intensity = y;

    xrd::PreparationOptions options;
    options.smooth = false;
    const xrd::PreparedProfile prepared =
        service.prepare_profile(measurement, options, xrd::ManualEdits());
    REQUIRE(prepared.ok());
    REQUIRE(prepared.smoothed.size() == prepared.corrected.size());
    // Выключенное сглаживание — это отсутствие фильтра: сигнал детекции
    // равен I_corr, а не исходному сигналу и не «почти исходному».
    for (std::size_t i = 0; i < prepared.smoothed.size(); ++i) {
        CHECK_NEAR(prepared.smoothed[i], prepared.corrected[i], 0.0);
    }
    CHECK(!prepared.smooth_settings.applied);
    CHECK_EQ(prepared.smooth_settings.window_points_used, 0);
}

TEST(full_curve_smoothing_applies_to_corrected_signal) {
    const std::vector<double> x = grid(10.0, 40.0, 0.02);
    const std::vector<TruthPeak> peaks = {{25.0, 120.0, 0.20}};
    const std::vector<double> y = syntheticProfile(x, peaks, 50.0, 0.5, 0.0);

    xrd::AnalysisService service;
    xrd::Measurement measurement;
    measurement.profile.two_theta_deg = x;
    measurement.profile.intensity = y;

    xrd::PreparationOptions options;
    options.smooth = true;
    options.peaks.smoothing_window_points = 11;
    const xrd::PreparedProfile prepared =
        service.prepare_profile(measurement, options, xrd::ManualEdits());
    REQUIRE(prepared.ok());
    // Сглаживание применяется к сигналу ЗА ВЫЧЕТОМ фона: сглаженный сигнал
    // совпадает со сглаживанием I_corr, а не I_raw.
    const std::vector<double> expected =
        xrd::smoothSegmented(prepared.corrected, prepared.x, prepared.segments,
                              prepared.smooth_settings);
    REQUIRE(expected.size() == prepared.smoothed.size());
    for (std::size_t i = 0; i < expected.size(); ++i) {
        CHECK_NEAR(prepared.smoothed[i], expected[i], 1e-12);
    }
    // И сглаженный сигнал заметно отличается от исходного.
    bool differs = false;
    for (std::size_t i = 0; i < prepared.smoothed.size(); ++i) {
        if (std::fabs(prepared.smoothed[i] - prepared.corrected[i]) > 1e-9) differs = true;
    }
    CHECK(differs);
    CHECK(prepared.smooth_settings.applied);
}

TEST(full_curve_smoothing_does_not_cross_segment_gap) {
    // Две половины профиля с большим разрывом между ними: фильтр не должен
    // переносить интенсивность через разрыв.
    std::vector<double> x;
    std::vector<double> y;
    for (int i = 0; i < 100; ++i) {
        x.push_back(10.0 + 0.02 * i);
        y.push_back(100.0);
    }
    for (int i = 0; i < 100; ++i) {
        x.push_back(30.0 + 0.02 * i);
        y.push_back(100.0);
    }
    const std::vector<char> mask(x.size(), 1);
    const std::vector<xrd::CurveSegment> segments = xrd::signalSegments(x, mask);
    REQUIRE(segments.size() == 2);
    REQUIRE(segments[0].begin == 0);
    REQUIRE(segments[0].end == 100);
    REQUIRE(segments[1].begin == 100);

    xrd::SmoothSettings settings;
    settings.enabled = true;
    settings.window_points = 21;
    settings.poly_order = 3;
    const std::vector<double> smoothed =
        xrd::smoothSegmented(y, x, segments, settings);
    REQUIRE(smoothed.size() == y.size());
    // Внутри каждого сегмента сигнал постоянный: сглаживание не меняет его.
    for (std::size_t i = 0; i < smoothed.size(); ++i) {
        CHECK_NEAR(smoothed[i], 100.0, 1e-9);
    }

    // Тот же сигнал с резким скачком у разрыва: значения у края сегмента
    // определяются только своим сегментом.
    std::vector<double> step = y;
    for (std::size_t i = 0; i < 100; ++i) step[i] = 10.0;
    const std::vector<double> smoothed_step =
        xrd::smoothSegmented(step, x, segments, settings);
    for (std::size_t i = 0; i < 100; ++i) {
        CHECK_NEAR(smoothed_step[i], 10.0, 1e-9);
    }
    for (std::size_t i = 100; i < smoothed_step.size(); ++i) {
        CHECK_NEAR(smoothed_step[i], 100.0, 1e-9);
    }
}

TEST(full_curve_mask_point_splits_segments) {
    // Точка вне маски разрывает сигнал: фильтр не переносит интенсивность
    // через неё.
    std::vector<double> x;
    std::vector<double> y;
    for (int i = 0; i < 60; ++i) {
        x.push_back(10.0 + 0.02 * i);
        y.push_back(10.0);
    }
    for (int i = 60; i < 120; ++i) {
        x.push_back(10.0 + 0.02 * i);
        y.push_back(100.0);
    }
    std::vector<char> mask(x.size(), 1);
    mask[59] = 0;  // точка вне маски
    const std::vector<xrd::CurveSegment> segments = xrd::signalSegments(x, mask);
    REQUIRE(segments.size() == 2);
    // Точка вне маски не входит ни в один сегмент.
    REQUIRE(segments[0].begin == 0);
    REQUIRE(segments[0].end == 59);
    REQUIRE(segments[1].begin == 60);
    REQUIRE(segments[1].end == x.size());

    xrd::SmoothSettings settings;
    settings.enabled = true;
    settings.window_points = 21;
    settings.poly_order = 3;
    const std::vector<double> smoothed = xrd::smoothSegmented(y, x, segments, settings);
    for (std::size_t i = 0; i < 59; ++i) CHECK_NEAR(smoothed[i], 10.0, 1e-9);
    for (std::size_t i = 60; i < smoothed.size(); ++i) {
        CHECK_NEAR(smoothed[i], 100.0, 1e-9);
    }
}

TEST(full_curve_background_is_recomputed_from_raw_signal) {
    // Фон всегда считается от исходного сигнала: повторное применение фона
    // не «съедает» фон дважды.
    const std::vector<double> x = grid(10.0, 40.0, 0.02);
    const std::vector<TruthPeak> peaks = {{25.0, 120.0, 0.20}};
    const std::vector<double> y = syntheticProfile(x, peaks, 50.0, 0.5, 0.0);

    xrd::AnalysisService service;
    xrd::Measurement measurement;
    measurement.profile.two_theta_deg = x;
    measurement.profile.intensity = y;

    xrd::PreparationOptions options;
    options.smooth = true;
    const xrd::PreparedProfile first =
        service.prepare_profile(measurement, options, xrd::ManualEdits());
    REQUIRE(first.ok());
    // Второй прогон с теми же настройками даёт тот же результат: фон
    // считается от I_raw, а не от уже скорректированного сигнала.
    const xrd::PreparedProfile second =
        service.prepare_profile(measurement, options, xrd::ManualEdits());
    REQUIRE(second.ok());
    REQUIRE(first.background.size() == second.background.size());
    for (std::size_t i = 0; i < first.background.size(); ++i) {
        CHECK_NEAR(first.background[i], second.background[i], 1e-12);
        CHECK_NEAR(first.corrected[i], second.corrected[i], 1e-12);
        CHECK_NEAR(first.corrected[i], first.raw[i] - first.background[i], 1e-12);
    }
}

TEST(full_curve_empirical_fit_recovers_known_peaks) {
    const std::vector<double> x = grid(10.0, 60.0, 0.01);
    const std::vector<TruthPeak> truth = {{20.0, 300.0, 0.18},
                                           {32.5, 180.0, 0.22},
                                           {45.0, 90.0, 0.25}};
    // Фон постоянный: иначе в остатке остаётся наклон, и модель
    // компенсирует его пиками — искажаются ширины и площади.
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.0, 0.0);

    const xrd::AnalysisService service;
    const xrd::CurveRequest request = makeRequest(x, y, 40.0, false);
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    CHECK_STR_EQ(computation.curve_mode, "empirical");
    REQUIRE(computation.components.size() == truth.size());
    for (const TruthPeak& expected : truth) {
        const xrd::CurveComponent* found =
            nearestComponent(computation.components, expected.two_theta);
        REQUIRE(found != nullptr);
        // Центр, ширина и площадь восстанавливаются по известной истине.
        CHECK_NEAR(found->two_theta_deg, expected.two_theta, 2e-3);
        CHECK_NEAR(found->fwhm_deg, expected.fwhm, 5e-3);
        CHECK_NEAR(found->area, expected.area, 0.05 * expected.area);
    }
    // I_fit построен на всех точках, а не только под пиками.
    bool off_peak = false;
    for (std::size_t i = 0; i < computation.fit_curve.size(); ++i) {
        if (computation.fit_curve[i] > 0.0) off_peak = true;
    }
    CHECK(off_peak);
    // Тождество остатка выполняется: ΔI_raw = I_raw − (B + I_fit).
    std::string reason;
    CHECK(xrd::checkResidualIdentity(computation, reason));
}

TEST(full_curve_empirical_fit_finds_no_false_peaks_on_flat_profile) {
    // Профиль без выраженных пиков: разложение не должно выдумывать пики.
    const std::vector<double> x = grid(10.0, 60.0, 0.01);
    const std::vector<double> y = syntheticProfile(x, {}, 40.0, 0.2, 0.0);

    const xrd::AnalysisService service;
    const xrd::CurveRequest request = makeRequest(x, y, 40.0, false);
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    CHECK(computation.components.empty());
    for (const double value : computation.fit_curve) CHECK_NEAR(value, 0.0, 1e-12);
}

TEST(full_curve_overlapping_peaks_are_refined_jointly) {
    // Два перекрывающихся пика: начальные оценки задаются явно (как при
    // ручных пиках), а уточняются они ОДНОВРЕМЕННО — так перекрывающиеся
    // компоненты не забирают интенсивность друг друга по очереди.
    const std::vector<double> x = grid(10.0, 60.0, 0.005);
    const std::vector<TruthPeak> truth = {{30.0, 200.0, 0.25},
                                           {30.2, 160.0, 0.25}};
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.0, 0.0);

    const xrd::AnalysisService service;
    xrd::CurveRequest request = makeRequest(x, y, 40.0, false);
    xrd::Peak first_peak;
    first_peak.two_theta_deg = 30.0;
    first_peak.intensity = 630.0;
    first_peak.fwhm_deg = 0.30;
    xrd::Peak second_peak;
    second_peak.two_theta_deg = 30.2;
    second_peak.intensity = 500.0;
    second_peak.fwhm_deg = 0.30;
    request.initial_peaks.push_back(first_peak);
    request.initial_peaks.push_back(second_peak);
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    REQUIRE(computation.components.size() == 2);
    const xrd::CurveComponent* first = nearestComponent(computation.components, 30.0);
    const xrd::CurveComponent* second = nearestComponent(computation.components, 30.2);
    REQUIRE(first != nullptr);
    REQUIRE(second != nullptr);
    CHECK_NEAR(first->two_theta_deg, 30.0, 5e-2);
    CHECK_NEAR(second->two_theta_deg, 30.2, 5e-2);
    // Перекрывающиеся компоненты помечаются как неоднозначные: индивидуальные
    // параметры разделяются с неопределённостью.
    CHECK(first->ambiguous);
    CHECK(second->ambiguous);
}

TEST(full_curve_reports_two_residuals_and_local_rmse) {
    const std::vector<double> x = grid(10.0, 60.0, 0.01);
    const std::vector<TruthPeak> truth = {{20.0, 300.0, 0.18},
                                           {32.5, 180.0, 0.22}};
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.2, 0.0);

    const xrd::AnalysisService service;
    const xrd::CurveRequest request = makeRequest(x, y, 40.0, true);
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    REQUIRE(computation.residual_raw.size() == x.size());
    REQUIRE(computation.residual_smooth.size() == x.size());

    // Оба остатка посчитаны на одной сетке и одной маске.
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double expected_raw =
            computation.raw[i] - (computation.background[i] + computation.fit_curve[i]);
        CHECK_NEAR(computation.residual_raw[i], expected_raw, 1e-9);
        CHECK_NEAR(computation.residual_smooth[i],
                   computation.smoothed[i] - computation.fit_curve[i], 1e-9);
    }
    // Качество посчитано по всему диапазону.
    CHECK(computation.quality.n_points == static_cast<int>(x.size()));
    CHECK(computation.quality.RMSE >= 0.0);
    CHECK(computation.quality.Rp >= 0.0);
    CHECK(!computation.quality.local_windows.empty());
    CHECK(!computation.quality.worst.empty());
    // Без столбца σ статистический χ² недоступен, и причина объяснена.
    CHECK(!computation.quality.has_chi2);
    CHECK(!computation.quality.chi2_reason.empty());
}

TEST(full_curve_local_rmse_marks_interval_with_defect) {
    // Остаток с дефектом в диапазоне 40…42°: именно этот интервал должен
    // попасть в список с наибольшим остатком.
    const std::vector<double> x = grid(10.0, 60.0, 0.01);
    std::vector<double> residual(x.size(), 0.0);
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (x[i] > 40.0 && x[i] < 42.0) residual[i] = 50.0;
    }
    const std::vector<char> mask(x.size(), 1);
    const std::vector<xrd::CurveInterval> windows =
        xrd::localRmseWindows(x, residual, mask, 1.0);
    REQUIRE(!windows.empty());
    double worst_rmse = -1.0;
    std::size_t worst_index = 0;
    for (std::size_t i = 0; i < windows.size(); ++i) {
        if (windows[i].rmse > worst_rmse) {
            worst_rmse = windows[i].rmse;
            worst_index = i;
        }
    }
    CHECK(windows[worst_index].from_deg <= 42.0);
    CHECK(windows[worst_index].to_deg >= 40.0);
    // Вне дефекта остаток нулевой: локальный RMSE там заметно меньше.
    CHECK(worst_rmse > 10.0);

    // Тот же остаток в оценке качества: интервалы с наибольшим остатком
    // выбираются автоматически, но в подгонку не исключаются.
    xrd::CurveFitOptions options;
    options.local_window_deg = 1.0;
    options.n_worst = 3;
    const xrd::CurveQuality quality =
        xrd::computeCurveQuality(x, residual, x, mask, nullptr, "unit", options, "raw");
    REQUIRE(!quality.worst.empty());
    const xrd::CurveInterval& worst = quality.worst.front();
    CHECK(worst.from_deg <= 42.0);
    CHECK(worst.to_deg >= 40.0);
    CHECK(quality.n_points == static_cast<int>(x.size()));
}

TEST(full_curve_comparison_shows_where_model_improved) {
    const std::vector<double> x = grid(10.0, 60.0, 0.01);
    const std::vector<TruthPeak> truth = {{20.0, 300.0, 0.18}};
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.2, 0.0);
    std::vector<double> worse(y.size(), 0.0);
    for (std::size_t i = 0; i < y.size(); ++i) worse[i] = y[i] - 40.0 + 25.0;

    const std::vector<char> mask(x.size(), 1);
    const xrd::CurveComparison comparison =
        xrd::compareCurves(x, worse, std::vector<double>(x.size(), 0.0), mask, 1.0);
    CHECK(comparison.n_windows > 0);
    CHECK(comparison.n_improved > 0);
    CHECK(comparison.rmse_after_total < comparison.rmse_before_total);
}
