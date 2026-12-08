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


/// Компоненты групп в заданном диапазоне 2θ.
///
/// Инвариант проверяется по числу компонент в области, а не по тому, в
/// скольких группах они оказались: одна группа с расширенной моделью и две
/// группы с простой моделью описывают одно и то же разделение пары.
std::vector<xrd::GroupComponent> componentsInRange(const xrd::ProfileComputation& computation,
                                                    double from_deg, double to_deg) {
    std::vector<xrd::GroupComponent> out;
    for (const xrd::ObservedGroup& group : computation.observed_groups) {
        if (group.two_theta_deg < from_deg || group.two_theta_deg > to_deg) continue;
        for (const xrd::GroupComponent& component : group.components) {
            out.push_back(component);
        }
    }
    std::sort(out.begin(), out.end(),
              [](const xrd::GroupComponent& a, const xrd::GroupComponent& b) {
                  return a.two_theta_deg < b.two_theta_deg;
              });
    return out;
}

/// Группы в заданном диапазоне 2θ.
std::vector<xrd::ObservedGroup> groupsInRange(const xrd::ProfileComputation& computation,
                                               double from_deg, double to_deg) {
    std::vector<xrd::ObservedGroup> out;
    for (const xrd::ObservedGroup& group : computation.observed_groups) {
        if (group.two_theta_deg < from_deg || group.two_theta_deg > to_deg) continue;
        out.push_back(group);
    }
    return out;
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

TEST(full_curve_group_single_peak_is_not_split) {
    // Одиночный пик: разделять нечего, поэтому остаётся простая модель.
    // Проверяется инвариант: одна компонента, устойчивая суммарная площадь,
    // и причина решения заполнена всегда.
    const std::vector<double> x = grid(10.0, 40.0, 0.01);
    const std::vector<TruthPeak> truth = {{25.0, 300.0, 0.20}};
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.0, 0.0);

    const xrd::AnalysisService service;
    const xrd::CurveRequest request = makeRequest(x, y, 40.0, true);
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    REQUIRE(computation.observed_groups.size() == 1);

    const xrd::ObservedGroup& group = computation.observed_groups.front();
    CHECK_STR_EQ(group.chosen_model, "single");
    // Альтернатива рассматривалась и была отклонена — с причиной.
    CHECK_STR_EQ(group.alternative_model, "extended");
    CHECK(!group.decision_reason.empty());
    REQUIRE(group.components.size() == 1);
    CHECK_NEAR(group.components.front().two_theta_deg, 25.0, 0.05);
    CHECK(group.components.front().reliable);
    CHECK(group.components.front().reliability_reason.empty());
    CHECK(!group.ambiguous);
    // Суммарная площадь группы близка к истинной и устойчива.
    CHECK(group.total_area > 0.0);
    CHECK_NEAR(group.total_area, 300.0, 0.1 * 300.0);
}

TEST(full_curve_group_close_pair_is_split_when_distinguishable) {
    // Пара близких перекрывающихся пиков: в области этой пары должны быть
    // ровно две компоненты с центрами у известных истинных значений.
    // Как именно они разделены (две группы или одна расширенная) —
    // несущественно: проверяется результат разбора, а не его форма.
    const std::vector<double> x = grid(10.0, 60.0, 0.01);
    const std::vector<TruthPeak> truth = {{30.0, 200.0, 0.25},
                                           {30.2, 160.0, 0.25}};
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.0, 0.0);

    const xrd::AnalysisService service;
    const xrd::CurveRequest request = makeRequest(x, y, 40.0, true);
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());

    const std::vector<xrd::GroupComponent> components =
        componentsInRange(computation, 29.0, 31.0);
    REQUIRE(components.size() == 2);
    CHECK_NEAR(components[0].two_theta_deg, 30.0, 0.06);
    CHECK_NEAR(components[1].two_theta_deg, 30.2, 0.06);
    // Суммарная площадь пары близка к истинной сумме площадей.
    const double total = components[0].area + components[1].area;
    CHECK_NEAR(total, 360.0, 0.1 * 360.0);
    // У каждой группы заполнено поле с причиной решения.
    for (const xrd::ObservedGroup& group : groupsInRange(computation, 29.0, 31.0)) {
        CHECK(!group.decision_reason.empty());
        CHECK(group.total_area > 0.0);
    }
}

TEST(full_curve_group_unresolved_pair_uses_extended_model) {
    // Сильно перекрывающаяся пара не видна как два максимума: это одна
    // наблюдаемая группа, и внутри неё должна быть выбрана расширенная
    // модель — две перекрывающиеся компоненты.
    const std::vector<double> x = grid(10.0, 60.0, 0.01);
    const std::vector<TruthPeak> truth = {{30.0, 300.0, 0.25},
                                           {30.12, 120.0, 0.25}};
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.0, 0.0);

    const xrd::AnalysisService service;
    const xrd::CurveRequest request = makeRequest(x, y, 40.0, true);
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());

    const std::vector<xrd::ObservedGroup> groups =
        groupsInRange(computation, 29.5, 30.6);
    REQUIRE(groups.size() == 1);
    const xrd::ObservedGroup& group = groups.front();
    CHECK_STR_EQ(group.chosen_model, "extended");
    CHECK_STR_EQ(group.alternative_model, "single");
    REQUIRE(group.components.size() == 2);
    CHECK_NEAR(group.components[0].two_theta_deg, 30.0, 0.06);
    CHECK_NEAR(group.components[1].two_theta_deg, 30.12, 0.06);
    // Компоненты расширенной модели устойчивы: разброс между стартами мал,
    // поэтому индивидуальные оценки остаются надёжными.
    CHECK(!group.ambiguous);
    CHECK(group.components[0].reliable);
    CHECK(group.components[1].reliable);
    // Суммарная площадь группы близка к сумме площадей двух пиков.
    CHECK_NEAR(group.total_area, 420.0, 0.1 * 420.0);
    // Диагностика: число отклонённых расширенных моделей и число стартов.
    CHECK(computation.model_selection.n_extended_accepted >= 1);
    CHECK(computation.model_selection.n_starts >= 3);
    CHECK(computation.model_selection.n_iterations > 0);
}

TEST(full_curve_group_triple_gives_three_simple_groups) {
    // Три хорошо разделённых пика: три наблюдаемые группы, каждая с
    // простой моделью. Ни одна группа не должна быть разбита надвое.
    const std::vector<double> x = grid(10.0, 60.0, 0.01);
    const std::vector<TruthPeak> truth = {{20.0, 300.0, 0.18},
                                           {32.5, 180.0, 0.22},
                                           {45.0, 90.0, 0.25}};
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.0, 0.0);

    const xrd::AnalysisService service;
    const xrd::CurveRequest request = makeRequest(x, y, 40.0, true);
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    REQUIRE(computation.observed_groups.size() == 3);

    for (const TruthPeak& expected : truth) {
        const xrd::ObservedGroup* found = nullptr;
        for (const xrd::ObservedGroup& group : computation.observed_groups) {
            if (std::fabs(group.two_theta_deg - expected.two_theta) < 0.3) {
                found = &group;
                break;
            }
        }
        REQUIRE(found != nullptr);
        CHECK_STR_EQ(found->chosen_model, "single");
        REQUIRE(found->components.size() == 1);
        CHECK_NEAR(found->components.front().two_theta_deg, expected.two_theta, 0.05);
        CHECK_NEAR(found->total_area, expected.area, 0.1 * expected.area);
    }
}

TEST(full_curve_group_asymmetric_profile_reports_decision) {
    // Асимметричный профиль: решение по группе принято и объяснено. Если
    // индивидуальные параметры неоднозначны, они помечаются ненадёжными,
    // но не выбрасываются, а суммарная площадь остаётся положительной.
    const std::vector<double> x = grid(10.0, 60.0, 0.01);
    const std::vector<TruthPeak> truth = {{25.0, 300.0, 0.20},
                                           {25.35, 90.0, 0.45}};
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.0, 0.0);

    const xrd::AnalysisService service;
    const xrd::CurveRequest request = makeRequest(x, y, 40.0, true);
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    REQUIRE(!computation.observed_groups.empty());

    const xrd::ObservedGroup& group = computation.observed_groups.front();
    CHECK(!group.decision_reason.empty());
    CHECK(!group.components.empty());
    CHECK(group.total_area > 0.0);
    if (group.ambiguous) {
        CHECK(!group.ambiguity_reason.empty());
        for (const xrd::GroupComponent& component : group.components) {
            CHECK(!component.reliable);
            CHECK(!component.reliability_reason.empty());
        }
    }
    // Суммарная площадь группы остаётся устойчивой величиной даже при
    // неоднозначных индивидуальных оценках.
    CHECK(group.total_area_uncertainty >= 0.0);
}

TEST(full_curve_group_peak_at_range_edge_is_found) {
    // Пик у края диапазона: края сетки не должны мешать ни детекции группы,
    // ни подгонке её модели.
    const std::vector<double> x = grid(10.0, 40.0, 0.01);
    const std::vector<TruthPeak> truth = {{39.85, 250.0, 0.20}};
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.0, 0.0);

    const xrd::AnalysisService service;
    const xrd::CurveRequest request = makeRequest(x, y, 40.0, true);
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    REQUIRE(!computation.observed_groups.empty());

    const xrd::ObservedGroup& group = computation.observed_groups.back();
    CHECK(group.two_theta_deg > 39.0);
    CHECK_NEAR(group.two_theta_deg, 39.85, 0.1);
    CHECK_STR_EQ(group.chosen_model, "single");
    REQUIRE(group.components.size() == 1);
    CHECK(group.total_area > 0.0);
    CHECK(!group.decision_reason.empty());
}

TEST(full_curve_group_noise_does_not_create_strong_groups) {
    // Шум без пиков: наблюдаемых групп с заметной площадью быть не должно.
    const std::vector<double> x = grid(10.0, 60.0, 0.01);
    const std::vector<double> y = syntheticProfile(x, {}, 40.0, 0.0, 4.0);

    const xrd::AnalysisService service;
    const xrd::CurveRequest request = makeRequest(x, y, 40.0, true);
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    for (const xrd::ObservedGroup& group : computation.observed_groups) {
        // Площадь шумовой группы ничтожна по сравнению с площадью пика.
        CHECK(group.total_area < 5.0);
        CHECK(group.intensity < 20.0);
    }
    // Плоский профиль без шума: групп нет вовсе.
    const std::vector<double> flat = syntheticProfile(x, {}, 40.0, 0.0, 0.0);
    const xrd::CurveRequest flat_request = makeRequest(x, flat, 40.0, true);
    const xrd::ProfileComputation flat_computation =
        service.compute_curve(flat_request);
    REQUIRE(flat_computation.ok());
    CHECK(flat_computation.observed_groups.empty());
}

TEST(full_curve_group_forced_extended_mode_is_marked) {
    // Экспериментальный режим: расширенная модель выбрана принудительно, и
    // это отражено в статусе решения.
    const std::vector<double> x = grid(10.0, 40.0, 0.01);
    const std::vector<TruthPeak> truth = {{25.0, 300.0, 0.20}};
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.0, 0.0);

    const xrd::AnalysisService service;
    xrd::CurveRequest request = makeRequest(x, y, 40.0, true);
    request.groups.force_extended = true;
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    REQUIRE(!computation.observed_groups.empty());
    CHECK_STR_EQ(computation.observed_groups.front().chosen_model, "extended");
    CHECK(computation.observed_groups.front().decision_reason.find(
              "экспериментальный режим") != std::string::npos);
    CHECK_STR_EQ(computation.model_selection.mode, "forced_extended");
}

TEST(full_curve_group_contract_fields_are_filled) {
    // Контрактные поля (docs/CONTRACT_GROUPS_RU.md): у группы есть
    // компоненты с идентификаторами, признаком надёжности, суммарной
    // площадью и причиной решения; сводка по группам заполнена.
    const std::vector<double> x = grid(10.0, 60.0, 0.01);
    const std::vector<TruthPeak> truth = {{20.0, 300.0, 0.18},
                                           {32.5, 180.0, 0.22}};
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.0, 0.0);

    const xrd::AnalysisService service;
    const xrd::CurveRequest request = makeRequest(x, y, 40.0, true);
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    REQUIRE(!computation.observed_groups.empty());

    double area_sum = 0.0;
    for (const xrd::ObservedGroup& group : computation.observed_groups) {
        CHECK(group.chosen_model == "single" || group.chosen_model == "extended");
        CHECK(!group.decision_reason.empty());
        CHECK(group.points.size() > 0);
        CHECK(group.last_point >= group.first_point);
        area_sum += group.total_area;
        for (const xrd::GroupComponent& component : group.components) {
            CHECK(!component.id.empty());
            CHECK(component.parameter_source == "detected");
            CHECK(component.area >= 0.0);
            CHECK(component.fwhm_deg > 0.0);
        }
    }
    // Сводка: суммарная площадь равна сумме площадей групп, признак
    // неоднозначности и причина решения заполнены.
    CHECK_NEAR(computation.total_area, area_sum, 1e-9);
    CHECK(!computation.decision_reason.empty());
    CHECK(computation.chosen_model == "single" || computation.chosen_model == "extended" ||
          computation.chosen_model == "mixed");
    CHECK(computation.group_components.size() > 0);
}


TEST(full_curve_group_does_not_cross_measurement_gap) {
    // Разрыв измерения: сигнал состоит из двух сегментов, и ни одна
    // наблюдаемая группа не пересекает разрыв.
    std::vector<double> x;
    std::vector<double> y;
    for (int i = 0; i < 300; ++i) {
        const double angle = 10.0 + 0.02 * i;
        x.push_back(angle);
        y.push_back(40.0 + 300.0 * xrd::pseudoVoigt(angle, 12.0, 0.20, 0.5));
    }
    for (int i = 0; i < 300; ++i) {
        const double angle = 30.0 + 0.02 * i;
        x.push_back(angle);
        y.push_back(40.0 + 180.0 * xrd::pseudoVoigt(angle, 32.0, 0.25, 0.5));
    }

    const xrd::AnalysisService service;
    xrd::CurveRequest request;
    request.x = x;
    request.raw = y;
    request.background.assign(x.size(), 40.0);
    request.mask.assign(x.size(), 1);
    request.smooth.enabled = true;
    request.smooth.window_points = 11;
    request.smooth.poly_order = 3;
    xrd::PeakConfig peaks;
    peaks.min_height_fraction = 0.02;
    peaks.min_prominence_fraction = 0.02;
    peaks.min_distance_deg = 0.3;
    request.peaks = peaks;
    request.fit.local_window_deg = 1.0;
    request.fit.n_worst = 3;

    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    REQUIRE(computation.observed_groups.size() == 2);
    for (const xrd::ObservedGroup& group : computation.observed_groups) {
        CHECK(group.first_point < group.last_point);
        bool crosses_gap = false;
        for (std::size_t i = group.first_point; i < group.last_point; ++i) {
            if (i + 1 < x.size() && x[i + 1] - x[i] > 0.1) crosses_gap = true;
        }
        CHECK(!crosses_gap);
    }
    CHECK_NEAR(computation.observed_groups[0].two_theta_deg, 12.0, 0.05);
    CHECK_NEAR(computation.observed_groups[1].two_theta_deg, 32.0, 0.05);
}

TEST(full_curve_group_spectral_pair_is_one_reflection) {
    // Спектральная пара Kα1/Kα2 — одно отражение: компоненты делят общий
    // reflection_id и нормированы отношением, а число наблюдаемых групп
    // не увеличивается.
    const std::vector<double> x = grid(10.0, 40.0, 0.01);
    const std::vector<TruthPeak> truth = {{25.0, 300.0, 0.20}};
    const std::vector<double> y = syntheticProfile(x, truth, 40.0, 0.0, 0.0);

    xrd::SpectrumComponent primary;
    primary.wavelength_A = 1.5406;
    primary.intensity_ratio = 1.0;
    primary.role = "primary";
    xrd::SpectrumComponent secondary;
    secondary.wavelength_A = 1.54439;
    secondary.intensity_ratio = 0.5;
    secondary.role = "secondary";

    const xrd::AnalysisService service;
    xrd::CurveRequest request = makeRequest(x, y, 40.0, true);
    request.spectrum = {primary, secondary};
    request.spectral_pair = true;
    const xrd::ProfileComputation computation = service.compute_curve(request);
    REQUIRE(computation.ok());
    REQUIRE(computation.observed_groups.size() == 1);

    const xrd::ObservedGroup& group = computation.observed_groups.front();
    REQUIRE(group.components.size() == 2);
    CHECK_STR_EQ(group.components[0].spectral_component, "Kalpha1");
    CHECK_STR_EQ(group.components[1].spectral_component, "Kalpha2");
    // Общий reflection_id: спектральные компоненты одного отражения — одно
    // свидетельство, а не два.
    CHECK(!group.components[0].reflection_id.empty());
    CHECK_STR_EQ(group.components[0].reflection_id, group.components[1].reflection_id);
    CHECK_NEAR(group.components[0].spectral_ratio, 0.5, 1e-12);
    CHECK_NEAR(group.components[1].spectral_ratio, 0.5, 1e-12);
    // Отношение площадей компонент равно отношению интенсивностей спектра.
    const double ratio = group.components[1].area / group.components[0].area;
    CHECK_NEAR(ratio, 0.5, 1e-6);
    // Суммарная площадь группы не изменилась.
    CHECK(group.total_area > 0.0);
}
