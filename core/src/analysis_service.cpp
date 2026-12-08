/**
 * @file analysis_service.cpp
 * @brief Прикладной слой ядра: координация операций над дифрактограммой.
 *
 * Здесь нет научных формул: сервис вызывает публичный API ядра
 * (xrd::readProfileFile, xrd::computeBackground, xrd::detectPeaks,
 * xrd::refinePattern, xrd::rankCandidates, xrd::quantifyPhases) и связывает
 * результаты в прикладные типы из xrd/analysis_types.hpp.
 *
 * Две особенности, на которые опирается остальной код:
 *
 *  1. Подгонка и пробная подгонка кандидатов используют ОДИН и тот же вход
 *     (xrd::FitInput) и ОДНУ и ту же подгонку. Срез по маске и вычитание
 *     применённого фона делает sliceForFit() — он общий для refine() и
 *     rank_candidates(), поэтому Rwp кандидатов измеряется ровно в той же
 *     шкале, что и Rwp уточнения.
 *  2. Ошибки данных не выходят наружу исключениями: операция возвращает
 *     результат с полем error и конкретной причиной.
 */

#include "xrd/analysis_service.hpp"

#include "xrd/denoise.hpp"
#include "xrd/full_curve.hpp"
#include "xrd/ranking.hpp"

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <utility>

namespace xrd {
namespace {

/// Значение массива по индексу (вне массива — ноль).
double at(const std::vector<double>& values, std::size_t index) {
    return index < values.size() ? values[index] : 0.0;
}

/// Тот же массив, развёрнутый на полную сетку.
///
/// Маскированные точки помечаются NaN: они не входят ни в остаток, ни в
/// метрики, но остаются на общей сетке, чтобы график и отчёт показывали
/// общий масштаб профиля.
std::vector<double> expandToFullGrid(const std::vector<double>& values,
                                      const std::vector<double>& full_x,
                                      const std::vector<std::size_t>& source_index) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> out(full_x.size(), nan);
    if (values.empty()) return out;
    if (source_index.size() != values.size()) {
        // Срез без маски: точки идут подряд.
        for (std::size_t i = 0; i < values.size() && i < full_x.size(); ++i) {
            out[i] = values[i];
        }
        return out;
    }
    for (std::size_t j = 0; j < values.size() && j < source_index.size(); ++j) {
        const std::size_t index = source_index[j];
        if (index < out.size()) out[index] = values[j];
    }
    return out;
}

/// Эталонные фазы ядра из моделей фаз прикладного слоя.
std::vector<ReferencePhase> toReferencePhases(const std::vector<PhaseModel>& models) {
    std::vector<ReferencePhase> phases;
    phases.reserve(models.size());
    for (const PhaseModel& model : models) phases.push_back(model.phase);
    return phases;
}

/// Конфигурация уточнения со схемой весов из входа подгонки.
///
/// Схема весов в FitInput — единственный источник правды: она определяет и
/// веса уточнения, и шкалу метрик.
RefineConfig configWithWeights(const RefineConfig& base, const FitInput& input) {
    RefineConfig config = base;
    if (!input.weights_scheme.empty()) config.weights_scheme = input.weights_scheme;
    return config;
}

/// Применяет ручные правки к списку пиков.
///
/// Ручной пик имеет приоритет: близкий найденный пик убирается, сам ручной
/// пик добавляется. Ручная ширина относится к ближайшему пику.
void applyManualEdits(PreparedProfile& prepared, const ManualEdits& edits) {
    for (const ManualPeakEdit& edit : edits.peaks) {
        const double reach = std::max(0.05, 0.5 * edit.fwhm_deg);
        prepared.peaks.erase(
            std::remove_if(prepared.peaks.begin(), prepared.peaks.end(),
                           [&edit, reach](const Peak& peak) {
                               return std::fabs(peak.two_theta_deg - edit.two_theta_deg) <= reach;
                           }),
            prepared.peaks.end());
        Peak peak;
        peak.two_theta_deg = edit.two_theta_deg;
        peak.intensity = edit.intensity;
        peak.intensity_raw = edit.intensity;
        peak.intensity_corrected = edit.intensity;
        peak.fwhm_deg = edit.fwhm_deg;
        prepared.peaks.push_back(peak);
    }
    for (const PeakWidthEdit& edit : edits.peak_widths) {
        if (!(edit.fwhm_deg > 0.0)) continue;
        std::size_t best = prepared.peaks.size();
        double best_distance = 0.0;
        for (std::size_t i = 0; i < prepared.peaks.size(); ++i) {
            const double distance =
                std::fabs(prepared.peaks[i].two_theta_deg - edit.two_theta_deg);
            if (distance <= 0.5 && (best == prepared.peaks.size() || distance < best_distance)) {
                best = i;
                best_distance = distance;
            }
        }
        if (best < prepared.peaks.size()) prepared.peaks[best].fwhm_deg = edit.fwhm_deg;
    }
    std::sort(prepared.peaks.begin(), prepared.peaks.end(),
              [](const Peak& a, const Peak& b) {
                  return a.two_theta_deg < b.two_theta_deg;
              });
    for (std::size_t i = 0; i < prepared.peaks.size(); ++i) {
        prepared.peaks[i].index = static_cast<int>(i);
    }
}

/// Путь файла в UTF-8: на Windows путь хранится в UTF-16, а ядро читает файл
/// по строке в UTF-8.
std::string utf8Path(const std::filesystem::path& path) {
#if defined(__cpp_char8_t)
    const std::u8string text = path.u8string();
    return std::string(reinterpret_cast<const char*>(text.data()), text.size());
#else
    return path.u8string();
#endif
}

/// Длина волны основной компоненты спектра (Å).
double primaryWavelength(const std::vector<SpectrumComponent>& spectrum) {
    if (spectrum.empty()) return 1.5406;
    return spectrum.front().wavelength_A;
}

/// Средний шаг угловой сетки, ° 2θ.
double gridStep(const std::vector<double>& x) {
    if (x.size() < 2) return 0.0;
    return (x.back() - x.front()) / static_cast<double>(x.size() - 1);
}

/// Параметры оценки качества по умолчанию для данной сетки.
///
/// Окно локального RMSE — 1° 2θ; минимальная ширина компоненты — три шага
/// сетки (пик не может быть уже трёх точек), максимальная — четверть
/// диапазона.
CurveFitOptions defaultCurveFitOptions(const std::vector<double>& x) {
    CurveFitOptions options;
    options.local_window_deg = 1.0;
    options.n_worst = 5;
    const double step = gridStep(x);
    if (step > 0.0) options.fwhm_min = std::max(options.fwhm_min, 3.0 * step);
    if (x.size() > 1) {
        options.fwhm_max = std::min(options.fwhm_max,
                                     0.25 * (x.back() - x.front()));
    }
    return options;
}


/// Перенос групп ядра в контрактные типы прикладного слоя.
///
/// Имена полей контракта (docs/CONTRACT_GROUPS_RU.md) переносятся без
/// изменений: компоненты группы получают устойчивый идентификатор, а
/// признаки надёжности и спектральные поля сохраняются.
std::vector<ObservedGroup> toObservedGroups(const std::vector<CurveGroup>& groups) {
    std::vector<ObservedGroup> out;
    out.reserve(groups.size());
    for (const CurveGroup& group : groups) {
        ObservedGroup observed;
        observed.index = group.index;
        observed.two_theta_deg = group.two_theta_deg;
        observed.intensity = group.intensity;
        observed.fwhm_deg = group.fwhm_deg;
        observed.first_point = group.first_point;
        observed.last_point = group.last_point;
        observed.points = group.points;
        observed.chosen_model = group.chosen_model;
        observed.alternative_model = group.alternative_model;
        observed.decision_reason = group.decision_reason;
        observed.ambiguous = group.ambiguous;
        observed.ambiguity_reason = group.ambiguity_reason;
        observed.total_area = group.total_area;
        observed.total_area_uncertainty = group.total_area_uncertainty;
        for (std::size_t k = 0; k < group.components.size(); ++k) {
            const CurveGroupComponent& source = group.components[k];
            GroupComponent component;
            component.id = "g" + std::to_string(group.index) + "c" +
                           std::to_string(k);
            component.two_theta_deg = source.two_theta_deg;
            component.height = source.height;
            component.fwhm_deg = source.fwhm_deg;
            component.area = source.area;
            component.parameter_source = source.parameter_source;
            component.reliable = source.reliable;
            component.reliability_reason = source.reliability_reason;
            component.reflection_id = source.reflection_id;
            component.spectral_component = source.spectral_component;
            component.spectral_ratio = source.spectral_ratio;
            observed.components.push_back(component);
        }
        out.push_back(observed);
    }
    return out;
}

/// Основная и вторичная линии спектра излучения (Kα1 и Kα2).
struct SpectralPair {
    double primary_A = 0.0;    ///< длина волны основной линии, Å
    double secondary_A = 0.0;  ///< длина волны вторичной линии, Å
    double ratio = 0.0;        ///< отношение I(λ2)/I(λ1)
    /// Пара пригодна к применению.
    bool ok() const {
        return primary_A > 0.0 && secondary_A > 0.0 && ratio > 0.0;
    }
};

/// Основная и вторичная линии спектра.
SpectralPair spectralPairOf(const std::vector<SpectrumComponent>& spectrum) {
    SpectralPair pair;
    for (const SpectrumComponent& component : spectrum) {
        if (component.role == "secondary") {
            pair.secondary_A = component.wavelength_A;
            pair.ratio = component.intensity_ratio;
        } else if (pair.primary_A <= 0.0) {
            pair.primary_A = component.wavelength_A;
        }
    }
    return pair;
}

/// Окно сглаживания в градусах, пересчитанное в точки по шагу сетки.
///
/// Ширина окна в градусах не зависит от шага: при смене файла или шага
/// меняется только число точек окна, а угловой охват фильтра остаётся
/// заданным.
SmoothSettings smoothSettingsFor(const PreparationOptions& options,
                                  const std::vector<double>& x) {
    SmoothSettings settings;
    settings.enabled = options.smooth;
    settings.window_deg = options.smooth_window_deg;
    settings.window_points = options.peaks.smoothing_window_points;
    settings.poly_order = options.peaks.smoothing_polyorder;
    settings.method = options.smooth_method;
    if (settings.window_points < 3) settings.window_points = 3;
    if (settings.window_points % 2 == 0) settings.window_points += 1;
    const double step = gridStep(x);
    if (options.smooth_window_deg > 0.0 && step > 0.0) {
        settings.window_points = denoiseWindowPoints(options.smooth_window_deg, step,
                                                      settings.window_points);
    }
    return settings;
}

}  // namespace

// --- Типы входа подгонки -----------------------------------------------------

FitInput sliceFitInput(const FitInput& input) {
    FitInput out;
    out.sample_id = input.sample_id;
    out.profile_id = input.profile_id;
    out.source_path = input.source_path;
    out.settings_revision = input.settings_revision;
    out.spectrum = input.spectrum;
    out.peaks = input.peaks;
    out.config = input.config;
    out.intensity_source = input.intensity_source;
    out.weights_scheme = input.weights_scheme;
    const std::size_t n = input.x.size();
    for (std::size_t i = 0; i < n; ++i) {
        if (i < input.mask.size() && input.mask[i] == 0) continue;
        out.x.push_back(input.x[i]);
        out.y.push_back(at(input.y, i));
        if (!input.background.empty()) out.background.push_back(at(input.background, i));
        if (!input.background_offset.empty()) {
            out.background_offset.push_back(at(input.background_offset, i));
        }
        if (input.has_sigma) out.sigma.push_back(at(input.sigma, i));
        if (!input.weights.empty()) out.weights.push_back(at(input.weights, i));
        if (!input.corrected.empty()) out.corrected.push_back(at(input.corrected, i));
        if (!input.smoothed.empty()) out.smoothed.push_back(at(input.smoothed, i));
        out.source_index.push_back(i);
    }
    out.has_sigma = input.has_sigma && out.sigma.size() == out.y.size();
    if (!out.has_sigma) out.sigma.clear();
    if (!input.weights.empty() && out.weights.size() != out.y.size()) out.weights.clear();
    return out;
}

std::size_t ProfileComputation::n_selected() const noexcept {
    if (mask.empty()) return x.size();
    std::size_t count = 0;
    for (std::size_t i = 0; i < x.size() && i < mask.size(); ++i) {
        if (mask[i] != 0) ++count;
    }
    return count;
}

bool checkResidualIdentity(const ProfileComputation& computation, std::string& reason,
                            double tolerance) {
    reason.clear();
    if (!computation.ok()) {
        reason = "расчёт не выполнен: " + computation.error;
        return false;
    }
    const std::size_t n = computation.size();
    if (computation.raw.size() != n || computation.background.size() != n ||
        computation.calculated.size() != n || computation.phase_sum.size() != n ||
        computation.residual.size() != n) {
        reason = "массивы результата разной длины: расчёт собран не полностью";
        return false;
    }
    double worst = 0.0;
    std::size_t worst_index = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(computation.residual[i])) continue;
        const double direct = computation.raw[i] -
                              (computation.background[i] + computation.phase_sum[i]);
        const double staged = (computation.raw[i] - computation.background[i]) -
                              computation.phase_sum[i];
        const double scale = 1.0 + std::fabs(computation.raw[i]);
        const double error = std::max(std::fabs(direct - computation.residual[i]),
                                      std::fabs(staged - computation.residual[i]));
        if (error / scale > worst) {
            worst = error / scale;
            worst_index = i;
        }
    }
    if (worst > tolerance) {
        reason = "тождество остатка нарушено в точке " +
                 std::to_string(worst_index) + ": расхождение " +
                 std::to_string(worst) + " (допуск " + std::to_string(tolerance) + ")";
        return false;
    }
    return true;
}

std::size_t FitInput::n_selected() const noexcept {
    if (mask.empty()) return x.size();
    std::size_t count = 0;
    for (std::size_t i = 0; i < x.size() && i < mask.size(); ++i) {
        if (mask[i] != 0) ++count;
    }
    return count;
}

bool FitInput::check(std::string& reason) const {
    reason.clear();
    if (x.empty()) {
        reason = "профиль пуст: нет точек для подгонки";
        return false;
    }
    if (y.size() != x.size()) {
        reason = "число интенсивностей не совпадает с числом углов";
        return false;
    }
    if (!background.empty() && background.size() != x.size()) {
        reason = "число значений фона не совпадает с числом точек профиля";
        return false;
    }
    if (!sigma.empty() && sigma.size() != x.size()) {
        reason = "число неопределённостей не совпадает с числом точек профиля";
        return false;
    }
    if (!mask.empty() && mask.size() != x.size()) {
        reason = "размер маски не совпадает с числом точек профиля";
        return false;
    }
    if (spectrum.empty()) {
        reason = "не задан спектр излучения";
        return false;
    }
    if (has_sigma && sigma.empty()) {
        reason = "заявлена модель неопределённостей, но столбец σ пуст";
        return false;
    }
    if (weights_scheme == kWeightsFromSigma && !has_sigma) {
        reason = "схема весов poisson_from_sigma требует столбца неопределённостей (σ)";
        return false;
    }
    if (n_selected() < 5) {
        reason = "после маски осталось слишком мало точек профиля";
        return false;
    }
    return true;
}

// --- Подготовленный профиль -------------------------------------------------

std::string PreparedProfile::default_weights_scheme() const {
    return has_sigma ? std::string(kWeightsFromSigma) : std::string(kWeightsUnit);
}

FitInput PreparedProfile::make_fit_input(const std::string& profile_id,
                                          const std::string& source_path,
                                          const std::string& weights_scheme) const {
    FitInput input;
    input.profile_id = profile_id;
    input.source_path = source_path;
    input.x = x;
    input.y = raw;
    input.background = background;
    input.sigma = sigma;
    input.has_sigma = has_sigma;
    input.mask = mask;
    input.corrected = corrected;
    input.smoothed = smoothed;
    input.smooth_settings = smooth_settings;
    input.spectrum = spectrum;
    input.weights_scheme =
        weights_scheme.empty() ? default_weights_scheme() : weights_scheme;
    return input;
}

// --- Сервис ------------------------------------------------------------------

Measurement AnalysisService::import_measurement(const std::filesystem::path& input) const {
    Measurement measurement;
    if (input.empty()) {
        measurement.error = "путь к файлу измерения не задан";
        return measurement;
    }
    try {
        const ProfileRead read = readProfileFile(utf8Path(input));
        measurement.warnings = read.warnings;
        if (!read.error.empty()) {
            measurement.error = read.error;
            return measurement;
        }
        measurement.profile = read.profile;
    } catch (const std::exception& error) {
        measurement.error = error.what();
    }
    return measurement;
}

PreparedProfile AnalysisService::prepare_profile(const Measurement& measurement,
                                                 const PreparationOptions& options,
                                                 const ManualEdits& edits) const {
    PreparedProfile prepared;
    if (!measurement.ok()) {
        prepared.error = measurement.error;
        return prepared;
    }
    const Profile& profile = measurement.profile;
    if (profile.size() == 0) {
        prepared.error = "профиль пуст: в файле нет ни одной точки";
        return prepared;
    }
    prepared.warnings = measurement.warnings;
    prepared.x = profile.two_theta_deg;
    prepared.raw = profile.intensity;
    prepared.sigma = profile.sigma;
    prepared.has_sigma = profile.has_sigma && profile.sigma.size() == profile.size();
    prepared.sigma_reason = profile.sigma_reason;
    if (!prepared.has_sigma) prepared.sigma.clear();

    // Фон: опорные точки пользователя имеют приоритет над методом из настроек.
    BackgroundConfig background = options.background;
    std::vector<BackgroundAnchor> anchors = edits.background_anchors;
    if (!anchors.empty()) {
        std::sort(anchors.begin(), anchors.end(),
                  [](const BackgroundAnchor& a, const BackgroundAnchor& b) {
                      return a.two_theta_deg < b.two_theta_deg;
                  });
        if (options.use_manual_background) background.method = "manual";
    }
    const std::vector<double> no_weights;
    try {
        prepared.background =
            computeBackground(prepared.x, prepared.raw, no_weights, background, anchors);
    } catch (const std::exception& error) {
        prepared.error = error.what();
        return prepared;
    }
    prepared.background_method = background.method;

    // Маска точек: по умолчанию все точки входят в анализ. Маска
    // определяется ДО сглаживания: точки вне маски разрывают сигнал на
    // сегменты, и фильтр не переносит интенсивность через такой разрыв.
    prepared.mask.assign(prepared.x.size(), 1);
    if (options.use_mask_range && options.mask_from_deg < options.mask_to_deg) {
        for (std::size_t i = 0; i < prepared.x.size(); ++i) {
            prepared.mask[i] = (prepared.x[i] >= options.mask_from_deg &&
                                 prepared.x[i] <= options.mask_to_deg)
                                   ? 1
                                   : 0;
        }
    }

    // I_corr = I_raw − B: сигнал за вычетом фона.
    prepared.corrected.resize(prepared.raw.size());
    for (std::size_t i = 0; i < prepared.corrected.size(); ++i) {
        prepared.corrected[i] =
            prepared.raw[i] - (i < prepared.background.size() ? prepared.background[i] : 0.0);
    }

    // I_smooth = Smooth(I_corr): сглаживание идёт ПОСЛЕ вычитания фона и
    // ПО СЕГМЕНТАМ сигнала. Выключенное сглаживание — это отсутствие
    // фильтра: в сигнал детекции идёт I_corr без скрытой фильтрации.
    prepared.smooth_settings = smoothSettingsFor(options, prepared.x);
    prepared.segments = signalSegments(prepared.x, prepared.mask);
    if (options.smooth) {
        try {
            prepared.smoothed =
                smoothSegmented(prepared.corrected, prepared.x, prepared.segments,
                                prepared.smooth_settings);
        } catch (const std::exception& error) {
            prepared.error = error.what();
            return prepared;
        }
        prepared.smooth_settings.applied = true;
        int used = prepared.smooth_settings.window_points;
        for (const CurveSegment& segment : prepared.segments) {
            used = std::min(used, effectiveSmoothWindow(prepared.smooth_settings,
                                                         segment.size()));
        }
        prepared.smooth_settings.window_points_used = used;
        prepared.smooth_settings.note =
            "сглаживание по сегментам: фильтр не переносит интенсивность через "
            "разрыв измерения и через точки вне маски";
    } else {
        prepared.smoothed = prepared.corrected;
        prepared.smooth_settings.applied = false;
        prepared.smooth_settings.window_points_used = 0;
        prepared.smooth_settings.note =
            "сглаживание выключено: I_smooth = I_corr (без скрытой фильтрации)";
    }
    // Подавление шума фильтром: по исходному сигналу и по сигналу детекции.
    prepared.noise_gain = estimateNoiseGain(prepared.raw, prepared.smoothed);

    // Спектр излучения: из настроек, иначе из файла измерения.
    prepared.spectrum = options.spectrum;
    if (prepared.spectrum.empty()) prepared.spectrum = profile.spectrum;

    try {
        prepared.peaks = detectPeaks(prepared.x, prepared.raw, prepared.corrected,
                                     prepared.smoothed, prepared.background, options.peaks,
                                     primaryWavelength(prepared.spectrum));
    } catch (const std::exception& error) {
        prepared.error = error.what();
        return prepared;
    }
    applyManualEdits(prepared, edits);
    return prepared;
}

TheoryResult AnalysisService::calculate_theory(const TheoryRequest& request) const {
    // Расчёт выполняет ядро (core/src/theory.cpp): вторая копия формул в
    // прикладном слое не появляется.
    return xrd::calculateTheory(request);
}

ProfileComputation AnalysisService::compute_profile(
    const FitInput& input,
    const std::vector<PhaseModel>& active_phases,
    const RefinementOptions& options) const {
    ProfileComputation computation;
    computation.sample_id = input.sample_id;
    computation.profile_id = input.profile_id;
    computation.source_path = input.source_path;
    computation.settings_revision = input.settings_revision;
    std::string reason;
    if (!input.check(reason)) {
        computation.error = reason;
        return computation;
    }
    if (active_phases.empty()) {
        computation.error = "не выбрано ни одной активной фазы";
        return computation;
    }

    // Срез по маске — тот же для уточнения и для оценки кандидатов.
    const FitInput slice = sliceFitInput(input);
    const std::vector<ReferencePhase> phases = toReferencePhases(active_phases);
    const RefineConfig config = configWithWeights(options.config, input);
    const std::vector<double>* sigma =
        (slice.has_sigma && slice.sigma.size() == slice.y.size()) ? &slice.sigma : nullptr;
    // Фон входит в модель уточнения (background), а вычтенный на
    // предобработке фон (background_offset) возвращает масштаб R-факторов.
    // Так считают и окно, и командная строка.
    const std::vector<double>* background =
        (!slice.background.empty() && slice.background.size() == slice.y.size())
            ? &slice.background
            : nullptr;
    const std::vector<double>* background_offset =
        (!slice.background_offset.empty() && slice.background_offset.size() == slice.y.size())
            ? &slice.background_offset
            : nullptr;
    try {
        computation.refinement = refinePattern(slice.x, slice.y, phases, slice.spectrum,
                                               config, sigma, background, background_offset);
    } catch (const std::exception& error) {
        computation.error = error.what();
        return computation;
    }

    // --- восстановление полной сетки ---------------------------------------
    const std::vector<double>& full_x = input.x;
    computation.x = full_x;
    computation.mask = input.mask;
    if (computation.mask.empty()) computation.mask.assign(full_x.size(), 1);

    // Исходный сигнал: наблюдаемый в шкале расчёта плюс вычтенный фон.
    std::vector<double> raw_full(full_x.size(), 0.0);
    for (std::size_t i = 0; i < full_x.size(); ++i) {
        const double observed = at(input.y, i);
        const double offset = at(input.background_offset, i);
        raw_full[i] = (input.intensity_source == IntensitySource::BackgroundSubtracted)
                          ? observed + offset
                          : observed;
    }
    computation.raw = expandToFullGrid(raw_full, full_x, slice.source_index);

    // Фон образца: модельный фон плюс вычтенный на предобработке.
    std::vector<double> background_full(full_x.size(), 0.0);
    for (std::size_t i = 0; i < full_x.size(); ++i) {
        background_full[i] = at(input.background, i) + at(input.background_offset, i);
    }
    computation.background = expandToFullGrid(background_full, full_x, slice.source_index);

    computation.observed = expandToFullGrid(input.y, full_x, slice.source_index);
    computation.calculated =
        expandToFullGrid(computation.refinement.calculated, full_x, slice.source_index);
    computation.residual =
        expandToFullGrid(computation.refinement.residual, full_x, slice.source_index);

    // Сумма фазовых вкладов: полный расчёт минус фон, вошедший в модель.
    // В режиме «фон вычтен» в модель фона входит ноль, поэтому фазовая
    // сумма равна полному расчёту.
    std::vector<double> model_background_full(full_x.size(), 0.0);
    for (std::size_t i = 0; i < slice.source_index.size(); ++i) {
        const std::size_t index = slice.source_index[i];
        if (index >= model_background_full.size()) continue;
        model_background_full[index] = at(computation.refinement.background, i);
    }
    std::vector<double> phase_sum_full(full_x.size(), 0.0);
    for (std::size_t i = 0; i < full_x.size(); ++i) {
        const double calculated = computation.calculated[i];
        if (!std::isfinite(calculated)) continue;
        phase_sum_full[i] = calculated - model_background_full[i];
    }
    computation.phase_sum = expandToFullGrid(phase_sum_full, full_x, slice.source_index);

    computation.metrics = computation.refinement.metrics;
    computation.has_metrics = true;
    for (const PhaseModel& model : active_phases) {
        computation.phase_ids.push_back(model.phase_id());
    }

    // --- полная кривая: I_corr → I_smooth → I_fit → два остатка ---------
    //
    // В фазовом режиме I_fit — сумма фазовых вкладов над фоном; тот же
    // массив используется и для ΔI_raw, и для ΔI_smooth. Точки вне маски
    // помечаются NaN: они не входят ни в один из остатков.
    computation.curve_mode = "phase";
    computation.peaks = input.peaks;
    computation.smooth_settings = input.smooth_settings;
    computation.segments = signalSegments(full_x, computation.mask);
    computation.corrected = expandToFullGrid(slice.corrected, full_x, slice.source_index);
    computation.smoothed = expandToFullGrid(slice.smoothed, full_x, slice.source_index);
    if (slice.corrected.empty() || slice.smoothed.empty()) {
        // Вход не содержал подготовленной кривой: I_corr и I_smooth
        // достраиваются здесь, по тому же общему порядку (фон → I_corr →
        // I_smooth по сегментам), чтобы полная кривая была посчитана
        // одинаково при любом вызывающем коде.
        std::vector<double> corrected_full(full_x.size(), 0.0);
        for (std::size_t i = 0; i < full_x.size(); ++i) {
            // I_corr = I_raw − B: исходный сигнал и фон берутся из того же
            // результата расчёта, поэтому оба массива согласованы и в
            // режиме «фон вычтен».
            corrected_full[i] = computation.raw[i] - computation.background[i];
        }
        SmoothSettings settings = input.smooth_settings;
        if (settings.window_points < 3) settings.window_points = 3;
        if (settings.window_points % 2 == 0) settings.window_points += 1;
        std::vector<double> smoothed_full;
        if (settings.enabled) {
            smoothed_full = smoothSegmented(corrected_full, full_x, computation.segments,
                                             settings);
            settings.applied = true;
        } else {
            smoothed_full = corrected_full;
            settings.applied = false;
        }
        computation.smooth_settings = settings;
        computation.corrected = corrected_full;
        computation.smoothed = smoothed_full;
    }
    computation.fit_curve = computation.phase_sum;
    computation.residual_raw.assign(full_x.size(), std::numeric_limits<double>::quiet_NaN());
    computation.residual_smooth.assign(full_x.size(), std::numeric_limits<double>::quiet_NaN());
    for (std::size_t i = 0; i < full_x.size(); ++i) {
        if (!std::isfinite(computation.raw[i])) continue;
        if (!std::isfinite(computation.fit_curve[i])) continue;
        computation.residual_raw[i] =
            computation.raw[i] - (computation.background[i] + computation.fit_curve[i]);
    }
    for (std::size_t i = 0; i < full_x.size(); ++i) {
        if (!std::isfinite(computation.smoothed[i])) continue;
        if (!std::isfinite(computation.fit_curve[i])) continue;
        computation.residual_smooth[i] = computation.smoothed[i] - computation.fit_curve[i];
    }
    const std::vector<double>* sigma_ptr =
        (input.has_sigma && input.sigma.size() == input.x.size()) ? &input.sigma : nullptr;
    const CurveFitOptions curve_options = defaultCurveFitOptions(full_x);
    computation.quality =
        computeCurveQuality(full_x, computation.residual_raw, computation.raw,
                            computation.mask, sigma_ptr, input.weights_scheme, curve_options,
                            "raw");
    computation.quality_smooth =
        computeCurveQuality(full_x, computation.residual_smooth, computation.smoothed,
                            computation.mask, sigma_ptr, input.weights_scheme, curve_options,
                            "smooth");
    return computation;
}

// --- Полная кривая ---------------------------------------------------------

ProfileComputation AnalysisService::compute_curve(const CurveRequest& request) const {
    ProfileComputation computation;
    computation.sample_id = request.sample_id;
    computation.profile_id = request.profile_id;
    computation.source_path = request.source_path;
    computation.settings_revision = request.settings_revision;
    const std::size_t n = request.x.size();
    if (n == 0) {
        computation.error = "профиль пуст: нет точек для расчёта";
        return computation;
    }
    if (request.raw.size() != n) {
        computation.error = "число интенсивностей не совпадает с числом углов";
        return computation;
    }

    // --- 1. Фон: считается от исходного сигнала I_raw ---------------------
    std::vector<double> background = request.background;
    if (background.size() != n) {
        const std::vector<double> no_weights;
        try {
            background = computeBackground(request.x, request.raw, no_weights,
                                           request.background_config,
                                           request.background_anchors);
        } catch (const std::exception& error) {
            computation.error = error.what();
            return computation;
        }
    }
    if (background.size() != n) {
        computation.error = "фон рассчитан не на всех точках профиля";
        return computation;
    }

    // --- 2. I_corr = I_raw − B ---------------------------------------------
    std::vector<double> corrected(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) corrected[i] = request.raw[i] - background[i];

    // --- 3. Маска и сегменты сигнала ---------------------------------------
    std::vector<char> mask = request.mask;
    if (mask.size() != n) mask.assign(n, 1);

    // --- 4. I_smooth = Smooth(I_corr), по сегментам -------------------------
    SmoothSettings settings = request.smooth;
    if (settings.window_points < 3) settings.window_points = 3;
    if (settings.window_points % 2 == 0) settings.window_points += 1;
    if (settings.window_deg > 0.0) {
        const double step = gridStep(request.x);
        if (step > 0.0) {
            settings.window_points =
                denoiseWindowPoints(settings.window_deg, step, settings.window_points);
        }
    }
    const std::vector<CurveSegment> segments = signalSegments(request.x, mask);
    std::vector<double> smoothed;
    if (settings.enabled) {
        smoothed = smoothSegmented(corrected, request.x, segments, settings);
        settings.applied = true;
        int used = settings.window_points;
        for (const CurveSegment& segment : segments) {
            used = std::min(used, effectiveSmoothWindow(settings, segment.size()));
        }
        settings.window_points_used = used;
        settings.note =
            "сглаживание по сегментам: фильтр не переносит интенсивность через "
            "разрыв измерения и через точки вне маски";
    } else {
        // Выключенное сглаживание — это отсутствие фильтра.
        smoothed = corrected;
        settings.applied = false;
        settings.window_points_used = 0;
        settings.note = "сглаживание выключено: I_smooth = I_corr (без скрытой фильтрации)";
    }

    // --- 5. Пики ищутся по I_smooth ------------------------------------------
    std::vector<Peak> peaks = request.initial_peaks;
    if (peaks.empty()) {
        try {
            peaks = detectPeaks(request.x, request.raw, corrected, smoothed, background,
                                 request.peaks, request.wavelength_A);
        } catch (const std::exception& error) {
            computation.error = error.what();
            return computation;
        }
    }

    // --- 6. Режим модели -----------------------------------------------------
    if (request.mode == CurveMode::Phase) {
        // Фазовый режим: тот же вход подгонки, что и уточнение, — поэтому
        // числа окна и командной строки совпадают.
        FitInput input;
        input.sample_id = request.sample_id;
        input.profile_id = request.profile_id;
        input.source_path = request.source_path;
        input.settings_revision = request.settings_revision;
        input.x = request.x;
        input.y = request.raw;
        input.background = background;
        input.background_offset.assign(n, 0.0);
        input.corrected = corrected;
        input.smoothed = smoothed;
        input.smooth_settings = settings;
        input.mask = mask;
        input.sigma = request.sigma;
        input.has_sigma = request.has_sigma && request.sigma.size() == n;
        input.weights.assign(n, 1.0);
        input.peaks = peaks;
        input.spectrum = request.spectrum;
        input.config = request.refinement.config;
        input.intensity_source = IntensitySource::Raw;
        input.weights_scheme = request.weights_scheme;
        return compute_profile(input, request.phases, request.refinement);
    }

    // Эмпирический режим: совместная подгонка компонент по всему диапазону.
    std::vector<double> weights(n, 1.0);
    if (request.has_sigma && request.sigma.size() == n) {
        for (std::size_t i = 0; i < n; ++i) {
            const double value = request.sigma[i];
            weights[i] = (std::isfinite(value) && value > 0.0) ? 1.0 / (value * value) : 1.0;
        }
    }
    CurveFitOptions fit_options = request.fit;
    if (fit_options.local_window_deg <= 0.0) {
        fit_options = defaultCurveFitOptions(request.x);
    }
    std::string fit_error;
    const CurveFit fit = fitEmpiricalCurve(request.x, smoothed, mask, peaks, weights,
                                           fit_options, fit_error);
    if (!fit_error.empty()) {
        computation.error = fit_error;
        return computation;
    }

    computation.x = request.x;
    computation.raw = request.raw;
    computation.background = background;
    computation.mask = mask;
    computation.corrected = corrected;
    computation.smoothed = smoothed;
    computation.fit_curve = fit.fit;
    computation.observed = request.raw;
    computation.phase_sum = fit.fit;
    computation.calculated.resize(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        computation.calculated[i] = background[i] + fit.fit[i];
    }
    computation.residual_raw.assign(n, std::numeric_limits<double>::quiet_NaN());
    computation.residual_smooth.assign(n, std::numeric_limits<double>::quiet_NaN());
    for (std::size_t i = 0; i < n; ++i) {
        if (mask[i] == 0) continue;
        computation.residual_raw[i] = request.raw[i] - computation.calculated[i];
        computation.residual_smooth[i] = smoothed[i] - fit.fit[i];
    }
    computation.residual = computation.residual_raw;
    computation.curve_mode = "empirical";
    computation.smooth_settings = settings;
    computation.segments = segments;
    computation.components = fit.components;
    computation.peaks = peaks;

    // --- Разбор перекрывающихся профилей: группы и выбор модели -----------
    //
    // Группы ищутся на сглаженной кривой по сегментам сигнала; для каждой
    // группы проверяются простая (одна псевдо-Войга) и расширенная (две
    // перекрывающиеся компоненты) модели. По умолчанию остаётся простая
    // модель: расширенная принимается, только если выполнены ВСЕ условия
    // правила принятия.
    xrd::CurveModelSelection selection;
    if (request.analyze_groups) {
        selection = xrd::analyzeObservedGroups(request.x, smoothed, mask, segments,
                                                fit_options, request.groups);
    } else {
        selection.mode = "disabled";
        selection.note = "разбор перекрывающихся профилей не выполнялся";
    }

    // Спектральная пара Kα1/Kα2 — одно отражение: общий reflection_id и
    // отношение интенсивностей, а не два независимых свидетельства.
    const SpectralPair pair = spectralPairOf(request.spectrum);
    if (request.spectral_pair && pair.ok()) {
        for (xrd::CurveGroup& group : selection.groups) {
            xrd::attachSpectralPair(group, pair.primary_A, pair.secondary_A,
                                     pair.ratio);
        }
    }

    computation.observed_groups = toObservedGroups(selection.groups);
    computation.group_components.clear();
    for (const xrd::ObservedGroup& group : computation.observed_groups) {
        for (const xrd::GroupComponent& component : group.components) {
            computation.group_components.push_back(component);
        }
    }
    computation.model_selection = selection;

    // Сводка решения по группам: принятая модель, суммарная площадь и
    // признак неоднозначности.
    int n_single = 0;
    int n_extended = 0;
    computation.chosen_model.clear();
    computation.alternative_model.clear();
    computation.decision_reason.clear();
    computation.ambiguity_reason.clear();
    computation.ambiguous = false;
    computation.total_area = 0.0;
    for (const xrd::ObservedGroup& group : computation.observed_groups) {
        if (group.chosen_model == "extended") {
            ++n_extended;
        } else {
            ++n_single;
        }
        if (computation.alternative_model.empty() && !group.alternative_model.empty()) {
            computation.alternative_model = group.alternative_model;
        }
        computation.total_area += group.total_area;
        if (group.ambiguous) {
            computation.ambiguous = true;
            if (computation.ambiguity_reason.empty()) {
                computation.ambiguity_reason = group.ambiguity_reason;
            }
        }
    }
    if (n_single > 0 && n_extended > 0) {
        computation.chosen_model = "mixed";
    } else if (n_extended > 0) {
        computation.chosen_model = "extended";
    } else if (n_single > 0) {
        computation.chosen_model = "single";
    }
    computation.decision_reason =
        "наблюдаемых групп: " + std::to_string(n_single + n_extended) +
        "; простая модель: " + std::to_string(n_single) +
        "; расширенная модель: " + std::to_string(n_extended) +
        "; отклонено расширенных моделей: " +
        std::to_string(selection.n_extended_rejected) +
        "; время разбора: " + std::to_string(selection.elapsed_ms) + " мс";
    const std::vector<double>* sigma_ptr =
        (request.has_sigma && request.sigma.size() == n) ? &request.sigma : nullptr;
    computation.quality =
        computeCurveQuality(request.x, computation.residual_raw, request.raw, mask,
                            sigma_ptr, request.weights_scheme, fit_options, "raw");
    computation.quality_smooth =
        computeCurveQuality(request.x, computation.residual_smooth, smoothed, mask,
                            sigma_ptr, request.weights_scheme, fit_options, "smooth");
    computation.has_metrics = false;
    return computation;
}

RefinementResult AnalysisService::refine(const FitInput& input,
                                         const std::vector<PhaseModel>& active_phases,
                                         const RefinementOptions& options) const {
    RefinementResult result;
    // Уточнение идёт через единый результат расчёта: тот же путь, что и в
    // окне, и тот же, что в командной строке.
    const ProfileComputation computation =
        compute_profile(input, active_phases, options);
    if (!computation.ok()) {
        result.error = computation.error;
        return result;
    }
    result.refinement = computation.refinement;
    if (options.quantify) {
        try {
            const std::vector<ReferencePhase> phases = toReferencePhases(active_phases);
            result.quantification = quantifyPhases(phases, result.refinement.phases);
            result.has_quantification = true;
        } catch (const std::exception& error) {
            result.error = error.what();
            return result;
        }
    }
    return result;
}

RankingResult AnalysisService::rank_candidates(const FitInput& input,
                                                const std::vector<PhaseModel>& active_phases,
                                                const std::vector<PhaseModel>& candidates,
                                                const RefinementOptions& options,
                                                const RankingOptions& ranking) const {
    RankingResult result;
    std::string reason;
    if (!input.check(reason)) {
        result.error = reason;
        return result;
    }
    if (candidates.empty()) {
        result.error = "нет кандидатов для оценки";
        return result;
    }
    std::vector<ReferencePhase> candidate_phases = toReferencePhases(candidates);
    if (ranking.limit > 0 && candidate_phases.size() > ranking.limit) {
        candidate_phases.resize(ranking.limit);
    }
    const std::vector<ReferencePhase> active = toReferencePhases(active_phases);

    // Тот же срез, тот же фон и та же подгонка, что и в refine(): Rwp
    // кандидатов измеряется в той же шкале, что и Rwp уточнения.
    const FitInput slice = sliceFitInput(input);
    const RefineConfig config = configWithWeights(options.config, input);
    const std::vector<double>* sigma =
        (slice.has_sigma && slice.sigma.size() == slice.y.size()) ? &slice.sigma : nullptr;
    xrd::TrialOptions trial;
    if (!slice.background.empty() && slice.background.size() == slice.y.size()) {
        trial.background = &slice.background;
    }
    if (!slice.background_offset.empty() &&
        slice.background_offset.size() == slice.y.size()) {
        trial.background_offset = &slice.background_offset;
    }
    if (!slice.peaks.empty()) trial.observed_peaks = &slice.peaks;
    if (!slice.weights.empty() && slice.weights.size() == slice.y.size()) {
        trial.weights = &slice.weights;
    }
    try {
        result.candidates = xrd::ranking::rankCandidates(
            slice.x, slice.y, active, candidate_phases, slice.spectrum, config, sigma,
            ranking.min_delta_rwp_percent_points, ranking.min_exclusive_matches,
            &result.unmatched_ref, &result.unmatched_obs, trial);
    } catch (const std::exception& error) {
        result.error = error.what();
        return result;
    }
    if (!result.candidates.empty()) {
        result.rwp_before = result.candidates.front().rwp_before;
        result.weights_scheme = config.weights_scheme;
    }
    return result;
}

}  // namespace xrd
