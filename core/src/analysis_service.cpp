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

#include <algorithm>
#include <cmath>
#include <exception>
#include <utility>

namespace xrd {
namespace {

/// Срез входа подгонки по маске: сигнал за вычетом применённого фона.
///
/// Фон вычитается здесь, а не внутри движка, — чтобы refine() и
/// rank_candidates() получали буквально один и тот же сигнал.
struct FitSlice {
    std::vector<double> x;       ///< углы 2θ выбранных точек, °
    std::vector<double> y;       ///< сигнал за вычетом фона
    std::vector<double> sigma;   ///< неопределённости выбранных точек
    bool has_sigma = false;      ///< пригодна ли модель неопределённостей
};

/// Срез FitInput по маске с вычитанием применённого фона.
FitSlice sliceForFit(const FitInput& input) {
    FitSlice slice;
    const std::size_t n = input.x.size();
    slice.x.reserve(n);
    slice.y.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (i < input.mask.size() && input.mask[i] == 0) continue;
        slice.x.push_back(input.x[i]);
        double value = input.y[i];
        if (i < input.background.size()) value -= input.background[i];
        slice.y.push_back(value);
        if (input.has_sigma && i < input.sigma.size()) {
            slice.sigma.push_back(input.sigma[i]);
        }
    }
    slice.has_sigma = input.has_sigma && slice.sigma.size() == slice.y.size();
    if (!slice.has_sigma) slice.sigma.clear();
    return slice;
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

}  // namespace

// --- Типы входа подгонки -----------------------------------------------------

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

    prepared.corrected.resize(prepared.raw.size());
    for (std::size_t i = 0; i < prepared.corrected.size(); ++i) {
        prepared.corrected[i] =
            prepared.raw[i] - (i < prepared.background.size() ? prepared.background[i] : 0.0);
    }

    // Сигнал детекции — сглаженный исходный сигнал (как в окне и в команде peaks).
    if (options.smooth) {
        try {
            prepared.smoothed =
                savgolSmooth(prepared.raw, options.peaks.smoothing_window_points,
                             options.peaks.smoothing_polyorder);
        } catch (const std::exception& error) {
            prepared.error = error.what();
            return prepared;
        }
    } else {
        prepared.smoothed = prepared.raw;
    }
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

    // Маска точек: по умолчанию все точки входят в анализ.
    prepared.mask.assign(prepared.x.size(), 1);
    if (options.use_mask_range && options.mask_from_deg < options.mask_to_deg) {
        for (std::size_t i = 0; i < prepared.x.size(); ++i) {
            prepared.mask[i] = (prepared.x[i] >= options.mask_from_deg &&
                                 prepared.x[i] <= options.mask_to_deg)
                                   ? 1
                                   : 0;
        }
    }
    return prepared;
}

TheoryResult AnalysisService::calculate_theory(const TheoryRequest& request) const {
    // Расчёт выполняет ядро (core/src/theory.cpp): вторая копия формул в
    // прикладном слое не появляется.
    return xrd::calculateTheory(request);
}

RefinementResult AnalysisService::refine(const FitInput& input,
                                         const std::vector<PhaseModel>& active_phases,
                                         const RefinementOptions& options) const {
    RefinementResult result;
    std::string reason;
    if (!input.check(reason)) {
        result.error = reason;
        return result;
    }
    if (active_phases.empty()) {
        result.error = "не выбрано ни одной активной фазы";
        return result;
    }
    const FitSlice slice = sliceForFit(input);
    const std::vector<ReferencePhase> phases = toReferencePhases(active_phases);
    const RefineConfig config = configWithWeights(options.config, input);
    const std::vector<double>* sigma = slice.has_sigma ? &slice.sigma : nullptr;
    try {
        result.refinement =
            refinePattern(slice.x, slice.y, phases, input.spectrum, config, sigma);
    } catch (const std::exception& error) {
        result.error = error.what();
        return result;
    }
    if (options.quantify) {
        try {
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

    // Тот же срез и та же подгонка, что и в refine(): Rwp кандидатов измеряется
    // в той же шкале, что и Rwp уточнения.
    const FitSlice slice = sliceForFit(input);
    const RefineConfig config = configWithWeights(options.config, input);
    const std::vector<double>* sigma = slice.has_sigma ? &slice.sigma : nullptr;
    try {
        result.candidates = rankCandidates(
            slice.x, slice.y, active, candidate_phases, input.spectrum, config, sigma,
            ranking.min_delta_rwp_percent_points, ranking.min_exclusive_matches,
            &result.unmatched_ref, &result.unmatched_obs);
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
