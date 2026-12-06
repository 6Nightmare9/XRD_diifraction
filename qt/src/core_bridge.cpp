#include "core_bridge.hpp"

#include "xrd/args.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <type_traits>
#include <utility>

#include "xrd/cif.hpp"
#include "xrd/crystal.hpp"
#include "xrd/csv.hpp"
#include "xrd/json.hpp"
#include "xrd/model_io.hpp"
#include "xrd/reference.hpp"

namespace xrdqt {

namespace {

/// Разбор числа с запятой в качестве десятичного разделителя.
double toDouble(const std::string& text, double fallback = 0.0) {
    std::string s = text;
    std::replace(s.begin(), s.end(), ',', '.');
    try {
        return std::stod(s);
    } catch (...) {
        return fallback;
    }
}

int toInt(const std::string& text, int fallback = 0) {
    try {
        return static_cast<int>(std::stol(text));
    } catch (...) {
        return fallback;
    }
}

std::string trim(const std::string& text) {
    const char* spaces = " \t\r\n";
    const std::size_t begin = text.find_first_not_of(spaces);
    if (begin == std::string::npos) return std::string();
    const std::size_t end = text.find_last_not_of(spaces);
    return text.substr(begin, end - begin + 1);
}

/// Разбор «1,1,1» или «1 1 1» в тройку индексов.
bool parseHkl(const std::string& text, xrd::Hkl& hkl) {
    std::vector<int> values;
    std::string current;
    for (const char ch : text) {
        if (ch == ',' || ch == ' ' || ch == '\t' || ch == ';') {
            if (!current.empty()) {
                values.push_back(toInt(current));
                current.clear();
            }
        } else {
            current.push_back(ch);
        }
    }
    if (!current.empty()) values.push_back(toInt(current));
    if (values.size() < 3) return false;
    hkl.h = values[0];
    hkl.k = values[1];
    hkl.l = values[2];
    return true;
}


/// Форматирование числа для интерфейса и отчёта.
std::string formatValue(double value, int precision) {
    std::ostringstream stream;
    stream.setf(std::ios::fixed);
    stream.precision(precision);
    stream << value;
    return stream.str();
}

/// Текст «hkl @ 2θ» для диагностики.
std::string lineLabel(const xrd::Hkl& hkl, double two_theta) {
    std::ostringstream out;
    out << "(" << hkl.h << " " << hkl.k << " " << hkl.l << ") @ "
        << formatValue(two_theta, 3) << "°";
    return out.str();
}

/// Признак наличия в структуре метрик отдельного поля has_chi2_red.
/// Нужен, чтобы код одинаково собирался до и после появления этого поля в
/// ядре: пока поля нет, χ²red определяется общим признаком has_chi2.
template <typename T, typename = void>
struct HasChi2RedFlag : std::false_type {};

template <typename T>
struct HasChi2RedFlag<T, std::void_t<decltype(std::declval<const T&>().has_chi2_red)>>
    : std::true_type {};

/// Признак наличия отдельной причины недоступности χ²red.
template <typename T, typename = void>
struct HasChi2RedReason : std::false_type {};

template <typename T>
struct HasChi2RedReason<
    T, std::void_t<decltype(std::declval<const T&>().chi2_red_reason)>>
    : std::true_type {};

/// Посчитана ли χ²red. χ²red — отдельная величина: она требует положительного
/// числа степеней свободы (N − P), поэтому при N ≤ P недоступна, даже если χ²
/// посчитана.
template <typename M>
bool chi2RedAvailable(const M& metrics) {
    if constexpr (HasChi2RedFlag<M>::value) {
        return metrics.has_chi2_red;
    } else {
        return metrics.has_chi2;
    }
}

/// Причина недоступности χ²red (пустая, если величина посчитана).
template <typename M>
std::string chi2RedReason(const M& metrics) {
    std::string reason;
    if constexpr (HasChi2RedReason<M>::value) {
        reason = metrics.chi2_red_reason;
    }
    if (reason.empty()) reason = metrics.chi2_reason;
    return reason;
}

/// Приоритет решения: подтверждённые кандидаты выше неоднозначных.
int decisionPriority(const std::string& decision) {
    if (decision == "recommended") return 0;
    if (decision == "active") return 1;
    if (decision == "ambiguous") return 2;
    return 3;
}

/// Запись наблюдаемых групп в JSON (аддитивно: блок «groups»).
///
/// Формат повторяет контракт docs/CONTRACT_GROUPS_RU.md: поля групп и
/// компонент называются так же, как в контракте.
xrd::Json groupsJson(const std::vector<ObservedGroupView>& groups) {
    xrd::Json array = xrd::Json::array();
    for (const ObservedGroupView& group : groups) {
        xrd::Json item = xrd::Json::object();
        item.set("index", xrd::Json::integer(static_cast<long long>(group.index)));
        item.set("two_theta_deg", xrd::Json::number(group.two_theta_deg));
        item.set("intensity", xrd::Json::number(group.intensity));
        item.set("fwhm_deg", xrd::Json::number(group.fwhm_deg));
        item.set("first_point",
                 xrd::Json::integer(static_cast<long long>(group.first_point)));
        item.set("last_point",
                 xrd::Json::integer(static_cast<long long>(group.last_point)));
        xrd::Json points = xrd::Json::array();
        for (const std::size_t point : group.points) {
            points.push(xrd::Json::integer(static_cast<long long>(point)));
        }
        item.set("points", points);
        item.set("chosen_model", xrd::Json::string(group.chosen_model));
        item.set("alternative_model",
                 group.alternative_model.empty()
                     ? xrd::Json::null()
                     : xrd::Json::string(group.alternative_model));
        item.set("decision_reason", xrd::Json::string(group.decision_reason));
        item.set("ambiguous", xrd::Json::boolean(group.ambiguous));
        item.set("ambiguity_reason",
                 group.ambiguity_reason.empty()
                     ? xrd::Json::null()
                     : xrd::Json::string(group.ambiguity_reason));
        item.set("total_area", xrd::Json::number(group.total_area));
        item.set("total_area_uncertainty",
                 xrd::Json::number(group.total_area_uncertainty));
        xrd::Json components = xrd::Json::array();
        for (const GroupComponentView& component : group.components) {
            xrd::Json entry = xrd::Json::object();
            entry.set("id", xrd::Json::string(component.id));
            entry.set("two_theta_deg", xrd::Json::number(component.two_theta_deg));
            entry.set("height", xrd::Json::number(component.height));
            entry.set("fwhm_deg", xrd::Json::number(component.fwhm_deg));
            entry.set("area", xrd::Json::number(component.area));
            entry.set("parameter_source",
                      xrd::Json::string(component.parameter_source));
            entry.set("reliable", xrd::Json::boolean(component.reliable));
            entry.set("reliability_reason",
                      component.reliability_reason.empty()
                          ? xrd::Json::null()
                          : xrd::Json::string(component.reliability_reason));
            entry.set("reflection_id",
                      component.reflection_id.empty()
                          ? xrd::Json::null()
                          : xrd::Json::string(component.reflection_id));
            entry.set("spectral_component",
                      component.spectral_component.empty()
                          ? xrd::Json::null()
                          : xrd::Json::string(component.spectral_component));
            entry.set("spectral_ratio", xrd::Json::number(component.spectral_ratio));
            entry.set("phase_id",
                      component.phase_id.empty()
                          ? xrd::Json::null()
                          : xrd::Json::string(component.phase_id));
            xrd::Json hkl = xrd::Json::array();
            for (const int value : component.hkl) hkl.push(xrd::Json::integer(value));
            entry.set("hkl", hkl);
            components.push(entry);
        }
        item.set("components", components);
        array.push(item);
    }
    return array;
}

/// Чтение наблюдаемых групп из JSON (блок «groups»).
///
/// Отсутствующий блок — не ошибка: старые проекты (xrdtoolkit/2, xrdtoolkit/3
/// без групп) читаются, а группы пересобираются по восстановленным
/// компонентам.
std::vector<ObservedGroupView> readGroups(const xrd::Json& array) {
    std::vector<ObservedGroupView> groups;
    for (std::size_t i = 0; i < array.size(); ++i) {
        const xrd::Json& item = array.at(i);
        ObservedGroupView group;
        group.index = static_cast<std::size_t>(item["index"].asInt(0));
        group.two_theta_deg = item["two_theta_deg"].asNumber(0.0);
        group.intensity = item["intensity"].asNumber(0.0);
        group.fwhm_deg = item["fwhm_deg"].asNumber(0.0);
        group.first_point = static_cast<std::size_t>(item["first_point"].asInt(0));
        group.last_point = static_cast<std::size_t>(item["last_point"].asInt(0));
        const xrd::Json& points = item["points"];
        for (std::size_t k = 0; k < points.size(); ++k) {
            group.points.push_back(static_cast<std::size_t>(points.at(k).asInt(0)));
        }
        group.chosen_model = item["chosen_model"].asString("single");
        group.alternative_model = item["alternative_model"].asString("");
        group.decision_reason = item["decision_reason"].asString("");
        group.ambiguous = item["ambiguous"].asBool(false);
        group.ambiguity_reason = item["ambiguity_reason"].asString("");
        group.total_area = item["total_area"].asNumber(0.0);
        group.total_area_uncertainty =
            item["total_area_uncertainty"].asNumber(0.0);
        const xrd::Json& components = item["components"];
        for (std::size_t k = 0; k < components.size(); ++k) {
            const xrd::Json& entry = components.at(k);
            GroupComponentView component;
            component.id = entry["id"].asString("");
            component.two_theta_deg = entry["two_theta_deg"].asNumber(0.0);
            component.height = entry["height"].asNumber(0.0);
            component.fwhm_deg = entry["fwhm_deg"].asNumber(0.0);
            component.area = entry["area"].asNumber(0.0);
            component.parameter_source = entry["parameter_source"].asString("detected");
            component.reliable = entry["reliable"].asBool(true);
            component.reliability_reason = entry["reliability_reason"].asString("");
            component.reflection_id = entry["reflection_id"].asString("");
            component.spectral_component = entry["spectral_component"].asString("");
            component.spectral_ratio = entry["spectral_ratio"].asNumber(0.0);
            component.phase_id = entry["phase_id"].asString("");
            const xrd::Json& hkl = entry["hkl"];
            for (std::size_t t = 0; t < hkl.size(); ++t) {
                component.hkl.push_back(static_cast<int>(hkl.at(t).asInt(0)));
            }
            group.components.push_back(component);
        }
        groups.push_back(group);
    }
    return groups;
}

}  // namespace

// --- Спектр излучения --------------------------------------------------------
//
// Модель излучения живёт в ядре (core/src/radiation.hpp): окно и командная
// строка выбирают источник одним и тем же кодом. Здесь только заполняются
// поля спецификации по данным измерения.

// --- Загрузка профиля --------------------------------------------------------

bool Bridge::loadProfile(const std::string& path, std::string& error) {
    const xrd::ProfileRead read = xrd::readProfileFile(path);
    if (!read.error.empty()) {
        error = read.error;
        return false;
    }
    Sample fresh;
    fresh.loaded = true;
    fresh.path = path;
    fresh.label = path;
    // Идентификатор образца: к нему привязывается результат фоновой задачи,
    // чтобы поздний результат не записался поверх актуального.
    fresh.sample_id = read.profile.sample_id.empty() ? path : read.profile.sample_id;
    fresh.x = read.profile.two_theta_deg;
    fresh.raw = read.profile.intensity;
    fresh.y = fresh.raw;
    fresh.sigma = read.profile.sigma;
    fresh.has_sigma = read.profile.has_sigma &&
                      fresh.sigma.size() == fresh.raw.size();
    fresh.sigma_reason = read.profile.sigma_reason;
    fresh.mask.assign(fresh.x.size(), 1);
    // Излучение: по умолчанию — из заголовка файла.
    fresh.radiation.mode = xrd::RadiationMode::FromHeader;
    if (!read.profile.spectrum.empty()) {
        const xrd::SpectrumComponent& first = read.profile.spectrum.front();
        fresh.radiation.header_lambda_A = first.wavelength_A;
        fresh.radiation.has_header_lambda = first.wavelength_A > 0.0;
        fresh.radiation.header_source = "заголовок файла";
        fresh.radiation.lambda1_A = first.wavelength_A;
    } else {
        fresh.radiation.has_header_lambda = false;
        fresh.radiation.header_reason =
            read.profile.wavelength_reason.empty()
                ? "в заголовке файла нет длины волны"
                : read.profile.wavelength_reason;
    }
    sample = fresh;
    updateSpectrum();
    return recompute(error);
}

// --- Фон ---------------------------------------------------------------------

bool Bridge::computeBackground(std::string& error) {
    if (sample.x.empty()) {
        error = "профиль не загружен";
        return false;
    }
    if (sample.raw.size() != sample.x.size()) {
        error = "исходный сигнал не соответствует сетке 2θ";
        return false;
    }
    xrd::BackgroundConfig config;
    config.method = sample.background_manual ? "manual" : sample.background_method;
    config.degree = sample.background_degree;
    config.interpolation = sample.interpolation;
    config.boundary = sample.boundary;
    std::vector<xrd::BackgroundAnchor> anchors;
    for (const Anchor& anchor : sample.anchors) {
        xrd::BackgroundAnchor item;
        item.two_theta_deg = anchor.two_theta_deg;
        item.intensity = anchor.intensity;
        anchors.push_back(item);
    }
    const std::vector<double> weights;
    // Фон считается всегда от исходных интенсивностей (sample.raw), а не от
    // уже скорректированного сигнала: повторное применение фона даёт тот же
    // результат и не «съедает» фон дважды.
    sample.background = xrd::computeBackground(sample.x, sample.raw, weights, config,
                                               anchors);
    if (sample.background.size() != sample.raw.size()) {
        error = "фон рассчитан не на всех точках профиля";
        return false;
    }
    sample.corrected.resize(sample.raw.size());
    for (std::size_t i = 0; i < sample.raw.size(); ++i) {
        sample.corrected[i] = sample.raw[i] - sample.background[i];
    }
    // Рабочий сигнал: либо исходный, либо за вычетом фона.
    sample.y = sample.subtract_background ? sample.corrected : sample.raw;
    updateWeights();
    return true;
}

// --- Пики --------------------------------------------------------------------

void Bridge::pushUndoState() {
    UndoState state;
    state.anchors = sample.anchors;
    state.manual_peaks = sample.manual_peaks;
    state.peak_widths = sample.peak_widths;
    // Режим фона — часть ручных правок: без него отмена правки оставляла
    // образец в ручном режиме с пустым набором опорных точек.
    state.background_manual = sample.background_manual;
    undo_states_.push_back(state);
    // История не растёт бесконечно: достаточно двадцати шагов назад.
    if (undo_states_.size() > 20) undo_states_.erase(undo_states_.begin());
}

bool Bridge::undoLastEdit(std::string& error) {
    if (undo_states_.empty()) {
        error = "отменять нечего";
        return false;
    }
    const UndoState state = undo_states_.back();
    undo_states_.pop_back();
    sample.anchors = state.anchors;
    sample.manual_peaks = state.manual_peaks;
    sample.peak_widths = state.peak_widths;
    sample.background_manual = state.background_manual;
    return true;
}

void Bridge::setDenoiseOptions(const xrd::DenoiseOptions& options) {
    denoise_options_ = options;
}

bool Bridge::detectPeaks(std::string& error) {
    if (sample.x.empty()) {
        error = "профиль не загружен";
        return false;
    }
    // Порядок обработки: фон → I_corr = I_raw − B → I_smooth = Smooth(I_corr)
    // → пики по I_smooth.
    //
    // Сглаживание применяется к сигналу ЗА ВЫЧЕТОМ ФОНА и ПО СЕГМЕНТАМ:
    // фильтр не переносит интенсивность через разрыв измерения и через
    // точки вне маски. Выключенное сглаживание — это отсутствие фильтра:
    // сигнал детекции равен I_corr без скрытой фильтрации.
    xrd::SmoothSettings settings;
    settings.enabled = denoise_options_.enabled;
    settings.window_deg = smooth_window_deg_;
    settings.window_points = denoise_options_.window_points;
    settings.poly_order = denoise_options_.poly_order;
    if (settings.window_points < 3) settings.window_points = 3;
    if (settings.window_points % 2 == 0) settings.window_points += 1;
    if (settings.poly_order < 1) settings.poly_order = 1;
    if (settings.poly_order >= settings.window_points) {
        settings.poly_order = settings.window_points - 1;
    }
    sample.segments = xrd::signalSegments(sample.x, sample.mask);
    if (settings.enabled) {
        sample.smoothed = xrd::smoothSegmented(sample.corrected, sample.x,
                                                sample.segments, settings);
        settings.applied = true;
        int used = settings.window_points;
        for (const xrd::CurveSegment& segment : sample.segments) {
            used = std::min(used, xrd::effectiveSmoothWindow(settings, segment.size()));
        }
        settings.window_points_used = used;
        settings.note =
            "сглаживание по сегментам: фильтр не переносит интенсивность через "
            "разрыв измерения и через точки вне маски";
    } else {
        sample.smoothed = sample.corrected;
        settings.applied = false;
        settings.window_points_used = 0;
        settings.note = "сглаживание выключено: I_smooth = I_corr (без скрытой фильтрации)";
    }
    sample.smooth_settings = settings;
    int window_points = settings.window_points;
    int poly_order = settings.poly_order;
    xrd::PeakConfig config;
    config.threshold_mode = "fraction";
    config.min_height_fraction = 0.02;
    config.min_prominence_fraction = 0.02;
    config.min_distance_deg = 0.3;
    config.smoothing_window_points = window_points;
    config.smoothing_polyorder = poly_order;
    const double lambda = sample.radiation.primaryWavelength();
    sample.peaks = xrd::detectPeaks(sample.x, sample.raw, sample.corrected,
                                    sample.smoothed, sample.background, config,
                                    lambda);
    // Пики вне маски в анализ не входят.
    if (!sample.mask.empty()) {
        std::vector<xrd::Peak> kept;
        for (const xrd::Peak& peak : sample.peaks) {
            bool visible = true;
            for (std::size_t i = 0; i < sample.x.size(); ++i) {
                if (sample.x[i] > peak.two_theta_deg) continue;
                visible = sample.mask[i] != 0;
                break;
            }
            if (visible) kept.push_back(peak);
        }
        sample.peaks = kept;
    }
    return true;
}

void Bridge::setSmoothWindowDeg(double width_deg) {
    // Ширина окна в градусах не зависит от шага сетки: меняется только
    // число точек окна, а угловой охват фильтра остаётся заданным.
    smooth_window_deg_ = (width_deg > 0.0) ? width_deg : 0.0;
    if (smooth_window_deg_ > 0.0 && sample.x.size() > 1) {
        const double step = (sample.x.back() - sample.x.front()) /
                            static_cast<double>(sample.x.size() - 1);
        if (step > 0.0) {
            denoise_options_.window_points = xrd::denoiseWindowPoints(
                smooth_window_deg_, step, denoise_options_.window_points);
        }
    }
}

bool Bridge::computeEmpiricalCurve(std::string& error) {
    if (sample.x.empty()) {
        error = "профиль не загружен";
        return false;
    }
    const std::size_t n = sample.x.size();
    std::vector<char> mask = sample.mask;
    if (mask.size() != n) mask.assign(n, 1);
    xrd::CurveFitOptions options;
    options.local_window_deg = 1.0;
    options.n_worst = 5;
    const std::vector<double> weights(n, 1.0);
    std::string fit_error;
    const xrd::CurveFit fit = xrd::fitEmpiricalCurve(sample.x, sample.smoothed, mask,
                                                      sample.peaks, weights, options,
                                                      fit_error);
    if (!fit_error.empty()) {
        error = fit_error;
        return false;
    }
    sample.fit_curve = fit.fit;
    sample.components = fit.components;
    sample.curve_mode = "empirical";
    sample.residual_raw.assign(n, std::numeric_limits<double>::quiet_NaN());
    sample.residual_smooth.assign(n, std::numeric_limits<double>::quiet_NaN());
    for (std::size_t i = 0; i < n; ++i) {
        if (mask[i] == 0) continue;
        const double background =
            (i < sample.background.size()) ? sample.background[i] : 0.0;
        const double smoothed =
            (i < sample.smoothed.size()) ? sample.smoothed[i] : 0.0;
        const double fit_value = (i < fit.fit.size()) ? fit.fit[i] : 0.0;
        sample.residual_raw[i] = sample.raw[i] - (background + fit_value);
        sample.residual_smooth[i] = smoothed - fit_value;
    }
    const std::vector<double>* sigma =
        (sample.has_sigma && sample.sigma.size() == n) ? &sample.sigma : nullptr;
    sample.quality = xrd::computeCurveQuality(sample.x, sample.residual_raw, sample.raw,
                                               mask, sigma, sample.weights_scheme, options,
                                               "raw");
    sample.quality_smooth =
        xrd::computeCurveQuality(sample.x, sample.residual_smooth, sample.smoothed, mask,
                                  sigma, sample.weights_scheme, options, "smooth");
    return true;
}

bool Bridge::recompute(std::string& error) {
    if (!computeBackground(error)) return false;
    if (!detectPeaks(error)) return false;
    markStale("изменены фон и пики");
    return true;
}

bool Bridge::recomputeKeepingCurve(std::string& error) {
    // Снимок того, что было до пересчёта: результат расчёта остаётся
    // актуальным, только если фон и пики не изменились.
    const std::vector<double> background_before = sample.background;
    const std::vector<xrd::Peak> peaks_before = sample.peaks;
    const unsigned long long revision_before = sample.settings_revision;
    const bool refinement_stale_before = sample.refinement_stale;
    const bool candidates_stale_before = sample.candidates_stale;
    const bool computation_stale_before = sample.computation_stale;
    if (!recompute(error)) return false;
    bool same = background_before.size() == sample.background.size() &&
                peaks_before.size() == sample.peaks.size();
    if (same) {
        for (std::size_t i = 0; i < background_before.size(); ++i) {
            if (background_before[i] != sample.background[i]) {
                same = false;
                break;
            }
        }
    }
    if (same) {
        for (std::size_t i = 0; i < peaks_before.size(); ++i) {
            if (peaks_before[i].two_theta_deg != sample.peaks[i].two_theta_deg ||
                peaks_before[i].fwhm_deg != sample.peaks[i].fwhm_deg) {
                same = false;
                break;
            }
        }
    }
    if (!same) return true;
    // Состояние не изменилось: прежние результаты остаются верными.
    // Ревизия возвращается, чтобы снимок результата фоновой задачи оставался
    // применимым, а признаки устаревания — прежними.
    sample.settings_revision = revision_before;
    sample.refinement_stale = refinement_stale_before;
    sample.candidates_stale = candidates_stale_before;
    sample.computation_stale = computation_stale_before;
    if (sample.has_computation) {
        sample.computation.settings_revision = sample.settings_revision;
    }
    return true;
}

void Bridge::updateSpectrum() {
    sample.spectrum = sample.radiation.components();
}

void Bridge::syncPhaseVisibility() {
    // Видимость фаз в легенде — только показ. При изменении состава активного
    // набора прежние значения сохраняются, новые фазы видимы.
    const std::size_t count = sample.active.size();
    if (sample.phase_visible.size() > count) {
        sample.phase_visible.resize(count);
    }
    while (sample.phase_visible.size() < count) {
        sample.phase_visible.push_back(1);
    }
}

void Bridge::updateWeights() {
    // Веса состояния измерения = ФАКТИЧЕСКИЕ веса уточнения.
    //
    // Движок ядра при известных σ применяет веса 1/σᵢ² (его приоритет:
    // явные веса → σ → счётчики → равные), поэтому состояние несёт те же
    // веса. Иначе пробная оценка кандидатов считалась бы в одной шкале
    // R-факторов, а итоговое уточнение — в другой.
    const std::size_t n = sample.x.size();
    sample.weights.assign(n, 1.0);
    bool sigma_ok = sample.has_sigma && sample.sigma.size() == n;
    if (sigma_ok) {
        for (double s : sample.sigma) {
            if (!std::isfinite(s) || s <= 0.0) { sigma_ok = false; break; }
        }
    }
    if (sigma_ok) {
        for (std::size_t i = 0; i < n; ++i) {
            sample.weights[i] = 1.0 / (sample.sigma[i] * sample.sigma[i]);
        }
    }
}

std::vector<xrd::Peak> Bridge::effectivePeaksOf(const Sample& state) {
    std::vector<xrd::Peak> out = state.peaks;
    for (const ManualPeak& manual : state.manual_peaks) {
        // Ручной пик имеет приоритет: близкий найденный пик из списка
        // убирается (как в эталонном конвейере), сам ручной пик добавляется.
        const double reach = std::max(0.05, 0.5 * manual.fwhm_deg);
        out.erase(std::remove_if(out.begin(), out.end(),
                                  [&manual, reach](const xrd::Peak& peak) {
                                      return std::fabs(peak.two_theta_deg -
                                                       manual.two_theta_deg) <= reach;
                                  }),
                  out.end());
        xrd::Peak peak;
        peak.two_theta_deg = manual.two_theta_deg;
        peak.intensity = manual.intensity;
        peak.intensity_raw = manual.intensity;
        peak.intensity_corrected = manual.intensity;
        peak.fwhm_deg = manual.fwhm_deg;
        peak.d_A = 0.0;
        out.push_back(peak);
    }
    // Ручные ширины (FWHM) относятся к ближайшему пику.
    for (const PeakWidth& width : state.peak_widths) {
        if (!(width.fwhm_deg > 0.0)) continue;
        std::size_t best = out.size();
        double best_distance = 0.0;
        for (std::size_t i = 0; i < out.size(); ++i) {
            const double distance = std::fabs(out[i].two_theta_deg - width.two_theta_deg);
            if (distance <= 0.5 && (best == out.size() || distance < best_distance)) {
                best = i;
                best_distance = distance;
            }
        }
        if (best < out.size()) out[best].fwhm_deg = width.fwhm_deg;
    }
    std::sort(out.begin(), out.end(),
              [](const xrd::Peak& a, const xrd::Peak& b) {
                  return a.two_theta_deg < b.two_theta_deg;
              });
    return out;
}

std::vector<xrd::Peak> Bridge::effectivePeaks() const {
    return effectivePeaksOf(sample);
}

bool Bridge::setPeakFwhm(int index, double fwhm_deg, std::string& error) {
    // Состояние сохраняется до правки: иначе «Отменить правку» отменяла
    // чужую правку, а поле FWHM оставалось старым.
    pushUndoState();
    const std::vector<xrd::Peak> peaks = effectivePeaks();
    if (index < 0 || index >= static_cast<int>(peaks.size())) {
        error = "пик не выбран";
        return false;
    }
    if (!(fwhm_deg > 0.0) || fwhm_deg > 10.0) {
        error = "FWHM должен быть положительным и меньше 10° 2θ";
        return false;
    }
    const double two_theta = peaks[static_cast<std::size_t>(index)].two_theta_deg;
    bool found = false;
    for (PeakWidth& width : sample.peak_widths) {
        if (std::fabs(width.two_theta_deg - two_theta) < 0.5) {
            width.two_theta_deg = two_theta;
            width.fwhm_deg = fwhm_deg;
            found = true;
            break;
        }
    }
    if (!found) {
        PeakWidth width;
        width.two_theta_deg = two_theta;
        width.fwhm_deg = fwhm_deg;
        sample.peak_widths.push_back(width);
    }
    for (ManualPeak& manual : sample.manual_peaks) {
        if (std::fabs(manual.two_theta_deg - two_theta) < 1e-6) {
            manual.fwhm_deg = fwhm_deg;
        }
    }
    markStale("изменена ширина пика");
    return true;
}

// --- Наблюдаемые группы --------------------------------------------------------

std::vector<SpectralLine> Bridge::spectralLines() const {
    // Связь Kα1/Kα2 строится только по активным фазам и только при дублете:
    // положения линий считает ядро (xrd::dSpacing, xrd::twoThetaBragg) по
    // спектру излучения образца.
    std::vector<SpectralLine> lines;
    if (sample.spectrum.size() < 2) return lines;
    // Отношение I(λ₂)/I(λ₁) — свойство пары: одинаково для обеих линий.
    const double ratio = sample.spectrum[1].intensity_ratio;
    for (const PhaseModel& model : sample.active) {
        for (std::size_t k = 0; k < model.phase.hkl.size(); ++k) {
            const xrd::Hkl& hkl = model.phase.hkl[k];
            const double d = xrd::dSpacing(model.phase.system, model.phase.cell, hkl);
            if (!(d > 0.0)) continue;
            for (std::size_t s = 0; s < sample.spectrum.size(); ++s) {
                const xrd::SpectrumComponent& component = sample.spectrum[s];
                double two_theta = 0.0;
                if (!xrd::twoThetaBragg(d, component.wavelength_A, two_theta)) continue;
                SpectralLine line;
                line.reflection_id = model.phase.phase_id + ":" +
                                     std::to_string(hkl.h) + " " +
                                     std::to_string(hkl.k) + " " +
                                     std::to_string(hkl.l);
                line.phase_id = model.phase.phase_id;
                line.hkl = {hkl.h, hkl.k, hkl.l};
                line.spectral_index = s;
                // Роль спектральной компоненты: первая линия — Kα1, вторая —
                // Kα2 (так помечает их ядро в xrd::SpectrumComponent::role).
                line.spectral_component = (s == 0) ? "Kalpha1" : "Kalpha2";
                line.two_theta_deg = two_theta;
                line.ratio = ratio;
                lines.push_back(line);
            }
        }
    }
    return lines;
}

std::vector<ObservedGroupView> Bridge::observedGroups() const {
    GroupSource source;
    source.components = sample.components;
    source.peaks = effectivePeaks();
    source.x = sample.x;
    source.corrected = sample.corrected;
    source.spectral_lines = spectralLines();
    // ТОЧКА ПОДКЛЮЧЕНИЯ: если ядро начнёт отдавать готовые группы
    // (xrd::ObservedGroup от исполнителя B), они будут взяты прямо из
    // результата расчёта; пока берутся компоненты совместной подгонки.
    if (sample.has_computation) {
        return adaptCoreGroups(sample.computation, source);
    }
    return adaptCoreGroups(xrd::ProfileComputation(), source);
}

void Bridge::rebuildGroups() {
    sample.groups = observedGroups();
    sample.has_groups = !sample.groups.empty();
}

// --- Совместная подгонка по всей кривой ----------------------------------------

bool Bridge::prepareCurve(TaskRequest& request, std::string& error) const {
    if (!sample.loaded || sample.x.empty()) {
        error = "профиль не загружен";
        return false;
    }
    if (sample.raw.size() != sample.x.size()) {
        error = "исходный сигнал не соответствует сетке 2θ";
        return false;
    }
    request.sample_id = sample.sample_id;
    request.revision = sample.settings_revision;
    xrd::CurveRequest& curve = request.curve;
    curve = xrd::CurveRequest();
    curve.sample_id = sample.sample_id;
    curve.profile_id = sample.label;
    curve.source_path = sample.path;
    curve.settings_revision = sample.settings_revision;
    curve.x = sample.x;
    curve.raw = sample.raw;
    // Фон уже посчитан от исходного сигнала и лежит в состоянии: он и
    // передаётся ядру, поэтому совместная подгонка идёт по тому же фону,
    // что и поиск пиков, и по тому же, что показывает график.
    if (sample.background.size() == sample.x.size()) {
        curve.background = sample.background;
    } else {
        xrd::BackgroundConfig config;
        config.method = sample.background_manual ? "manual" : sample.background_method;
        config.degree = sample.background_degree;
        config.interpolation = sample.interpolation;
        config.boundary = sample.boundary;
        curve.background_config = config;
        for (const Anchor& anchor : sample.anchors) {
            xrd::BackgroundAnchor item;
            item.two_theta_deg = anchor.two_theta_deg;
            item.intensity = anchor.intensity;
            curve.background_anchors.push_back(item);
        }
    }
    curve.mask = sample.mask;
    if (sample.has_sigma && sample.sigma.size() == sample.x.size()) {
        curve.sigma = sample.sigma;
        curve.has_sigma = true;
    }
    curve.weights_scheme = sample.weights_scheme;
    // Сглаживание — те же настройки, что и при поиске пиков.
    xrd::SmoothSettings settings;
    settings.enabled = denoise_options_.enabled;
    settings.window_deg = smooth_window_deg_;
    settings.window_points = denoise_options_.window_points;
    settings.poly_order = denoise_options_.poly_order;
    curve.smooth = settings;
    // Пороги поиска пиков — те же, что в Bridge::detectPeaks.
    xrd::PeakConfig config;
    config.threshold_mode = "fraction";
    config.min_height_fraction = 0.02;
    config.min_prominence_fraction = 0.02;
    config.min_distance_deg = 0.3;
    config.smoothing_window_points = settings.window_points;
    config.smoothing_polyorder = settings.poly_order;
    curve.peaks = config;
    // Начальные оценки компонент — пики с учётом ручных правок.
    curve.initial_peaks = effectivePeaks();
    curve.wavelength_A = sample.radiation.primaryWavelength();
    curve.spectrum = sample.spectrum;
    curve.mode = xrd::CurveMode::Empirical;
    xrd::CurveFitOptions fit;
    fit.local_window_deg = 1.0;
    fit.n_worst = 5;
    curve.fit = fit;
    return true;
}

xrd::ProfileComputation Bridge::computeCurve(const TaskRequest& request) const {
    // Расчёт выполняет ядро: xrd::AnalysisService::compute_curve делает тот же
    // порядок «фон → I_corr → I_smooth → пики → I_fit» и ту же совместную
    // подгонку, что и команда curve CLI.
    const xrd::AnalysisService service;
    return service.compute_curve(request.curve);
}

bool Bridge::applyCurve(const TaskRequest& request,
                         const xrd::ProfileComputation& computation,
                         std::string& error) {
    if (!isCurrent(request.sample_id, request.revision)) {
        error = "состояние образца изменилось — результат не применён";
        return false;
    }
    if (!computation.ok()) {
        error = computation.error;
        return false;
    }
    // ЕДИНЫЙ результат: график, группы и экспорт читают один и тот же объект
    // расчёта.
    sample.computation = computation;
    sample.has_computation = true;
    sample.curve_mode = computation.curve_mode.empty() ? "empirical"
                                                        : computation.curve_mode;
    sample.fit_curve = computation.fit_curve;
    sample.residual_raw = computation.residual_raw;
    sample.residual_smooth = computation.residual_smooth;
    sample.components = computation.components;
    sample.quality = computation.quality;
    sample.quality_smooth = computation.quality_smooth;
    sample.smooth_settings = computation.smooth_settings;
    if (computation.smoothed.size() == sample.x.size()) {
        sample.smoothed = computation.smoothed;
    }
    if (computation.corrected.size() == sample.x.size()) {
        sample.corrected = computation.corrected;
    }
    // Группы пересобираются по новому результату: они описывают именно его.
    rebuildGroups();
    sample.computation_stale = false;
    // Прежнее фазовое уточнение описывает другую модель, поэтому оно
    // помечается устаревшим, а не выдаётся за текущий результат.
    if (sample.has_refinement) {
        sample.refinement_stale = true;
        const std::string reason = "выполнена совместная подгонка по всей кривой";
        if (std::find(sample.stale_reasons.begin(), sample.stale_reasons.end(),
                      reason) == sample.stale_reasons.end()) {
            sample.stale_reasons.push_back(reason);
        }
    }
    return true;
}

void Bridge::markStale(const std::string& reason) {
    // Любая правка состояния увеличивает ревизию настроек: результат
    // фоновой задачи, посчитанный до правки, больше не актуален.
    ++sample.settings_revision;
    if (sample.has_refinement) sample.refinement_stale = true;
    if (!sample.candidates.empty()) sample.candidates_stale = true;
    // Единый результат расчёта тоже перестаёт соответствовать состоянию:
    // прежняя подгонка описывает прежний фон и прежние пики.
    if (sample.has_computation) sample.computation_stale = true;
    if (reason.empty()) return;
    for (const std::string& item : sample.stale_reasons) {
        if (item == reason) return;
    }
    sample.stale_reasons.push_back(reason);
}

void Bridge::setMaskRange(bool enabled, double from_deg, double to_deg) {
    if (sample.mask.size() != sample.x.size()) {
        sample.mask.assign(sample.x.size(), 1);
    }
    if (!enabled || !(from_deg < to_deg)) {
        std::fill(sample.mask.begin(), sample.mask.end(), 1);
        return;
    }
    for (std::size_t i = 0; i < sample.x.size(); ++i) {
        sample.mask[i] = (sample.x[i] >= from_deg && sample.x[i] <= to_deg) ? 1 : 0;
    }
}

// --- Состояние измерения для подгонки ----------------------------------------

xrd::FitInput Bridge::fitInput() const {
    // Вход строится на полной сетке образца, с маской: срез по маске делает
    // ядро. Так устроен и вход командной строки — числа совпадают.
    xrd::FitInput input;
    input.sample_id = sample.sample_id;
    input.profile_id = sample.label;
    input.source_path = sample.path;
    input.settings_revision = sample.settings_revision;
    input.x = sample.x;
    input.mask = sample.mask;
    if (input.mask.size() != sample.x.size()) {
        input.mask.assign(sample.x.size(), 1);
    }
    for (std::size_t i = 0; i < sample.x.size(); ++i) {
        const double background =
            (i < sample.background.size()) ? sample.background[i] : 0.0;
        const bool subtracted = sample.subtract_background;
        const double observed =
            subtracted
                ? ((i < sample.corrected.size()) ? sample.corrected[i] : sample.y[i])
                : ((i < sample.raw.size()) ? sample.raw[i] : sample.y[i]);
        input.y.push_back(observed);
        // Фон входит в модель; если он вычтен из сигнала на предобработке, то
        // в модель он не входит, но вычитается при счёте R-факторов — иначе
        // шкала метрики зависела бы от режима «вычесть фон».
        input.background.push_back(subtracted ? 0.0 : background);
        input.background_offset.push_back(subtracted ? background : 0.0);
        input.source_index.push_back(i);
        if (sample.has_sigma && i < sample.sigma.size()) {
            input.sigma.push_back(sample.sigma[i]);
            input.has_sigma = true;
        }
    }
    if (input.has_sigma && input.sigma.size() != input.y.size()) {
        input.has_sigma = false;
        input.sigma.clear();
    }
    // Веса точек — из состояния (та же схема, что и в уточнении).
    input.weights.assign(input.y.size(), 1.0);
    for (std::size_t i = 0; i < sample.weights.size() && i < input.weights.size(); ++i) {
        input.weights[i] = sample.weights[i];
    }
    // Пики образца (найденные и ручные) — с ними сверяются линии фаз.
    input.peaks = effectivePeaks();
    input.spectrum = sample.spectrum;
    input.config = makeRefineConfig();
    input.intensity_source = sample.subtract_background
                                ? xrd::IntensitySource::BackgroundSubtracted
                                : xrd::IntensitySource::Raw;
    input.weights_scheme = sample.weights_scheme;
    return input;
}

xrd::FitInput Bridge::slicedFitInput() const {
    return xrd::sliceFitInput(fitInput());
}

xrd::RankingPolicy Bridge::rankingPolicy() const {
    xrd::RankingPolicy policy;
    policy.min_delta_rwp_percent_points = sample.min_delta_rwp_percent_points;
    policy.min_exclusive_matches = sample.min_exclusive_matches;
    return policy;
}

bool Bridge::isCurrent(const std::string& sample_id, unsigned long long revision) const {
    return sample.sample_id == sample_id && sample.settings_revision == revision;
}

void Bridge::bumpRevision() {
    ++sample.settings_revision;
}

xrd::RefineConfig Bridge::makeRefineConfig() const {
    xrd::RefineConfig config;
    // Уточнение решётки включается пользователем (переключатель в окне).
    // Ядро получает тот же флаг, что и командная строка (--refine-cell),
    // поэтому окно и CLI дают один и тот же результат.
    config.refine_cell = sample.refine_cell;
    // Схема весов: «unit» — равные, «poisson_from_sigma» — по 1/σ².
    config.weights_scheme =
        (sample.weights_scheme == "poisson_from_sigma" && sample.has_sigma)
            ? "poisson_from_sigma"
            : "unit";
    config.counts = false;
    return config;
}

std::vector<xrd::ReferencePhase> Bridge::activePhases() const {
    std::vector<xrd::ReferencePhase> phases;
    for (const PhaseModel& model : sample.active) {
        phases.push_back(model.phase);
    }
    return phases;
}

// --- Уточнение ---------------------------------------------------------------

namespace {

/// Подробности по параметрам решётки фазы: начальное и конечное значения,
/// фактический статус и причина.
///
/// Тот же формат, что в отчёте командной строки: окно и CLI отдают одинаковое
/// содержимое по решёткам фаз.
xrd::Json cellParameterDetailsJson(const std::vector<xrd::CellParameterResult>& items) {
    xrd::Json array = xrd::Json::array();
    for (const xrd::CellParameterResult& item : items) {
        xrd::Json entry = xrd::Json::object();
        entry.set("name", xrd::Json::string(item.name));
        entry.set("initial", xrd::Json::number(item.initial));
        entry.set("final", xrd::Json::number(item.final_value));
        entry.set("status", xrd::Json::string(item.status));
        entry.set("reason", item.reason.empty() ? xrd::Json::null()
                                                : xrd::Json::string(item.reason));
        entry.set("independent", xrd::Json::boolean(item.independent));
        entry.set("lower", xrd::Json::number(item.lower));
        entry.set("upper", xrd::Json::number(item.upper));
        array.push(entry);
    }
    return array;
}

/// Раскрывает результат подгонки (по срезу без маскированных точек) на полную
/// сетку профиля: маскированные точки помечаются NaN, чтобы график и отчёт
/// показывали общий масштаб, а метрики считались по срезу.
void expandToFullGrid(xrd::RefineResult& result, const std::vector<double>& x,
                      const std::vector<std::size_t>& index) {
    if (result.x.size() == x.size()) return;   // маски нет — разворачивать нечего
    const std::vector<double> observed = result.observed;
    const std::vector<double> calculated = result.calculated;
    const std::vector<double> background = result.background;
    const std::vector<double> residual = result.residual;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    result.x.clear();
    result.observed.clear();
    result.calculated.clear();
    result.background.clear();
    result.residual.clear();
    result.x.reserve(x.size());
    std::size_t cursor = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const bool inside = cursor < index.size() && index[cursor] == i;
        result.x.push_back(x[i]);
        if (inside) {
            result.observed.push_back(observed[cursor]);
            result.calculated.push_back(calculated[cursor]);
            result.background.push_back(background[cursor]);
            result.residual.push_back(residual[cursor]);
            ++cursor;
        } else {
            result.observed.push_back(nan);
            result.calculated.push_back(nan);
            result.background.push_back(nan);
            result.residual.push_back(nan);
        }
    }
}

/// Блок профиля отчёта: те же массивы, что пишет команда refine CLI.
///
/// В «observed» — профиль, на котором велось уточнение (исходный или с
/// вычтенным фоном — по режиму «Вычесть фон»), в «raw» — исходное измерение.
/// Точки вне уточнения (маска) помечаются null: они не входят ни в остаток,
/// ни в метрики. Остаток = observed − calculated; в шкале R-факторов
/// наблюдаемый профиль равен observed + background_offset.
xrd::Json profileJsonBlock(const Sample& sample) {
    xrd::Json profile_json = xrd::Json::object();
    xrd::Json two_theta_json = xrd::Json::array();
    xrd::Json observed_json = xrd::Json::array();
    xrd::Json raw_json = xrd::Json::array();
    for (std::size_t i = 0; i < sample.x.size(); ++i) {
        two_theta_json.push(xrd::Json::number(sample.x[i]));
        raw_json.push(xrd::Json::number(
            i < sample.raw.size() ? sample.raw[i] : 0.0));
    }
    if (sample.has_computation) {
        // Блок читает ЕДИНЫЙ результат расчёта: график, метрики и экспорт
        // показывают одни и те же массивы.
        for (const double value : sample.computation.observed) {
            observed_json.push(xrd::Json::number(value));
        }
    } else if (sample.has_refinement) {
        for (const double value : sample.refinement.observed) {
            observed_json.push(xrd::Json::number(value));
        }
    } else {
        for (std::size_t i = 0; i < sample.x.size(); ++i) {
            observed_json.push(xrd::Json::number(
                i < sample.y.size() ? sample.y[i] : 0.0));
        }
    }
    profile_json.set("two_theta_deg", two_theta_json);
    profile_json.set("observed", observed_json);
    profile_json.set("raw", raw_json);
    if (sample.has_computation) {
        xrd::Json calculated_json = xrd::Json::array();
        for (const double value : sample.computation.calculated) {
            calculated_json.push(xrd::Json::number(value));
        }
        xrd::Json background_points = xrd::Json::array();
        for (const double value : sample.computation.background) {
            background_points.push(xrd::Json::number(value));
        }
        xrd::Json phase_sum_json = xrd::Json::array();
        for (const double value : sample.computation.phase_sum) {
            phase_sum_json.push(xrd::Json::number(value));
        }
        xrd::Json offset_json = xrd::Json::array();
        for (const double value : sample.computation.refinement.background_offset) {
            offset_json.push(xrd::Json::number(value));
        }
        xrd::Json residual_json = xrd::Json::array();
        for (const double value : sample.computation.residual) {
            residual_json.push(xrd::Json::number(value));
        }
        xrd::Json mask_json = xrd::Json::array();
        for (const char flag : sample.computation.mask) {
            mask_json.push(xrd::Json::boolean(flag != 0));
        }
        profile_json.set("calculated", calculated_json);
        profile_json.set("background", background_points);
        profile_json.set("phase_sum", phase_sum_json);
        // Полная кривая: те же массивы, что и в команде curve CLI, —
        // I_corr, I_smooth, I_fit и оба остатка. Точки вне маски помечены
        // null, как и остальные массивы блока.
        xrd::Json corrected_json = xrd::Json::array();
        for (const double value : sample.computation.corrected) {
            corrected_json.push(xrd::Json::number(value));
        }
        profile_json.set("corrected", corrected_json);
        xrd::Json smoothed_json = xrd::Json::array();
        for (const double value : sample.computation.smoothed) {
            smoothed_json.push(xrd::Json::number(value));
        }
        profile_json.set("smoothed", smoothed_json);
        xrd::Json fit_json = xrd::Json::array();
        for (const double value : sample.computation.fit_curve) {
            fit_json.push(xrd::Json::number(value));
        }
        profile_json.set("fit", fit_json);
        xrd::Json residual_smooth_json = xrd::Json::array();
        for (const double value : sample.computation.residual_smooth) {
            residual_smooth_json.push(xrd::Json::number(value));
        }
        profile_json.set("residual_smooth", residual_smooth_json);
        xrd::Json residual_raw_json = xrd::Json::array();
        for (const double value : sample.computation.residual_raw) {
            residual_raw_json.push(xrd::Json::number(value));
        }
        profile_json.set("residual_raw", residual_raw_json);
        profile_json.set("curve_mode", xrd::Json::string(sample.computation.curve_mode));
        profile_json.set("background_offset", offset_json);
        profile_json.set("residual", residual_json);
        profile_json.set("mask", mask_json);
    } else if (sample.has_refinement) {
        xrd::Json calculated_json = xrd::Json::array();
        for (const double value : sample.refinement.calculated) {
            calculated_json.push(xrd::Json::number(value));
        }
        xrd::Json background_points = xrd::Json::array();
        for (const double value : sample.refinement.background) {
            background_points.push(xrd::Json::number(value));
        }
        xrd::Json offset_json = xrd::Json::array();
        for (const double value : sample.refinement.background_offset) {
            offset_json.push(xrd::Json::number(value));
        }
        xrd::Json residual_json = xrd::Json::array();
        for (const double value : sample.refinement.residual) {
            residual_json.push(xrd::Json::number(value));
        }
        profile_json.set("calculated", calculated_json);
        profile_json.set("background", background_points);
        profile_json.set("background_offset", offset_json);
        profile_json.set("residual", residual_json);
    }
    profile_json.set("note", xrd::Json::string(
        "остаток = observed − calculated; в шкале R-факторов наблюдаемый "
        "профиль равен observed + background_offset (тот же набор точек, по "
        "которому посчитаны все метрики)"));
    return profile_json;
}

}  // namespace

std::vector<double> differenceCurveForDisplay(const std::vector<double>& residual,
                                              double scale, double offset) {
    std::vector<double> out;
    out.reserve(residual.size());
    for (const double value : residual) {
        // Точки вне уточнения (маска) помечены NaN — они и на графике
        // остаются разрывами, а не нулями.
        out.push_back(std::isfinite(value) ? value * scale + offset : value);
    }
    return out;
}

bool Bridge::refine(const std::vector<xrd::SpectrumComponent>& spectrum,
                    std::string& error) {
    sample.spectrum = spectrum;
    return refine(error);
}

bool Bridge::prepareRefine(TaskRequest& request, std::string& error) const {
    if (sample.x.empty()) {
        error = "профиль не загружен";
        return false;
    }
    if (sample.spectrum.empty()) {
        error = "не выбран спектр излучения";
        return false;
    }
    if (sample.active.empty()) {
        error = "не выбрано ни одной активной фазы";
        return false;
    }
    request.sample_id = sample.sample_id;
    request.revision = sample.settings_revision;
    request.input = fitInput();
    request.active = sample.active;
    request.config = makeRefineConfig();
    request.policy = rankingPolicy();
    if (request.input.n_selected() < 5) {
        error = "после маски осталось слишком мало точек профиля";
        return false;
    }
    return true;
}

bool Bridge::prepareRank(TaskRequest& request, RankScope scope,
                         const std::string& phase_id, std::string& error) const {
    if (sample.x.empty()) {
        error = "профиль не загружен";
        return false;
    }
    if (sample.spectrum.empty()) {
        error = "не выбран спектр излучения";
        return false;
    }
    if (sample.candidates_pool.empty()) {
        error = "нет кандидатов для оценки";
        return false;
    }
    std::vector<std::size_t> subset;
    if (scope == RankScope::All) {
        for (std::size_t i = 0; i < sample.candidates_pool.size(); ++i) {
            subset.push_back(i);
        }
    } else if (scope == RankScope::OnePhase) {
        for (std::size_t i = 0; i < sample.candidates_pool.size(); ++i) {
            if (sample.candidates_pool[i].phase.phase_id == phase_id) {
                subset.push_back(i);
                break;
            }
        }
        if (subset.empty()) {
            error = "кандидат не найден в списке отобранных";
            return false;
        }
    } else {
        for (const std::size_t index : sample.preselected) {
            if (index < sample.candidates_pool.size()) subset.push_back(index);
        }
        if (subset.empty()) {
            for (std::size_t i = 0; i < sample.candidates_pool.size(); ++i) {
                subset.push_back(i);
            }
        }
    }
    request.sample_id = sample.sample_id;
    request.revision = sample.settings_revision;
    request.input = fitInput();
    request.active = sample.active;
    request.subset = subset;
    request.config = makeRefineConfig();
    request.policy = rankingPolicy();
    for (const std::size_t index : subset) {
        if (index < sample.candidates_pool.size()) {
            request.candidates.push_back(sample.candidates_pool[index]);
        }
    }
    if (request.candidates.empty()) {
        error = "нет кандидатов для оценки";
        return false;
    }
    if (request.input.n_selected() < 5) {
        error = "после маски осталось слишком мало точек профиля";
        return false;
    }
    return true;
}

bool Bridge::applyRefinement(const TaskRequest& request,
                             const xrd::ProfileComputation& computation,
                             std::string& error) {
    // Ответ поздней фоновой задачи не применяется к изменившемуся состоянию:
    // он был посчитан для другой ревизии настроек или для другого образца.
    if (!isCurrent(request.sample_id, request.revision)) {
        error = "состояние образца изменилось — результат не применён";
        return false;
    }
    if (!computation.ok()) {
        error = computation.error;
        return false;
    }
    sample.refinement = computation.refinement;
    expandToFullGrid(sample.refinement, sample.x,
                      xrd::sliceFitInput(request.input).source_index);
    sample.computation = computation;
    sample.has_computation = true;
    sample.has_refinement = true;
    // Полная кривая: I_fit и оба остатка берутся из ЕДИНОГО результата
    // расчёта, поэтому график, метрики и экспорт показывают одно и то же.
    sample.curve_mode = "phase";
    sample.fit_curve = computation.fit_curve;
    sample.residual_raw = computation.residual_raw;
    sample.residual_smooth = computation.residual_smooth;
    sample.components = computation.components;
    sample.quality = computation.quality;
    sample.quality_smooth = computation.quality_smooth;
    if (!sample.smooth_settings.applied && !sample.smooth_settings.enabled) {
        // Выключенное сглаживание: сигнал детекции равен I_corr.
        sample.smoothed = sample.corrected;
    }
    sample.refinement_stale = false;
    sample.computation_stale = false;
    if (!sample.candidates_stale) sample.stale_reasons.clear();
    // Группы пересобираются по новому результату: они описывают именно его.
    rebuildGroups();
    // Количественный анализ по Хиллу–Хоуарду: массовые доли по масштабному
    // коэффициенту фазы и коэффициенту рассеяния (I/Ic).
    const std::vector<xrd::ReferencePhase> phases = activePhases();
    sample.quantification = xrd::quantifyPhases(phases, sample.refinement.phases);
    sample.has_quantification = true;
    sample.properties = phaseProperties();
    if (sample.refinement.metrics.Rwp != sample.refinement.metrics.Rwp) {
        error = "уточнение не сошлось";
        return false;
    }
    return true;
}

xrd::ProfileComputation Bridge::computeRefinement(
    const TaskRequest& request) const {
    const xrd::AnalysisService service;
    std::vector<xrd::PhaseModel> phases;
    phases.reserve(request.active.size());
    for (const PhaseModel& model : request.active) {
        xrd::PhaseModel item;
        item.phase = model.phase;
        item.label = model.label;
        phases.push_back(item);
    }
    xrd::RefinementOptions options;
    options.config = request.config;
    return service.compute_profile(request.input, phases, options);
}

bool Bridge::refine(std::string& error) {
    TaskRequest request;
    if (!prepareRefine(request, error)) return false;
    const xrd::ProfileComputation computation = computeRefinement(request);
    return applyRefinement(request, computation, error);
}

bool Bridge::refine(const std::string& sample_id, unsigned long long revision,
                    std::string& error) {
    // Поздний результат фоновой задачи не применяется к изменившемуся
    // состоянию: он был посчитан для другой ревизии настроек.
    if (!isCurrent(sample_id, revision)) {
        error = "состояние образца изменилось — результат не применён";
        return false;
    }
    return refine(error);
}

std::vector<xrd::PhaseProperties> Bridge::phaseProperties() const {
    std::vector<xrd::PhaseMassFraction> masses;
    for (const xrd::PhaseQuantity& row : sample.quantification.phases) {
        xrd::PhaseMassFraction mass;
        mass.phase_id = row.phase_id;
        mass.w_percent = row.w_percent;
        mass.has_w = row.has_w;
        mass.status = row.status;
        mass.reason = row.reason;
        masses.push_back(mass);
    }
    const std::vector<xrd::ReferencePhase> phases = activePhases();
    if (phases.empty()) return std::vector<xrd::PhaseProperties>();
    return xrd::ranking::phaseProperties(fitInput(), phases, sample.refinement, masses);
}

// --- Кандидаты ---------------------------------------------------------------

std::vector<PhaseLineView> Bridge::phaseLines(const PhaseModel& model) const {
    std::vector<PhaseLineView> lines;
    for (std::size_t i = 0; i < model.phase.hkl.size(); ++i) {
        const double d =
            xrd::dSpacing(model.phase.system, model.phase.cell, model.phase.hkl[i]);
        if (!(d > 0.0)) continue;
        PhaseLineView line;
        line.hkl = model.phase.hkl[i];
        line.relative_intensity = (i < model.phase.reference_intensities.size())
                                      ? model.phase.reference_intensities[i]
                                      : 1.0;
        for (const xrd::SpectrumComponent& component : sample.spectrum) {
            double two_theta = 0.0;
            if (!xrd::twoThetaBragg(d, component.wavelength_A, two_theta)) continue;
            line.two_theta.push_back(two_theta);
        }
        if (!line.two_theta.empty()) lines.push_back(line);
    }
    return lines;
}

PhaseDiagnostics Bridge::diagnose(const xrd::CandidateEvaluation& evaluation,
                                            const xrd::PhaseSuggestion& suggestion) const {
    // Диагностика кандидата — ТОЛЬКО показ результата ядра: счётчики и
    // списки совпадений приходят из xrd::ranking (core/src/ranking.cpp).
    // Второго подсчёта в окне нет: иначе окно и ядро могли бы считать
    // одно и то же по-разному.
    PhaseDiagnostics diag;
    diag.phase_id = evaluation.phase_id;
    diag.n_matched = evaluation.n_matched;
    diag.n_exclusive = evaluation.n_exclusive;
    diag.n_newly_explained = evaluation.n_newly_explained;
    diag.n_unmatched_ref = evaluation.n_unmatched_ref;
    diag.n_unmatched_obs = evaluation.n_unmatched_obs;
    for (const xrd::MatchedRef& line : suggestion.matched_ref) {
        diag.matched_two_theta.push_back(line.observed_two_theta_deg);
        diag.matched_lines.push_back(lineLabel(line.hkl, line.observed_two_theta_deg));
    }
    for (const xrd::UnmatchedRef& ref : suggestion.unmatched_ref) {
        diag.unmatched_ref_two_theta.push_back(ref.two_theta_deg);
    }
    for (const xrd::UnmatchedObs& obs : suggestion.unmatched_obs) {
        diag.unmatched_obs_two_theta.push_back(obs.two_theta_deg);
    }
    if (evaluation.n_expected_strong_lines > 0) {
        diag.quantifiable = static_cast<double>(evaluation.n_matched) /
                            static_cast<double>(evaluation.n_expected_strong_lines);
    }
    return diag;
}

double Bridge::phaseCellVolume(const PhaseModel& model) const {
    xrd::Cell cell = model.phase.cell;
    for (const xrd::PhaseFit& fit : sample.refinement.phases) {
        if (fit.phase_id == model.phase.phase_id) {
            cell = fit.cell;
            break;
        }
    }
    if (!(cell.a > 0.0) || !(cell.b > 0.0) || !(cell.c > 0.0)) return 0.0;
    return xrd::cellVolume(model.phase.system, cell);
}

double Bridge::phaseContribution(const std::string& phase_id, bool& known) const {
    known = false;
    if (!sample.has_refinement) return 0.0;
    double phase_area = 0.0;
    double total_area = 0.0;
    for (const xrd::Reflection& reflection : sample.refinement.reflections) {
        const double area = reflection.intensity;
        if (!(area > 0.0)) continue;
        total_area += area;
        if (reflection.phase_id == phase_id) phase_area += area;
    }
    if (!(total_area > 0.0)) return 0.0;
    known = true;
    return 100.0 * phase_area / total_area;
}

bool Bridge::rank(const std::vector<xrd::SpectrumComponent>& spectrum,
                  std::string& error) {
    sample.spectrum = spectrum;
    return rank(error);
}

bool Bridge::rank(std::string& error) {
    TaskRequest request;
    if (!prepareRank(request, RankScope::Preselected, std::string(), error)) return false;
    const xrd::RankingSession session = computeRanking(request);
    return applyRanking(request, session, error);
}

bool Bridge::rankAll(std::string& error) {
    TaskRequest request;
    if (!prepareRank(request, RankScope::All, std::string(), error)) return false;
    const xrd::RankingSession session = computeRanking(request);
    return applyRanking(request, session, error);
}

bool Bridge::rankOne(const std::string& phase_id, std::string& error) {
    TaskRequest request;
    if (!prepareRank(request, RankScope::OnePhase, phase_id, error)) return false;
    const xrd::RankingSession session = computeRanking(request);
    return applyRanking(request, session, error);
}

bool Bridge::rankSubset(const std::vector<std::size_t>& subset, std::string& error) {
    TaskRequest request;
    if (!prepareRank(request, RankScope::All, std::string(), error)) return false;
    // Явный список кандидатов (как в прежнем вызове rankSubset) имеет приоритет
    // над всем пулом.
    request.subset = subset;
    request.candidates.clear();
    for (const std::size_t index : subset) {
        if (index < sample.candidates_pool.size()) {
            request.candidates.push_back(sample.candidates_pool[index]);
        }
    }
    if (request.candidates.empty()) {
        error = "нет кандидатов для оценки";
        return false;
    }
    const xrd::RankingSession session = computeRanking(request);
    return applyRanking(request, session, error);
}

xrd::RankingSession Bridge::computeRanking(const TaskRequest& request) const {
    // Пробная оценка идёт по тому же состоянию измерения, что и итоговое
    // уточнение: правило решения и его формулировки живут в ядре
    // (core/src/ranking.cpp), в окне остаётся только показ результата.
    const xrd::FitInput input = xrd::sliceFitInput(request.input);
    std::vector<xrd::ReferencePhase> active;
    active.reserve(request.active.size());
    for (const PhaseModel& model : request.active) active.push_back(model.phase);
    std::vector<xrd::ReferencePhase> candidates;
    candidates.reserve(request.candidates.size());
    for (const PhaseModel& model : request.candidates) candidates.push_back(model.phase);
    return xrd::ranking::rankWithFitInput(input, active, candidates, request.policy);
}

bool Bridge::applyRanking(const TaskRequest& request,
                          const xrd::RankingSession& session,
                          std::string& error) {
    // Ответ поздней фоновой задачи не применяется к изменившемуся состоянию:
    // он был посчитан для другой ревизии настроек или для другого образца.
    if (!isCurrent(request.sample_id, request.revision)) {
        error = "состояние образца изменилось — результат не применён";
        return false;
    }
    for (std::size_t i = 0; i < session.suggestions.size(); ++i) {
        const xrd::PhaseSuggestion& suggestion = session.suggestions[i];
        xrd::CandidateEvaluation evaluation;
        evaluation.phase_id = suggestion.phase_id;
        evaluation.decision = suggestion.decision;
        evaluation.decision_reason = suggestion.decision_reason;
        evaluation.status =
            suggestion.exclusion_reason.empty() ? "evaluated" : "excluded";
        evaluation.exclusion_reason = suggestion.exclusion_reason;
        evaluation.rwp_before = suggestion.rwp_before;
        evaluation.rwp_after = suggestion.rwp_after;
        evaluation.delta_rwp = suggestion.delta_rwp;
        evaluation.delta_rwp_percent_points = suggestion.delta_rwp_percent_points;
        evaluation.rwp_base = suggestion.rwp_base;
        evaluation.n_matched = suggestion.n_matched;
        evaluation.n_matched_reflections = suggestion.n_matched_reflections;
        evaluation.n_matched_peaks = suggestion.n_matched_peaks;
        evaluation.n_exclusive = suggestion.n_exclusive;
        evaluation.n_newly_explained = suggestion.n_newly_explained;

        // Диагностика — только показ результата ядра: совпавшие,
        // необъяснённые линии и пики приходят из xrd::ranking.
        const PhaseDiagnostics diag = diagnose(evaluation, suggestion);
        // Диагностика добавляется к причине решения — она одинакова и для
        // отклонённых кандидатов. Подписи соответствуют величинам, по
        // которым ядро принимает решение: независимых свидетельств (разных
        // новых пиков) столько же, сколько уникальных совпадений.
        evaluation.decision_reason +=
            "; диагностика: совпавших теоретических отражений " +
            std::to_string(diag.n_matched) +
            ", разных пиков образца " + std::to_string(evaluation.n_matched_peaks) +
            ", независимых свидетельств (разных новых пиков) " +
            std::to_string(diag.n_exclusive) +
            ", необъяснённых пиков " + std::to_string(diag.n_unmatched_obs) +
            ", сильных эталонных линий без пика " +
            std::to_string(diag.n_unmatched_ref);

        const std::vector<xrd::UnmatchedRef> refs = suggestion.unmatched_ref;
        const std::vector<xrd::UnmatchedObs> obs = suggestion.unmatched_obs;

        // Слияние с прежними оценками: переоценённые фазы заменяются, остальные
        // остаются (но помечаются устаревшими, если состояние менялось).
        bool replaced = false;
        for (std::size_t k = 0; k < sample.candidates.size(); ++k) {
            if (sample.candidates[k].phase_id != evaluation.phase_id) continue;
            sample.candidates[k] = evaluation;
            if (k < sample.diagnostics.size()) sample.diagnostics[k] = diag;
            if (k < sample.unmatched_ref.size()) sample.unmatched_ref[k] = refs;
            if (k < sample.unmatched_obs.size()) sample.unmatched_obs[k] = obs;
            replaced = true;
            break;
        }
        if (!replaced) {
            sample.candidates.push_back(evaluation);
            sample.diagnostics.push_back(diag);
            sample.unmatched_ref.push_back(refs);
            sample.unmatched_obs.push_back(obs);
        }
    }
    // Порядок: сначала подтверждённые, затем по улучшению Rwp.
    std::vector<std::size_t> order;
    for (std::size_t i = 0; i < sample.candidates.size(); ++i) order.push_back(i);
    const Sample& state = sample;
    std::stable_sort(order.begin(), order.end(),
                     [&state](std::size_t a, std::size_t b) {
                         const int priority_a =
                             decisionPriority(state.candidates[a].decision);
                         const int priority_b =
                             decisionPriority(state.candidates[b].decision);
                         if (priority_a != priority_b) return priority_a < priority_b;
                         return state.candidates[a].delta_rwp_percent_points >
                                state.candidates[b].delta_rwp_percent_points;
                     });
    std::vector<xrd::CandidateEvaluation> sorted_candidates;
    std::vector<PhaseDiagnostics> sorted_diagnostics;
    std::vector<std::vector<xrd::UnmatchedRef>> sorted_ref;
    std::vector<std::vector<xrd::UnmatchedObs>> sorted_obs;
    for (const std::size_t index : order) {
        sorted_candidates.push_back(sample.candidates[index]);
        sorted_diagnostics.push_back(index < sample.diagnostics.size()
                                          ? sample.diagnostics[index]
                                          : PhaseDiagnostics());
        sorted_ref.push_back(index < sample.unmatched_ref.size()
                                  ? sample.unmatched_ref[index]
                                  : std::vector<xrd::UnmatchedRef>());
        sorted_obs.push_back(index < sample.unmatched_obs.size()
                                  ? sample.unmatched_obs[index]
                                  : std::vector<xrd::UnmatchedObs>());
    }
    sample.candidates = sorted_candidates;
    sample.diagnostics = sorted_diagnostics;
    sample.unmatched_ref = sorted_ref;
    sample.unmatched_obs = sorted_obs;
    sample.candidates_stale = false;
    if (!sample.refinement_stale) sample.stale_reasons.clear();
    return true;
}

bool Bridge::removePhase(const std::string& phase_id, std::string& error) {
    bool found = false;
    for (const PhaseModel& active : sample.active) {
        if (active.phase.phase_id == phase_id) found = true;
    }
    if (!found) {
        error = "фаза не найдена в активном наборе";
        return false;
    }
    if (sample.x.empty()) {
        error = "профиль не загружен";
        return false;
    }
    if (sample.spectrum.empty()) {
        error = "не выбран спектр излучения";
        return false;
    }
    // Фаза снимается из активного набора: после этого все оставшиеся фазы
    // уточняются совместно, а кандидаты оцениваются заново — список
    // пересчитывается под новый набор.
    std::vector<PhaseModel> kept;
    for (const PhaseModel& active : sample.active) {
        if (active.phase.phase_id == phase_id) continue;
        kept.push_back(active);
    }
    sample.active = kept;
    syncPhaseVisibility();
    markStale("снята активная фаза");

    const std::vector<xrd::ReferencePhase> phases = activePhases();
    if (!phases.empty()) {
        // Совместное уточнение оставшихся фаз — тем же единым результатом
        // расчёта, что и итоговое уточнение.
        TaskRequest request;
        if (!prepareRefine(request, error)) return false;
        const xrd::ProfileComputation computation = computeRefinement(request);
        if (!applyRefinement(request, computation, error)) return false;
    } else {
        sample.has_refinement = false;
        sample.has_computation = false;
        sample.has_quantification = false;
    }

    // Переоценка кандидатов под новым активным набором.
    std::vector<std::size_t> remaining;
    for (std::size_t i = 0; i < sample.candidates_pool.size(); ++i) {
        const std::string& id = sample.candidates_pool[i].phase.phase_id;
        if (id == phase_id) continue;
        bool was_evaluated = false;
        for (const xrd::CandidateEvaluation& evaluation : sample.candidates) {
            if (evaluation.phase_id == id) was_evaluated = true;
        }
        if (was_evaluated) remaining.push_back(i);
    }
    if (!remaining.empty()) {
        std::string rank_error;
        if (!rankSubset(remaining, rank_error)) {
            error = "фаза снята, но повторная оценка кандидатов не выполнена: " +
                    rank_error;
            return false;
        }
    }
    sample.properties = phaseProperties();
    if (!sample.candidates_stale) sample.stale_reasons.clear();
    return true;
}

bool Bridge::addPhaseAndRerank(const std::string& phase_id, std::string& error) {
    const PhaseModel* found = nullptr;
    for (const PhaseModel& model : sample.candidates_pool) {
        if (model.phase.phase_id == phase_id) {
            found = &model;
            break;
        }
    }
    if (found == nullptr) {
        error = "кандидат не найден в списке отобранных";
        return false;
    }
    for (const PhaseModel& active : sample.active) {
        if (active.phase.phase_id == phase_id) {
            error = "фаза уже включена в активный набор";
            return false;
        }
    }
    if (sample.x.empty()) {
        error = "профиль не загружен";
        return false;
    }
    if (sample.spectrum.empty()) {
        error = "не выбран спектр излучения";
        return false;
    }

    // Активный набор изменён — прежние результаты помечаются устаревшими,
    // а новая ревизия настроек отличает новый результат от старого.
    sample.active.push_back(*found);
    syncPhaseVisibility();
    markStale("добавлена активная фаза");

    const xrd::FitInput input = slicedFitInput();
    if (input.y.size() < 5) {
        error = "после маски осталось слишком мало точек профиля";
        return false;
    }
    const std::vector<xrd::ReferencePhase> phases = activePhases();

    // Совместное уточнение активного набора — тем же состоянием, что и
    // пробная оценка кандидатов, и тем же единым результатом расчёта, что
    // и итоговое уточнение.
    TaskRequest request;
    if (!prepareRefine(request, error)) return false;
    const xrd::ProfileComputation computation = computeRefinement(request);
    if (!applyRefinement(request, computation, error)) return false;

    // Повторная оценка оставшихся кандидатов: под новым активным набором у
    // них меняются Rwp до, улучшение и число совпадений.
    std::vector<std::size_t> remaining;
    for (std::size_t i = 0; i < sample.candidates_pool.size(); ++i) {
        const std::string& id = sample.candidates_pool[i].phase.phase_id;
        if (id == phase_id) continue;
        bool was_evaluated = false;
        for (const xrd::CandidateEvaluation& evaluation : sample.candidates) {
            if (evaluation.phase_id == id) {
                was_evaluated = true;
                break;
            }
        }
        if (was_evaluated) remaining.push_back(i);
    }
    if (!remaining.empty()) {
        std::string rank_error;
        if (!rankSubset(remaining, rank_error)) {
            error = "фаза добавлена, но повторная оценка кандидатов не выполнена: " +
                    rank_error;
            return false;
        }
    }
    sample.properties = phaseProperties();
    if (!sample.candidates_stale) sample.stale_reasons.clear();
    return true;
}

// --- Эталонная фаза из файла CIF --------------------------------------------

bool Bridge::loadCifReference(const std::string& path, PhaseModel& out,
                               std::string& error) {
    xrd::CifBlock block;
    if (!xrd::readCif(path, block, error)) return false;
    const xrd::CifStructure structure = xrd::structureFromCif(block, path);
    if (!(structure.cell.a > 0.0)) {
        error = "в CIF нет параметров ячейки (нужны _cell_length_a, _cell_length_b, "
                "_cell_length_c)";
        return false;
    }
    const std::vector<xrd::PowderLine> lines = xrd::powderLines(structure, 1.5406, 1.0, 24);
    if (lines.empty()) {
        error = "в диапазоне d ≥ 1,0 Å не найдено ни одной линии";
        return false;
    }
    xrd::PhaseScattering scattering =
        xrd::scatteringFromStructure(structure, 1.5406, 1.0, 24);
    const xrd::PhaseScattering reference = xrd::corundumReference(1.5406, 1.0, 24);

    std::string phase_id = block.get({"_cod_database_code"});
    if (!phase_id.empty()) {
        phase_id = "COD-" + phase_id;
    } else {
        const std::size_t slash = path.find_last_of("/\\");
        const std::string stem = (slash == std::string::npos) ? path : path.substr(slash + 1);
        const std::size_t dot = stem.find_last_of('.');
        phase_id = (dot == std::string::npos) ? stem : stem.substr(0, dot);
    }

    PhaseModel model;
    xrd::ReferencePhase& phase = model.phase;
    phase.phase_id = phase_id;
    phase.name = structure.name.empty()
                     ? (structure.formula.empty() ? phase_id : structure.formula)
                     : structure.name;
    phase.source = "cif:" + path;
    phase.system = structure.geometry;
    phase.cell = structure.cell;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        phase.hkl.push_back(lines[i].hkl);
        phase.reference_intensities.push_back(lines[i].intensity);
    }
    if (scattering.scattering > 0.0 && reference.scattering > 0.0) {
        phase.rir = 100.0 * scattering.scattering / reference.scattering;
        phase.has_rir = true;
        phase.rir_source = "structure";
    }
    model.label = phase.name;
    out = model;
    return true;
}

xrd::CrystalSystem Bridge::parseSystem(const std::string& name,
                                                const xrd::Cell& cell) {
    return xrd::crystalSystemFor(name, cell);
}

// --- Модель фаз из JSON ------------------------------------------------------

bool Bridge::loadPhaseModel(const std::string& path, std::vector<PhaseModel>& out,
                             std::string& error, std::vector<std::string>* warnings) {
    std::ifstream stream{xrd::existingPath(path)};
    if (!stream) {
        error = "не удалось открыть файл: " + path;
        return false;
    }
    std::ostringstream buffer;
    buffer << stream.rdbuf();
    std::string parse_error;
    const xrd::Json root = xrd::Json::parse(buffer.str(), &parse_error);
    if (!parse_error.empty()) {
        error = "не удалось разобрать JSON (" + path + "): " + parse_error;
        return false;
    }
    const xrd::Json& phases = root["phases"];
    if (!phases.isArray()) {
        error = "в файле нет списка фаз: " + path;
        return false;
    }
    out.clear();
    // Модель читается тем же кодом, что и в командной строке (xrd/model_io.hpp):
    // окно и CLI не должны расходиться в понимании полей «rir» и «cell».
    std::vector<xrd::PhaseRirProblem> problems;
    const std::vector<xrd::ReferencePhase> parsed =
        xrd::parseReferencePhases(root, &problems);
    for (const xrd::ReferencePhase& parsed_phase : parsed) {
        PhaseModel model;
        xrd::ReferencePhase& phase = model.phase;
        phase = parsed_phase;
        if (phase.name.empty()) phase.name = phase.phase_id;
        if (phase.source.empty()) phase.source = path;
        if (phase.cell.a <= 0.0) phase.cell.a = 1.0;
        if (phase.hkl.empty()) {
            error = "у фазы " + phase.phase_id + " пустой список отражений";
            return false;
        }
        model.label = phase.name;
        out.push_back(model);
    }
    // Предупреждения о записанных неверно полях: файл прочитан, но коэффициент
    // рассеяния в нём получить нельзя — молча пропускать это нельзя.
    if (warnings != nullptr) {
        warnings->clear();
        for (const xrd::PhaseRirProblem& problem : problems) {
            warnings->push_back("фаза " + problem.phase_id + ": " + problem.reason);
        }
    }
    if (out.empty()) {
        error = "в файле нет ни одной фазы: " + path;
        return false;
    }
    return true;
}

// --- База эталонов из CSV ----------------------------------------------------

bool Bridge::loadReferenceDb(const std::string& path, std::vector<PhaseModel>& out,
                              std::string& error) {
    std::ifstream stream{xrd::existingPath(path)};
    if (!stream) {
        error = "не удалось открыть базу эталонов: " + path;
        return false;
    }
    std::ostringstream buffer;
    buffer << stream.rdbuf();
    const std::vector<std::string> header = xrd::readCsvHeader(buffer.str());
    if (header.empty()) {
        error = "база эталонов пуста: " + path;
        return false;
    }
    std::map<std::string, std::size_t> column;
    for (std::size_t i = 0; i < header.size(); ++i) {
        column[trim(header[i])] = i;
    }
    const auto cell = [&column](const std::vector<std::string>& row,
                                const std::string& name) -> std::string {
        const auto it = column.find(name);
        if (it == column.end() || it->second >= row.size()) return std::string();
        return trim(row[it->second]);
    };

    std::vector<std::vector<std::string>> rows = xrd::readCsvRows(buffer.str());
    std::vector<PhaseModel> phases;
    std::map<std::string, std::size_t> index;
    for (const std::vector<std::string>& row : rows) {
        const std::string id = cell(row, "phase_id");
        if (id.empty()) continue;
        xrd::Hkl hkl;
        if (!parseHkl(cell(row, "hkl"), hkl)) continue;
        auto it = index.find(id);
        if (it == index.end()) {
            PhaseModel model;
            xrd::ReferencePhase& phase = model.phase;
            phase.phase_id = id;
            phase.name = cell(row, "name");
            phase.source = cell(row, "source");
            phase.cell.a = toDouble(cell(row, "a"), 1.0);
            phase.cell.b = toDouble(cell(row, "b"), phase.cell.a);
            phase.cell.c = toDouble(cell(row, "c"), phase.cell.a);
            phase.cell.alpha = toDouble(cell(row, "alpha"), 90.0);
            phase.cell.beta = toDouble(cell(row, "beta"), 90.0);
            phase.cell.gamma = toDouble(cell(row, "gamma"), 90.0);
            phase.system = parseSystem(cell(row, "crystal_system"), phase.cell);
            const double rir = toDouble(cell(row, "rir"), 0.0);
            if (rir > 0.0) {
                phase.rir = rir;
                phase.has_rir = true;
                phase.rir_source = cell(row, "rir_source");
            }
            phase.hkl.push_back(hkl);
            phase.reference_intensities.push_back(
                toDouble(cell(row, "relative_intensity"), 0.0));
            model.label = phase.name.empty() ? id : phase.name;
            index[id] = phases.size();
            phases.push_back(model);
            continue;
        }
        xrd::ReferencePhase& phase = phases[it->second].phase;
        phase.hkl.push_back(hkl);
        phase.reference_intensities.push_back(
            toDouble(cell(row, "relative_intensity"), 0.0));
    }
    if (phases.empty()) {
        error = "в базе эталонов не найдено ни одной фазы: " + path;
        return false;
    }
    out = phases;
    return true;
}

int Bridge::adoptRirFromDatabase(std::vector<PhaseModel>& phases) const {
    int adopted = 0;
    for (PhaseModel& model : phases) {
        if (model.phase.has_rir) continue;
        for (const PhaseModel& source : sample.candidates_pool) {
            if (source.phase.phase_id != model.phase.phase_id) continue;
            if (!source.phase.has_rir) break;
            model.phase.rir = source.phase.rir;
            model.phase.has_rir = true;
            model.phase.rir_source = source.phase.rir_source;
            ++adopted;
            break;
        }
    }
    return adopted;
}

// --- Отбор кандидатов --------------------------------------------------------

int Bridge::countMatches(const PhaseModel& model, const Sample& sample,
                         double tolerance_deg) {
    int matches = 0;
    const double lambda = sample.radiation.primaryWavelength();
    const std::vector<xrd::Peak> peaks = effectivePeaksOf(sample);
    for (const xrd::Hkl& hkl : model.phase.hkl) {
        const double d = xrd::dSpacing(model.phase.system, model.phase.cell, hkl);
        if (!(d > 0.0)) continue;
        double two_theta = 0.0;
        if (!xrd::twoThetaBragg(d, lambda, two_theta)) continue;
        bool found = false;
        for (const xrd::Peak& peak : peaks) {
            if (std::fabs(peak.two_theta_deg - two_theta) <= tolerance_deg) {
                found = true;
                break;
            }
        }
        if (found) ++matches;
    }
    return matches;
}

std::vector<std::size_t> Bridge::preselectCandidates(
    const std::vector<PhaseModel>& phases, const Sample& sample,
    double tolerance_deg, std::size_t limit) {
    std::vector<std::pair<int, std::size_t>> scored;
    for (std::size_t i = 0; i < phases.size(); ++i) {
        const int matches = countMatches(phases[i], sample, tolerance_deg);
        if (matches >= 2) scored.emplace_back(matches, i);
    }
    std::sort(scored.begin(), scored.end(),
              [](const std::pair<int, std::size_t>& a,
                 const std::pair<int, std::size_t>& b) {
                  if (a.first != b.first) return a.first > b.first;
                  return a.second < b.second;
              });
    std::vector<std::size_t> out;
    for (const auto& item : scored) {
        if (out.size() >= limit) break;
        out.push_back(item.second);
    }
    return out;
}

// --- Сохранение и загрузка проекта -------------------------------------------

namespace {

/// Версия схемы проекта.
///
/// xrdtoolkit/2 — первая версия: образец, излучение, фон, ручные пики и
/// ширины, схема весов, принятые фазы.
/// xrdtoolkit/3 — текущая версия: добавлены маска точек, настройки
/// сглаживания, флаг уточнения решёток, спектр излучения, файлы структур и
/// относительные пути внутри переносимого каталога.
constexpr const char* kProjectSchema = "xrdtoolkit/3";

/// Путь файла относительно каталога проекта.
///
/// Переносимый каталог проекта сохраняется целиком: файлы внутри него
/// записываются относительными путями, поэтому каталог переносится вместе с
/// проектом. Файл вне каталога записывается абсолютным путём.
std::string projectRelativePath(const std::string& file,
                                const std::filesystem::path& project_dir) {
    if (file.empty()) return file;
    std::error_code code;
    const std::filesystem::path relative = std::filesystem::relative(
        std::filesystem::path(file), project_dir, code);
    if (code) return file;
    const std::string text = relative.generic_string();
    if (text.empty()) return file;
    // Путь вне каталога проекта (../..) остаётся абсолютным.
    if (text == ".." || text.rfind("../", 0) == 0) return file;
    return text;
}

/// Путь из проекта: относительный отсчитывается от каталога проекта.
std::filesystem::path projectResolvedPath(const std::string& stored,
                                           const std::filesystem::path& project_dir) {
    const std::filesystem::path path(stored);
    if (path.is_absolute()) return path;
    return project_dir / path;
}

/// Существует ли файл на диске.
bool projectFileExists(const std::filesystem::path& path) {
    std::error_code code;
    return std::filesystem::exists(path, code);
}

/// Восстанавливает показатели качества из блока проекта.
xrd::CurveQuality readQualityBlock(const xrd::Json& json) {
    xrd::CurveQuality quality;
    if (json.isNull()) return quality;
    quality.Rp = json["Rp"].asNumber(0.0);
    quality.RMSE = json["RMSE"].asNumber(0.0);
    quality.mean_bias = json["mean_bias"].asNumber(0.0);
    quality.SSE = json["SSE"].asNumber(0.0);
    quality.n_points = static_cast<int>(json["n_points"].asInt(0));
    quality.weights_scheme = json["weights_scheme"].asString(xrd::kWeightsUnit);
    quality.weights_scheme_label =
        json["weights_scheme_label"].asString(xrd::weightsSchemeLabel(quality.weights_scheme));
    if (json["chi2"].isNumber()) {
        quality.has_chi2 = true;
        quality.chi2 = json["chi2"].asNumber(0.0);
    } else {
        quality.chi2_reason = json["chi2_reason"].asString("");
    }
    quality.residual_kind = json["residual_kind"].asString("raw");
    quality.local_window_deg = json["local_window_deg"].asNumber(0.0);
    const auto readIntervals = [](const xrd::Json& array) {
        std::vector<xrd::CurveInterval> intervals;
        for (std::size_t i = 0; i < array.size(); ++i) {
            const xrd::Json& item = array.at(i);
            xrd::CurveInterval interval;
            interval.from_deg = item["from_deg"].asNumber(0.0);
            interval.to_deg = item["to_deg"].asNumber(0.0);
            interval.n_points = static_cast<int>(item["n_points"].asInt(0));
            interval.rmse = item["rmse"].asNumber(0.0);
            interval.max_abs_delta = item["max_abs_delta"].asNumber(0.0);
            interval.max_abs_delta_at_deg = item["max_abs_delta_at_deg"].asNumber(0.0);
            interval.share_of_sse = item["share_of_sse"].asNumber(0.0);
            intervals.push_back(interval);
        }
        return intervals;
    };
    quality.local_windows = readIntervals(json["local_windows"]);
    quality.worst = readIntervals(json["worst_intervals"]);
    return quality;
}

}  // namespace

bool Bridge::saveProject(const std::string& path, std::string& error) const {
    if (!sample.loaded) {
        error = "нечего сохранять: образец не загружен";
        return false;
    }
    const std::filesystem::path project_path = xrd::existingPath(path);
    const std::filesystem::path project_dir =
        project_path.has_parent_path() ? project_path.parent_path()
                                       : std::filesystem::path(".");
    xrd::Json root = xrd::Json::object();
    root.set("kind", xrd::Json::string("project"));
    root.set("schema", xrd::Json::string(kProjectSchema));
    root.set("program", xrd::Json::string("xrdtoolkit-qt"));
    // Источник измерения: путь внутри переносимого каталога сохраняется
    // относительным, чтобы каталог можно было перенести целиком.
    root.set("sample_path", xrd::Json::string(
        projectRelativePath(sample.path, project_dir)));
    root.set("sample_label", xrd::Json::string(sample.label));

    xrd::Json radiation_json = xrd::Json::object();
    radiation_json.set("mode", xrd::Json::string(
        sample.radiation.mode == xrd::RadiationMode::FromHeader ? "from_header"
        : sample.radiation.mode == xrd::RadiationMode::Single    ? "single"
        : sample.radiation.mode == xrd::RadiationMode::CuKa1     ? "cu_ka1"
        : sample.radiation.mode == xrd::RadiationMode::CuDoublet ? "cu_doublet"
                                                               : "custom"));
    radiation_json.set("lambda1_A", xrd::Json::number(sample.radiation.lambda1_A));
    radiation_json.set("lambda2_A", xrd::Json::number(sample.radiation.lambda2_A));
    radiation_json.set("ratio", xrd::Json::number(sample.radiation.ratio));
    radiation_json.set("header_lambda_A", sample.radiation.has_header_lambda
                                             ? xrd::Json::number(sample.radiation.header_lambda_A)
                                             : xrd::Json::null());
    // Спектр излучения целиком: компоненты и отношение дублета. По нему
    // восстанавливается режим «одночастотный / дублет / из заголовка».
    xrd::Json spectrum_json = xrd::Json::array();
    for (const xrd::SpectrumComponent& component : sample.spectrum) {
        xrd::Json item = xrd::Json::object();
        item.set("wavelength_A", xrd::Json::number(component.wavelength_A));
        item.set("intensity_ratio", xrd::Json::number(component.intensity_ratio));
        item.set("role", xrd::Json::string(component.role));
        item.set("source", xrd::Json::string(component.source));
        spectrum_json.push(item);
    }
    radiation_json.set("spectrum", spectrum_json);
    root.set("radiation", radiation_json);

    // Настройки сглаживания: сглаживание — независимая операция, её
    // параметры хранятся вместе с проектом.
    xrd::Json denoise_json = xrd::Json::object();
    denoise_json.set("enabled", xrd::Json::boolean(denoise_options_.enabled));
    denoise_json.set("window_points", xrd::Json::integer(denoise_options_.window_points));
    denoise_json.set("poly_order", xrd::Json::integer(denoise_options_.poly_order));
    {
        // Угловой охват окна считается по шагу сетки образца: окно задано
        // в градусах, а фильтр работает по точкам.
        const double step = sample.x.size() > 1
                                ? (sample.x.back() - sample.x.front()) /
                                      static_cast<double>(sample.x.size() - 1)
                                : 0.0;
        denoise_json.set("step_deg", xrd::Json::number(step));
        denoise_json.set("window_width_deg",
                         xrd::Json::number(step * denoise_options_.window_points));
        denoise_json.set("units", xrd::Json::string(
            "window_points — точки окна фильтра; window_width_deg — тот же "
            "окон в градусах 2θ при шаге сетки образца"));
    }
    root.set("denoise", denoise_json);

    xrd::Json background_json = xrd::Json::object();
    background_json.set("method", xrd::Json::string(
        sample.background_manual ? "manual" : sample.background_method));
    background_json.set("degree", xrd::Json::integer(sample.background_degree));
    background_json.set("interpolation", xrd::Json::string(sample.interpolation));
    background_json.set("boundary", xrd::Json::string(sample.boundary));
    background_json.set("subtract", xrd::Json::boolean(sample.subtract_background));
    xrd::Json anchors = xrd::Json::array();
    for (const Anchor& anchor : sample.anchors) {
        xrd::Json item = xrd::Json::object();
        item.set("two_theta_deg", xrd::Json::number(anchor.two_theta_deg));
        item.set("intensity", xrd::Json::number(anchor.intensity));
        anchors.push(item);
    }
    background_json.set("anchors", anchors);
    root.set("background", background_json);

    // Профиль и разностная кривая: те же массивы, что пишет команда refine
    // CLI, — по ним проверяется совпадение окна и командной строки.
    root.set("profile", profileJsonBlock(sample));

    xrd::Json peaks_json = xrd::Json::object();
    xrd::Json manual = xrd::Json::array();
    for (const ManualPeak& peak : sample.manual_peaks) {
        xrd::Json item = xrd::Json::object();
        item.set("two_theta_deg", xrd::Json::number(peak.two_theta_deg));
        item.set("intensity", xrd::Json::number(peak.intensity));
        item.set("fwhm_deg", xrd::Json::number(peak.fwhm_deg));
        manual.push(item);
    }
    peaks_json.set("manual", manual);
    xrd::Json widths = xrd::Json::array();
    for (const PeakWidth& width : sample.peak_widths) {
        xrd::Json item = xrd::Json::object();
        item.set("two_theta_deg", xrd::Json::number(width.two_theta_deg));
        item.set("fwhm_deg", xrd::Json::number(width.fwhm_deg));
        widths.push(item);
    }
    peaks_json.set("widths", widths);
    // Найденные пики: они восстанавливаются вместе с проектом (кроме
    // случая, когда пики пересчитываются по восстановленным настройкам).
    xrd::Json detected = xrd::Json::array();
    for (const xrd::Peak& peak : sample.peaks) {
        xrd::Json item = xrd::Json::object();
        item.set("two_theta_deg", xrd::Json::number(peak.two_theta_deg));
        item.set("intensity", xrd::Json::number(peak.intensity));
        item.set("intensity_raw", xrd::Json::number(peak.intensity_raw));
        item.set("fwhm_deg", xrd::Json::number(peak.fwhm_deg));
        item.set("prominence", xrd::Json::number(peak.prominence));
        item.set("left_base_two_theta_deg",
                 xrd::Json::number(peak.left_base_two_theta_deg));
        item.set("right_base_two_theta_deg",
                 xrd::Json::number(peak.right_base_two_theta_deg));
        detected.push(item);
    }
    peaks_json.set("detected", detected);
    root.set("peaks", peaks_json);

    // Полная кривая: суммарная кривая I_fit, оба остатка, компоненты
    // разложения и качество по всему диапазону. По этому блоку проект
    // восстанавливает результат без повторного уточнения.
    xrd::Json curve_json = xrd::Json::object();
    curve_json.set("mode", xrd::Json::string(sample.curve_mode));
    curve_json.set("mode_note", xrd::Json::string(
        "режим указан явно: эмпирическое разложение описывает форму кривой, "
        "фазовая модель — её состав"));
    const auto numbersJson = [](const std::vector<double>& values) {
        xrd::Json array = xrd::Json::array();
        for (const double value : values) array.push(xrd::Json::number(value));
        return array;
    };
    curve_json.set("fit", numbersJson(sample.fit_curve));
    curve_json.set("residual_raw", numbersJson(sample.residual_raw));
    curve_json.set("residual_smooth", numbersJson(sample.residual_smooth));
    xrd::Json segments_json = xrd::Json::array();
    for (const xrd::CurveSegment& segment : sample.segments) {
        xrd::Json item = xrd::Json::object();
        item.set("begin", xrd::Json::integer(static_cast<long long>(segment.begin)));
        item.set("end", xrd::Json::integer(static_cast<long long>(segment.end)));
        segments_json.push(item);
    }
    curve_json.set("segments", segments_json);
    xrd::Json components_json = xrd::Json::array();
    for (const xrd::CurveComponent& component : sample.components) {
        xrd::Json item = xrd::Json::object();
        item.set("two_theta_deg", xrd::Json::number(component.two_theta_deg));
        item.set("height", xrd::Json::number(component.height));
        item.set("fwhm_deg", xrd::Json::number(component.fwhm_deg));
        item.set("area", xrd::Json::number(component.area));
        item.set("mixing", xrd::Json::number(component.mixing));
        item.set("parameter_source", xrd::Json::string(component.parameter_source));
        item.set("ambiguous", xrd::Json::boolean(component.ambiguous));
        item.set("ambiguity_reason", component.ambiguity_reason.empty()
                                         ? xrd::Json::null()
                                         : xrd::Json::string(component.ambiguity_reason));
        components_json.push(item);
    }
    curve_json.set("components", components_json);
    const auto qualityJson = [](const xrd::CurveQuality& quality) {
        xrd::Json json = xrd::Json::object();
        json.set("Rp", xrd::Json::number(quality.Rp));
        json.set("RMSE", xrd::Json::number(quality.RMSE));
        json.set("mean_bias", xrd::Json::number(quality.mean_bias));
        json.set("SSE", xrd::Json::number(quality.SSE));
        json.set("n_points", xrd::Json::integer(quality.n_points));
        json.set("weights_scheme", xrd::Json::string(quality.weights_scheme));
        json.set("weights_scheme_label",
                 xrd::Json::string(quality.weights_scheme_label));
        if (quality.has_chi2) {
            json.set("chi2", xrd::Json::number(quality.chi2));
            json.set("chi2_reason", xrd::Json::null());
        } else {
            json.set("chi2", xrd::Json::null());
            json.set("chi2_reason", xrd::Json::string(quality.chi2_reason));
        }
        json.set("residual_kind", xrd::Json::string(quality.residual_kind));
        json.set("local_window_deg", xrd::Json::number(quality.local_window_deg));
        const auto intervalJson = [](const xrd::CurveInterval& interval) {
            xrd::Json item = xrd::Json::object();
            item.set("from_deg", xrd::Json::number(interval.from_deg));
            item.set("to_deg", xrd::Json::number(interval.to_deg));
            item.set("n_points", xrd::Json::integer(interval.n_points));
            item.set("rmse", xrd::Json::number(interval.rmse));
            item.set("max_abs_delta", xrd::Json::number(interval.max_abs_delta));
            item.set("max_abs_delta_at_deg",
                     xrd::Json::number(interval.max_abs_delta_at_deg));
            item.set("share_of_sse", xrd::Json::number(interval.share_of_sse));
            return item;
        };
        xrd::Json local = xrd::Json::array();
        for (const xrd::CurveInterval& interval : quality.local_windows) {
            local.push(intervalJson(interval));
        }
        json.set("local_windows", local);
        xrd::Json worst = xrd::Json::array();
        for (const xrd::CurveInterval& interval : quality.worst) {
            worst.push(intervalJson(interval));
        }
        json.set("worst_intervals", worst);
        return json;
    };
    curve_json.set("quality_raw", qualityJson(sample.quality));
    curve_json.set("quality_smooth", qualityJson(sample.quality_smooth));
    root.set("curve", curve_json);

    // Наблюдаемые группы: аддитивный блок (старые проекты его не содержат
    // и читаются без изменений). В нём — что измерено, чем описано и почему
    // принято именно такое решение.
    root.set("groups", groupsJson(sample.groups));

    xrd::Json mask_json = xrd::Json::object();
    mask_json.set("weights_scheme", xrd::Json::string(sample.weights_scheme));
    int masked = 0;
    for (const char flag : sample.mask) {
        if (!flag) ++masked;
    }
    mask_json.set("masked_points", xrd::Json::integer(masked));
    // Маска сохраняется поточечно: без неё восстановленный проект считался
    // бы по другому набору точек, а метрики — по другой шкале.
    xrd::Json mask_points = xrd::Json::array();
    for (const char flag : sample.mask) {
        mask_points.push(xrd::Json::boolean(flag != 0));
    }
    mask_json.set("mask", mask_points);
    // Разрешённые параметры уточнения: флаг уточнения решёток.
    mask_json.set("refine_cell", xrd::Json::boolean(sample.refine_cell));
    root.set("analysis", mask_json);

    xrd::Json active_json = xrd::Json::array();
    for (const PhaseModel& model : sample.active) {
        xrd::Json item = xrd::Json::object();
        item.set("phase_id", xrd::Json::string(model.phase.phase_id));
        item.set("name", xrd::Json::string(model.phase.name));
        item.set("source", xrd::Json::string(model.phase.source));
        // Файл структуры (CIF): путь внутри переносимого каталога — относительный.
        if (model.phase.source.rfind("cif:", 0) == 0) {
            item.set("cif_path",
                     xrd::Json::string(projectRelativePath(
                         model.phase.source.substr(4), project_dir)));
        } else {
            item.set("cif_path", xrd::Json::null());
        }
        item.set("system", xrd::Json::string(xrd::crystalSystemName(model.phase.system)));
        xrd::Json cell = xrd::Json::object();
        cell.set("a", xrd::Json::number(model.phase.cell.a));
        cell.set("b", xrd::Json::number(model.phase.cell.b));
        cell.set("c", xrd::Json::number(model.phase.cell.c));
        cell.set("alpha", xrd::Json::number(model.phase.cell.alpha));
        cell.set("beta", xrd::Json::number(model.phase.cell.beta));
        cell.set("gamma", xrd::Json::number(model.phase.cell.gamma));
        item.set("cell", cell);
        xrd::Json hkl = xrd::Json::array();
        for (const xrd::Hkl& triple : model.phase.hkl) {
            xrd::Json entry = xrd::Json::array();
            entry.push(xrd::Json::integer(triple.h));
            entry.push(xrd::Json::integer(triple.k));
            entry.push(xrd::Json::integer(triple.l));
            hkl.push(entry);
        }
        item.set("hkl", hkl);
        xrd::Json intensities = xrd::Json::array();
        for (const double value : model.phase.reference_intensities) {
            intensities.push(xrd::Json::number(value));
        }
        item.set("reference_intensities", intensities);
        item.set("rir", model.phase.has_rir ? xrd::Json::number(model.phase.rir)
                                            : xrd::Json::null());
        item.set("rir_source", model.phase.rir_source.empty()
                                   ? xrd::Json::null()
                                   : xrd::Json::string(model.phase.rir_source));
        active_json.push(item);
    }
    root.set("active_phases", active_json);

    // Запись атомарная: сначала во временный файл рядом с проектом,
    // затем переименование. Неудачное сохранение оставляет предыдущую
    // рабочую версию проекта доступной.
    const std::filesystem::path target = xrd::existingPath(path);
    const std::filesystem::path temporary =
        std::filesystem::path(target.string() + ".tmp");
    {
        std::ofstream stream{temporary};
        if (!stream) {
            error = "не удалось записать проект: " + path;
            return false;
        }
        stream << root.dump(2);
        stream.flush();
        if (!stream) {
            error = "не удалось записать проект: " + path;
            std::error_code remove_code;
            std::filesystem::remove(temporary, remove_code);
            return false;
        }
    }
    std::error_code rename_code;
    std::filesystem::rename(temporary, target, rename_code);
    if (rename_code) {
        // Запасной путь: копирование с перезаписью (переименование может
        // быть недоступно на некоторых файловых системах).
        std::error_code copy_code;
        std::filesystem::copy_file(temporary, target,
                                   std::filesystem::copy_options::overwrite_existing,
                                   copy_code);
        std::error_code remove_code;
        std::filesystem::remove(temporary, remove_code);
        if (copy_code) {
            error = "не удалось сохранить проект: " + copy_code.message();
            return false;
        }
    }
    return true;
}

bool Bridge::loadProject(const std::string& path, std::string& error) {
    std::ifstream stream{xrd::existingPath(path)};
    if (!stream) {
        error = "не удалось открыть проект: " + path;
        return false;
    }
    std::ostringstream buffer;
    buffer << stream.rdbuf();
    std::string parse_error;
    const xrd::Json root = xrd::Json::parse(buffer.str(), &parse_error);
    if (!parse_error.empty()) {
        error = "не удалось разобрать проект (" + path + "): " + parse_error;
        return false;
    }
    if (root["kind"].asString() != "project") {
        error = "файл не является проектом xrdtoolkit: " + path;
        return false;
    }
    // Версия схемы проекта: читаются и старые проекты (xrdtoolkit/2),
    // отсутствующие в них поля берутся из настроек по умолчанию.
    const std::string schema = root["schema"].asString("xrdtoolkit/2");
    if (schema != "xrdtoolkit/2" && schema != kProjectSchema) {
        error = "неизвестная версия схемы проекта: " + schema;
        return false;
    }
    project_path_ = path;
    project_root_ = root;
    const std::filesystem::path project_file = xrd::existingPath(path);
    const std::filesystem::path project_dir =
        project_file.has_parent_path() ? project_file.parent_path()
                                       : std::filesystem::path(".");

    // Файл измерения: относительный путь отсчитывается от каталога проекта.
    const std::string stored_path = root["sample_path"].asString();
    if (stored_path.empty()) {
        error = "в проекте не указан файл измерения: " + path;
        return false;
    }
    const std::filesystem::path resolved = projectResolvedPath(stored_path, project_dir);
    if (!projectFileExists(resolved)) {
        // Отсутствующий файл называется поимённо; текущее состояние образца
        // при этом не разрушается — ссылку можно восстановить.
        MissingFile missing;
        missing.role = "measurement";
        missing.path = resolved.string();
        sample.missing_files.push_back(missing);
        error = "файл измерения не найден: " + resolved.string();
        return false;
    }
    if (!loadProfile(resolved.string(), error)) {
        error = "профиль проекта не прочитан: " + error;
        return false;
    }
    return applyProjectState(root, project_dir, error);
}

bool Bridge::applyProjectState(const xrd::Json& root,
                                const std::filesystem::path& project_dir,
                                std::string& error) {
    sample.missing_files.clear();
    sample.load_warnings.clear();
    const std::string sample_label = root["sample_label"].asString();
    if (!sample_label.empty()) sample.label = sample_label;
    const xrd::Json& radiation = root["radiation"];
    const std::string mode = radiation["mode"].asString("from_header");
    if (mode == "from_header") {
        sample.radiation.mode = xrd::RadiationMode::FromHeader;
    } else if (mode == "single") {
        sample.radiation.mode = xrd::RadiationMode::Single;
    } else if (mode == "doublet" || mode == "cu_doublet") {
        // «doublet» — имя из старых проектов, «cu_doublet» — текущее.
        sample.radiation.mode = xrd::RadiationMode::CuDoublet;
    } else if (mode == "cu_ka1") {
        sample.radiation.mode = xrd::RadiationMode::CuKa1;
    } else {
        sample.radiation.mode = xrd::RadiationMode::Custom;
    }
    sample.radiation.lambda1_A = radiation["lambda1_A"].asNumber(sample.radiation.lambda1_A);
    sample.radiation.lambda2_A = radiation["lambda2_A"].asNumber(sample.radiation.lambda2_A);
    sample.radiation.ratio = radiation["ratio"].asNumber(sample.radiation.ratio);
    if (radiation["header_lambda_A"].isNumber()) {
        sample.radiation.header_lambda_A = radiation["header_lambda_A"].asNumber(0.0);
        sample.radiation.has_header_lambda = sample.radiation.header_lambda_A > 0.0;
    }

    // Настройки сглаживания: окно задано в градусах, поэтому число точек
    // пересчитывается по шагу сетки ВОССТАНОВЛЕННОГО образца.
    const xrd::Json& denoise = root["denoise"];
    if (!denoise.isNull()) {
        denoise_options_.enabled = denoise["enabled"].asBool(denoise_options_.enabled);
        denoise_options_.poly_order = denoise["poly_order"].asInt(denoise_options_.poly_order);
        denoise_options_.window_points =
            denoise["window_points"].asInt(denoise_options_.window_points);
        double width_deg = denoise["window_deg"].asNumber(0.0);
        if (!(width_deg > 0.0)) width_deg = denoise["window_width_deg"].asNumber(0.0);
        const double step = sample.x.size() > 1
                                ? (sample.x.back() - sample.x.front()) /
                                      static_cast<double>(sample.x.size() - 1)
                                : 0.0;
        if (width_deg > 0.0 && step > 0.0) {
            denoise_options_.window_points = xrd::denoiseWindowPoints(
                width_deg, step, denoise_options_.window_points);
            smooth_window_deg_ = width_deg;
        }
    }

    const xrd::Json& background = root["background"];
    sample.background_method = background["method"].asString(sample.background_method);
    sample.background_manual = (sample.background_method == "manual");
    sample.background_degree = static_cast<int>(background["degree"].asInt(sample.background_degree));
    sample.interpolation = background["interpolation"].asString(sample.interpolation);
    sample.boundary = background["boundary"].asString(sample.boundary);
    sample.subtract_background = background["subtract"].asBool(false);
    sample.anchors.clear();
    const xrd::Json& anchors = background["anchors"];
    for (std::size_t i = 0; i < anchors.size(); ++i) {
        Anchor anchor;
        anchor.two_theta_deg = anchors.at(i)["two_theta_deg"].asNumber(0.0);
        anchor.intensity = anchors.at(i)["intensity"].asNumber(0.0);
        sample.anchors.push_back(anchor);
    }

    const xrd::Json& peaks = root["peaks"];
    sample.manual_peaks.clear();
    const xrd::Json& manual = peaks["manual"];
    for (std::size_t i = 0; i < manual.size(); ++i) {
        ManualPeak peak;
        peak.two_theta_deg = manual.at(i)["two_theta_deg"].asNumber(0.0);
        peak.intensity = manual.at(i)["intensity"].asNumber(0.0);
        peak.fwhm_deg = manual.at(i)["fwhm_deg"].asNumber(0.0);
        sample.manual_peaks.push_back(peak);
    }
    sample.peak_widths.clear();
    const xrd::Json& widths = peaks["widths"];
    for (std::size_t i = 0; i < widths.size(); ++i) {
        PeakWidth width;
        width.two_theta_deg = widths.at(i)["two_theta_deg"].asNumber(0.0);
        width.fwhm_deg = widths.at(i)["fwhm_deg"].asNumber(0.0);
        sample.peak_widths.push_back(width);
    }

    const xrd::Json& analysis = root["analysis"];
    sample.weights_scheme = analysis["weights_scheme"].asString(sample.weights_scheme);
    // Разрешённые параметры уточнения: флаг уточнения решёток.
    sample.refine_cell = analysis["refine_cell"].asBool(sample.refine_cell);
    // Маска поточечно: без неё набор точек анализа был бы другим.
    const xrd::Json& mask_points = analysis["mask"];
    if (mask_points.size() == sample.x.size() && !sample.x.empty()) {
        sample.mask.assign(sample.x.size(), 1);
        for (std::size_t i = 0; i < mask_points.size(); ++i) {
            sample.mask[i] = mask_points.at(i).asBool(true) ? 1 : 0;
        }
    }

    sample.active.clear();
    const xrd::Json& active = root["active_phases"];
    for (std::size_t i = 0; i < active.size(); ++i) {
        const xrd::Json& item = active.at(i);
        PhaseModel model;
        xrd::ReferencePhase& phase = model.phase;
        phase.phase_id = item["phase_id"].asString();
        phase.name = item["name"].asString(phase.phase_id);
        phase.source = item["source"].asString();
        phase.system = parseSystem(item["system"].asString("cubic"), phase.cell);
        const xrd::Json& cell = item["cell"];
        phase.cell.a = cell["a"].asNumber(1.0);
        phase.cell.b = cell["b"].asNumber(phase.cell.a);
        phase.cell.c = cell["c"].asNumber(phase.cell.a);
        phase.cell.alpha = cell["alpha"].asNumber(90.0);
        phase.cell.beta = cell["beta"].asNumber(90.0);
        phase.cell.gamma = cell["gamma"].asNumber(90.0);
        const xrd::Json& hkl = item["hkl"];
        for (std::size_t k = 0; k < hkl.size(); ++k) {
            const xrd::Json& triple = hkl.at(k);
            xrd::Hkl h;
            h.h = static_cast<int>(triple.at(0).asInt(0));
            h.k = static_cast<int>(triple.at(1).asInt(0));
            h.l = static_cast<int>(triple.at(2).asInt(0));
            phase.hkl.push_back(h);
        }
        const xrd::Json& intensities = item["reference_intensities"];
        for (std::size_t k = 0; k < intensities.size(); ++k) {
            phase.reference_intensities.push_back(intensities.at(k).asNumber(0.0));
        }
        if (item["rir"].isNumber()) {
            phase.rir = item["rir"].asNumber(0.0);
            phase.has_rir = phase.rir > 0.0;
        }
        if (item["rir_source"].isString()) {
            phase.rir_source = item["rir_source"].asString();
        }
        // Файл структуры: если он есть на диске, ссылка обновляется на
        // найденный путь; если файла нет, он называется поимённо, а фаза
        // остаётся восстановленной из данных проекта. Другая структура с
        // похожим именем не подставляется.
        const xrd::Json& cif_path = item["cif_path"];
        std::filesystem::path cif;
        if (cif_path.isString() && !cif_path.asString().empty()) {
            cif = projectResolvedPath(cif_path.asString(), project_dir);
        } else if (phase.source.rfind("cif:", 0) == 0) {
            // Старый проект: путь абсолютный. В переносимом каталоге ищем
            // файл с тем же именем — подмена другой структуры не происходит.
            const std::string name =
                std::filesystem::path(phase.source.substr(4)).filename().string();
            const std::filesystem::path candidate = project_dir / name;
            if (!name.empty() && projectFileExists(candidate)) cif = candidate;
        }
        if (!cif.empty()) {
            if (projectFileExists(cif)) {
                phase.source = "cif:" + cif.string();
            } else {
                MissingFile missing;
                missing.role = "cif";
                missing.path = cif.string();
                missing.phase_id = phase.phase_id;
                sample.missing_files.push_back(missing);
                sample.load_warnings.push_back(
                    "файл структуры не найден: " + cif.string() +
                    " (фаза " + phase.phase_id +
                    " восстановлена из данных проекта; ссылку можно восстановить)");
            }
        }
        model.label = phase.name.empty() ? phase.phase_id : phase.name;
        sample.active.push_back(model);
    }
    syncPhaseVisibility();
    updateSpectrum();
    // Фон и пики пересчитываются по восстановленным настройкам.
    std::string recompute_error;
    if (!recompute(recompute_error)) {
        error = "состояние проекта восстановлено, но фон и пики не пересчитаны: " +
                recompute_error;
        return false;
    }
    // Полная кривая восстанавливается из проекта: суммарная кривая I_fit,
    // оба остатка, компоненты разложения и показатели качества. Пересчёт
    // фона и пиков выше этого не отменяет — он приводит обработку к
    // восстановленным настройкам.
    const xrd::Json& curve = root["curve"];
    if (!curve.isNull()) {
        const auto readNumbers = [](const xrd::Json& array) {
            std::vector<double> values;
            values.reserve(array.size());
            for (std::size_t i = 0; i < array.size(); ++i) {
                values.push_back(array.at(i).asNumber(0.0));
            }
            return values;
        };
        sample.curve_mode = curve["mode"].asString(sample.curve_mode);
        sample.fit_curve = readNumbers(curve["fit"]);
        sample.residual_raw = readNumbers(curve["residual_raw"]);
        sample.residual_smooth = readNumbers(curve["residual_smooth"]);
        sample.segments.clear();
        const xrd::Json& segments = curve["segments"];
        for (std::size_t i = 0; i < segments.size(); ++i) {
            const xrd::Json& item = segments.at(i);
            xrd::CurveSegment segment;
            segment.begin = static_cast<std::size_t>(item["begin"].asInt(0));
            segment.end = static_cast<std::size_t>(item["end"].asInt(0));
            sample.segments.push_back(segment);
        }
        sample.components.clear();
        const xrd::Json& components = curve["components"];
        for (std::size_t i = 0; i < components.size(); ++i) {
            const xrd::Json& item = components.at(i);
            xrd::CurveComponent component;
            component.two_theta_deg = item["two_theta_deg"].asNumber(0.0);
            component.height = item["height"].asNumber(0.0);
            component.fwhm_deg = item["fwhm_deg"].asNumber(0.0);
            component.area = item["area"].asNumber(0.0);
            component.mixing = item["mixing"].asNumber(0.5);
            component.parameter_source = item["parameter_source"].asString("detected");
            component.ambiguous = item["ambiguous"].asBool(false);
            component.ambiguity_reason = item["ambiguity_reason"].asString("");
            sample.components.push_back(component);
        }
        sample.quality = readQualityBlock(curve["quality_raw"]);
        sample.quality_smooth = readQualityBlock(curve["quality_smooth"]);
    }
    // Наблюдаемые группы: если проект их содержит, они восстанавливаются
    // как есть; иначе группы пересобираются по восстановленным компонентам
    // (старые проекты читаются).
    const xrd::Json& groups = root["groups"];
    if (!groups.isNull() && groups.size() > 0) {
        sample.groups = readGroups(groups);
        sample.has_groups = !sample.groups.empty();
    } else {
        sample.groups.clear();
        sample.has_groups = false;
    }

    // Найденные пики: если пересчёт по восстановленным настройкам ничего не
    // дал, берутся пики, сохранённые в проекте.
    if (sample.peaks.empty()) {
        const xrd::Json& detected = peaks["detected"];
        for (std::size_t i = 0; i < detected.size(); ++i) {
            const xrd::Json& item = detected.at(i);
            xrd::Peak peak;
            peak.index = static_cast<int>(i);
            peak.two_theta_deg = item["two_theta_deg"].asNumber(0.0);
            peak.intensity = item["intensity"].asNumber(0.0);
            peak.intensity_raw = item["intensity_raw"].asNumber(0.0);
            peak.fwhm_deg = item["fwhm_deg"].asNumber(0.0);
            peak.prominence = item["prominence"].asNumber(0.0);
            peak.left_base_two_theta_deg = item["left_base_two_theta_deg"].asNumber(0.0);
            peak.right_base_two_theta_deg = item["right_base_two_theta_deg"].asNumber(0.0);
            sample.peaks.push_back(peak);
        }
    }
    // Единый результат расчёта восстанавливается из блока profile: без него
    // открытый проект не показывал бы расчётную кривую и остаток, и экспорт
    // отличался бы от сохранённого.
    restoreComputation(root["profile"]);

    // Группы в проекте нет — они собираются по восстановленным
    // компонентам, чтобы список групп соответствовал открытому проекту.
    if (!sample.has_groups) rebuildGroups();
    markStale("загружен проект");
    sample.computation_stale = false;
    return true;
}

bool Bridge::restoreComputation(const xrd::Json& profile) {
    // Восстановление единого результата расчёта из блока profile проекта.
    //
    // Массивы читаются как есть: это те же числа, что показывал график и
    // что попадали в экспорт до сохранения. Ничего не пересчитывается.
    if (profile.isNull()) return false;
    const auto readNumbers = [](const xrd::Json& array) {
        std::vector<double> values;
        values.reserve(array.size());
        for (std::size_t i = 0; i < array.size(); ++i) {
            values.push_back(array.at(i).asNumber(0.0));
        }
        return values;
    };
    const auto readMask = [](const xrd::Json& array) {
        std::vector<char> values;
        values.reserve(array.size());
        for (std::size_t i = 0; i < array.size(); ++i) {
            values.push_back(array.at(i).asBool(true) ? 1 : 0);
        }
        return values;
    };
    const std::vector<double> calculated = readNumbers(profile["calculated"]);
    if (calculated.size() != sample.x.size() || sample.x.empty()) return false;
    sample.computation.x = sample.x;
    sample.computation.raw = sample.raw;
    sample.computation.background =
        sample.background.size() == sample.x.size()
            ? sample.background
            : readNumbers(profile["background"]);
    sample.computation.mask =
        sample.mask.size() == sample.x.size() ? sample.mask : readMask(profile["mask"]);
    const std::vector<double> observed = readNumbers(profile["observed"]);
    sample.computation.observed =
        observed.size() == sample.x.size() ? observed : sample.y;
    sample.computation.calculated = calculated;
    const std::vector<double> phase_sum = readNumbers(profile["phase_sum"]);
    sample.computation.phase_sum =
        phase_sum.size() == sample.x.size() ? phase_sum : calculated;
    sample.computation.residual = readNumbers(profile["residual"]);
    const std::vector<double> corrected = readNumbers(profile["corrected"]);
    if (corrected.size() == sample.x.size()) sample.computation.corrected = corrected;
    const std::vector<double> smoothed = readNumbers(profile["smoothed"]);
    if (smoothed.size() == sample.x.size()) sample.computation.smoothed = smoothed;
    const std::vector<double> fit = readNumbers(profile["fit"]);
    if (fit.size() == sample.x.size()) sample.computation.fit_curve = fit;
    // Оба остатка полной кривой: ΔI_raw и ΔI_smooth.
    const std::vector<double> residual_raw = readNumbers(profile["residual_raw"]);
    if (residual_raw.size() == sample.x.size()) {
        sample.computation.residual_raw = residual_raw;
        sample.computation.residual = residual_raw;
    }
    const std::vector<double> residual_smooth =
        readNumbers(profile["residual_smooth"]);
    if (residual_smooth.size() == sample.x.size()) {
        sample.computation.residual_smooth = residual_smooth;
    }
    sample.computation.curve_mode = sample.curve_mode;
    sample.computation.components = sample.components;
    sample.computation.quality = sample.quality;
    sample.computation.quality_smooth = sample.quality_smooth;
    sample.computation.smooth_settings = sample.smooth_settings;
    sample.computation.settings_revision = sample.settings_revision;
    sample.has_computation = true;
    return true;
}

bool Bridge::relinkMeasurement(const std::string& path, std::string& error) {
    if (project_root_.isNull()) {
        error = "проект не загружен: восстанавливать нечего";
        return false;
    }
    if (!projectFileExists(xrd::existingPath(path))) {
        error = "файл измерения не найден: " + path;
        return false;
    }
    std::string load_error;
    if (!loadProfile(path, load_error)) {
        error = "файл измерения не прочитан: " + load_error;
        return false;
    }
    const std::filesystem::path project_file = xrd::existingPath(project_path_);
    const std::filesystem::path project_dir =
        project_file.has_parent_path() ? project_file.parent_path()
                                       : std::filesystem::path(".");
    if (!applyProjectState(project_root_, project_dir, error)) return false;
    // Ссылка восстановлена — недостающих файлов больше нет.
    sample.missing_files.clear();
    return true;
}

bool Bridge::relinkCif(const std::string& phase_id, const std::string& path,
                       std::string& error) {
    if (!projectFileExists(xrd::existingPath(path))) {
        error = "файл структуры не найден: " + path;
        return false;
    }
    PhaseModel model;
    if (!loadCifReference(path, model, error)) return false;
    bool found = false;
    for (PhaseModel& active : sample.active) {
        if (active.phase.phase_id != phase_id) continue;
        active.phase.system = model.phase.system;
        active.phase.cell = model.phase.cell;
        active.phase.hkl = model.phase.hkl;
        active.phase.reference_intensities = model.phase.reference_intensities;
        active.phase.source = "cif:" + path;
        if (model.phase.has_rir) {
            active.phase.rir = model.phase.rir;
            active.phase.has_rir = true;
            active.phase.rir_source = model.phase.rir_source;
        }
        found = true;
    }
    if (!found) {
        error = "фаза не найдена в активном наборе: " + phase_id;
        return false;
    }
    std::vector<MissingFile> remaining;
    for (const MissingFile& missing : sample.missing_files) {
        if (missing.role == "cif" && missing.phase_id == phase_id) continue;
        remaining.push_back(missing);
    }
    sample.missing_files = remaining;
    markStale("восстановлена ссылка на структуру");
    return true;
}

// --- Текст метрик ------------------------------------------------------------

std::string metricsText(const xrd::Metrics& metrics, const xrd::OptimizerInfo& opt) {
    std::ostringstream out;
    // По умолчанию показываются Rp и RMSE: они определены всегда, потому что
    // считаются по тому же набору точек, что и остаток.
    out << "Rp = " << metrics.Rp << "\n"
        << "RMSE = " << metrics.RMSE << "\n"
        << "Rwp = " << metrics.Rwp << "\n"
        << "SSE = " << metrics.SSE << "\n";
    // Схема весов и значение целевой функции называются рядом с метриками:
    // при равных весах статистические величины недоступны, и именно значение
    // целевой функции показывает, насколько модель согласована с данными.
    out << "Схема весов: " << metrics.weights_scheme_label << "\n";
    out << "Значение целевой функции (" << metrics.objective_name << ") = "
        << metrics.weighted_SSE << "\n";
    if (!metrics.r_factor_scale.empty()) {
        out << "Шкала R-факторов: " << metrics.r_factor_scale << "\n";
    }
    if (metrics.has_chi2) {
        out << "χ² = " << metrics.chi2 << "\n";
    } else if (!metrics.chi2_reason.empty()) {
        // Причина уже содержит слово «Недоступно» — так она выглядит и в
        // отчёте, и в окне.
        out << "χ² — " << metrics.chi2_reason << "\n";
    }
    // χ²red — самостоятельная величина (нужны положительные степени свободы),
    // поэтому при N ≤ P она недоступна, даже когда χ² посчитана.
    const bool chi2_red_known = chi2RedAvailable(metrics);
    const std::string chi2_red_why = chi2RedReason(metrics);
    if (chi2_red_known) {
        out << "χ²red = " << metrics.chi2_red << "\n";
    } else if (metrics.has_chi2 || chi2_red_why != metrics.chi2_reason) {
        // Своя причина недоступности χ²red — показываем её; если χ²red
        // недоступна вместе с χ², причина уже показана строкой выше.
        out << "χ²red — "
            << (chi2_red_why.empty() ? std::string("Недоступно: причина не указана")
                                      : chi2_red_why)
            << "\n";
    }
    if (metrics.has_GOF) {
        out << "GOF = " << metrics.GOF << "\n";
    } else if (!metrics.GOF_reason.empty()) {
        out << "GOF — " << metrics.GOF_reason << "\n";
    }
    if (metrics.has_Rexp) {
        out << "Rexp = " << metrics.Rexp << "\n";
    } else if (!metrics.Rexp_reason.empty()) {
        out << "Rexp — " << metrics.Rexp_reason << "\n";
    }
    out << "Точек в расчёте: " << metrics.n_observations
        << ", независимых параметров: " << metrics.n_independent_parameters
        << ", степеней свободы: " << metrics.n_degrees_of_freedom << "\n";
    out << "\nОптимизатор: " << opt.status << " (" << opt.stop_reason << "), "
        << "итераций " << opt.n_iterations << ", вычислений " << opt.n_function_evals;
    if (!opt.message.empty()) out << "\n" << opt.message;
    return out.str();
}

// --- Экспорт отчёта -----------------------------------------------------------

bool exportReport(const Sample& sample, const std::string& json_path,
                  const std::string& csv_path, std::string& error) {
    if (!sample.loaded) {
        error = "нечего экспортировать: образец не загружен";
        return false;
    }
    xrd::Json root = xrd::Json::object();
    root.set("schema", xrd::Json::string("xrdtoolkit/2"));
    root.set("kind", xrd::Json::string("report"));
    root.set("program", xrd::Json::string("xrdtoolkit-qt"));
    root.set("sample_id", xrd::Json::string(sample.label));
    root.set("source", xrd::Json::string(sample.path));

    xrd::Json radiation_json = xrd::Json::object();
    const std::vector<xrd::SpectrumComponent> spectrum = sample.spectrum;
    xrd::Json components = xrd::Json::array();
    for (const xrd::SpectrumComponent& component : spectrum) {
        xrd::Json item = xrd::Json::object();
        item.set("wavelength_A", xrd::Json::number(component.wavelength_A));
        item.set("intensity_ratio", xrd::Json::number(component.intensity_ratio));
        item.set("role", xrd::Json::string(component.role));
        item.set("source", xrd::Json::string(component.source));
        components.push(item);
    }
    radiation_json.set("components", components);
    radiation_json.set("note", xrd::Json::string(sample.radiation.describe()));
    radiation_json.set("mode", xrd::Json::string(
        sample.radiation.mode == xrd::RadiationMode::FromHeader ? "from_header"
        : sample.radiation.mode == xrd::RadiationMode::Single    ? "single"
        : sample.radiation.mode == xrd::RadiationMode::CuKa1     ? "cu_ka1"
        : sample.radiation.mode == xrd::RadiationMode::CuDoublet ? "cu_doublet"
                                                               : "custom"));
    radiation_json.set("header_lambda_A", sample.radiation.has_header_lambda
                                             ? xrd::Json::number(sample.radiation.header_lambda_A)
                                             : xrd::Json::null());
    root.set("wavelength", radiation_json);

    xrd::Json background_json = xrd::Json::object();
    background_json.set("method", xrd::Json::string(
        sample.background_manual ? "manual" : sample.background_method));
    background_json.set("degree", xrd::Json::integer(sample.background_degree));
    background_json.set("source",
                        xrd::Json::string(sample.background_manual ? "manual"
                                                                 : "calculated"));
    background_json.set("subtracted", xrd::Json::boolean(sample.subtract_background));
    xrd::Json anchors = xrd::Json::array();
    for (const Anchor& anchor : sample.anchors) {
        xrd::Json item = xrd::Json::object();
        item.set("two_theta_deg", xrd::Json::number(anchor.two_theta_deg));
        item.set("intensity", xrd::Json::number(anchor.intensity));
        anchors.push(item);
    }
    background_json.set("anchors", anchors);
    root.set("background", background_json);

    // Профиль и разностная кривая: те же массивы, что пишет команда refine
    // CLI, — по ним проверяется совпадение окна и командной строки.
    root.set("profile", profileJsonBlock(sample));

    xrd::Json analysis_json = xrd::Json::object();
    analysis_json.set("weights_scheme", xrd::Json::string(sample.weights_scheme));
    analysis_json.set("has_sigma", xrd::Json::boolean(sample.has_sigma));
    if (!sample.has_sigma && !sample.sigma_reason.empty()) {
        analysis_json.set("sigma_reason", xrd::Json::string(sample.sigma_reason));
    }
    int masked = 0;
    for (const char flag : sample.mask) {
        if (!flag) ++masked;
    }
    analysis_json.set("masked_points", xrd::Json::integer(masked));
    analysis_json.set("refinement_stale", xrd::Json::boolean(sample.refinement_stale));
    analysis_json.set("candidates_stale", xrd::Json::boolean(sample.candidates_stale));
    xrd::Json stale = xrd::Json::array();
    for (const std::string& reason : sample.stale_reasons) {
        stale.push(xrd::Json::string(reason));
    }
    analysis_json.set("stale_reasons", stale);
    root.set("analysis", analysis_json);

    xrd::Json peaks_json = xrd::Json::array();
    for (const xrd::Peak& peak : sample.peaks) {
        xrd::Json item = xrd::Json::object();
        item.set("two_theta_deg", xrd::Json::number(peak.two_theta_deg));
        item.set("intensity", xrd::Json::number(peak.intensity));
        item.set("fwhm_deg", xrd::Json::number(peak.fwhm_deg));
        item.set("d_A", xrd::Json::number(peak.d_A));
        item.set("snr", xrd::Json::number(peak.snr_before));
        item.set("source", xrd::Json::string("detected"));
        peaks_json.push(item);
    }
    xrd::Json manual_json = xrd::Json::array();
    for (const ManualPeak& peak : sample.manual_peaks) {
        xrd::Json item = xrd::Json::object();
        item.set("two_theta_deg", xrd::Json::number(peak.two_theta_deg));
        item.set("intensity", xrd::Json::number(peak.intensity));
        item.set("fwhm_deg", xrd::Json::number(peak.fwhm_deg));
        item.set("source", xrd::Json::string("manual"));
        item.set("fwhm_source", xrd::Json::string("manual"));
        manual_json.push(item);
    }
    xrd::Json widths_json = xrd::Json::array();
    for (const PeakWidth& width : sample.peak_widths) {
        xrd::Json item = xrd::Json::object();
        item.set("two_theta_deg", xrd::Json::number(width.two_theta_deg));
        item.set("fwhm_deg", xrd::Json::number(width.fwhm_deg));
        item.set("source", xrd::Json::string("manual"));
        widths_json.push(item);
    }
    root.set("peaks", peaks_json);
    root.set("manual_peaks", manual_json);
    root.set("peak_widths", widths_json);

    if (sample.has_refinement) {
        const xrd::RefineResult& result = sample.refinement;
        xrd::Json refinement = xrd::Json::object();
        refinement.set("method", xrd::Json::string("le_bail"));
        refinement.set("weights_scheme", xrd::Json::string(sample.weights_scheme));
        refinement.set("n_observations",
                       xrd::Json::integer(result.n_observations));
        refinement.set("n_independent_parameters",
                       xrd::Json::integer(result.n_independent_parameters));
        xrd::Json metrics = xrd::Json::object();
        metrics.set("Rp", xrd::Json::number(result.metrics.Rp));
        metrics.set("Rwp", xrd::Json::number(result.metrics.Rwp));
        metrics.set("SSE", xrd::Json::number(result.metrics.SSE));
        metrics.set("RMSE", xrd::Json::number(result.metrics.RMSE));
        metrics.set("weighted_SSE", xrd::Json::number(result.metrics.weighted_SSE));
        metrics.set("Rexp", result.metrics.has_Rexp
                                ? xrd::Json::number(result.metrics.Rexp)
                                : xrd::Json::null());
        metrics.set("GOF", result.metrics.has_GOF
                               ? xrd::Json::number(result.metrics.GOF)
                               : xrd::Json::null());
        metrics.set("chi2", result.metrics.has_chi2
                                ? xrd::Json::number(result.metrics.chi2)
                                : xrd::Json::null());
        metrics.set("chi2_red", chi2RedAvailable(result.metrics)
                                    ? xrd::Json::number(result.metrics.chi2_red)
                                    : xrd::Json::null());
        metrics.set("n_observations", xrd::Json::integer(result.metrics.n_observations));
        metrics.set("n_independent_parameters",
                    xrd::Json::integer(result.metrics.n_independent_parameters));
        metrics.set("n_degrees_of_freedom",
                    xrd::Json::integer(result.metrics.n_degrees_of_freedom));
        metrics.set("weights_scheme", xrd::Json::string(result.metrics.weights_scheme));
        metrics.set("weights_scheme_label",
                    xrd::Json::string(result.metrics.weights_scheme_label));
        metrics.set("r_factor_scale", xrd::Json::string(result.metrics.r_factor_scale));
        metrics.set("weights_match_sigma",
                    xrd::Json::boolean(result.metrics.weights_match_sigma));
        refinement.set("metrics", metrics);
        // Причины недоступности — с теми же ключами, что и в отчёте команды
        // refine CLI, и по тем же правилам: значение есть в отчёте, если
        // причина не заполнена.
        xrd::Json reasons = xrd::Json::object();
        if (!result.metrics.has_Rexp && !result.metrics.Rexp_reason.empty()) {
            reasons.set("Rexp", xrd::Json::string(result.metrics.Rexp_reason));
        }
        if (!result.metrics.has_GOF && !result.metrics.GOF_reason.empty()) {
            reasons.set("GOF", xrd::Json::string(result.metrics.GOF_reason));
        }
        if (!result.metrics.has_chi2 && !result.metrics.chi2_reason.empty()) {
            reasons.set("chi2", xrd::Json::string(result.metrics.chi2_reason));
        }
        if (!chi2RedAvailable(result.metrics)) {
            const std::string chi2_red_why = chi2RedReason(result.metrics);
            if (!chi2_red_why.empty()) {
                reasons.set("chi2_red", xrd::Json::string(chi2_red_why));
            }
        }
        if (!result.metrics.Rp_reason.empty()) {
            reasons.set("Rp", xrd::Json::string(result.metrics.Rp_reason));
        }
        if (!result.metrics.Rwp_reason.empty()) {
            reasons.set("Rwp", xrd::Json::string(result.metrics.Rwp_reason));
        }
        refinement.set("metrics_reasons", reasons);
        // Значение целевой функции уточнения: при равных весах именно оно
        // показывает согласие модели с данными, потому что статистические
        // величины недоступны.
        xrd::Json objective = xrd::Json::object();
        objective.set("name", xrd::Json::string(result.metrics.objective_name));
        objective.set("value", xrd::Json::number(result.metrics.weighted_SSE));
        objective.set("weights_scheme", xrd::Json::string(result.metrics.weights_scheme));
        objective.set("note", xrd::Json::string(result.weights_scheme_note));
        refinement.set("objective", objective);
        // Набор точек, по которому считались остаток и все метрики.
        xrd::Json point_set = xrd::Json::object();
        point_set.set("n_total", xrd::Json::integer(static_cast<long long>(sample.x.size())));
        point_set.set("n_selected", xrd::Json::integer(result.metrics.n_observations));
        point_set.set("masked_points", xrd::Json::integer(masked));
        point_set.set("note", xrd::Json::string(result.point_set_note));
        refinement.set("point_set", point_set);
        // На каком профиле велось уточнение и входит ли фон в Icalc.
        xrd::Json input_json = xrd::Json::object();
        input_json.set("kind", xrd::Json::string(
            sample.subtract_background ? "background_subtracted" : "raw"));
        input_json.set("column", xrd::Json::string(
            sample.subtract_background ? "intensity_corrected" : "intensity"));
        input_json.set("background_in_calculated",
                       xrd::Json::boolean(result.background_in_calculated));
        input_json.set("background_method", xrd::Json::string(
            sample.background_manual ? "manual" : sample.background_method));
        input_json.set("background_degree", xrd::Json::integer(sample.background_degree));
        input_json.set("note", xrd::Json::string(result.background_note));
        refinement.set("input", input_json);
        // Оговорки об интерпретации неопределённостей.
        xrd::Json uncertainty = xrd::Json::object();
        uncertainty.set("has_sigma", xrd::Json::boolean(sample.has_sigma));
        uncertainty.set("sigma_reason",
                        sample.has_sigma
                            ? xrd::Json::null()
                            : xrd::Json::string(sample.sigma_reason.empty()
                                                    ? "файл не содержит σ"
                                                    : sample.sigma_reason));
        uncertainty.set("note", xrd::Json::string(
            sample.has_sigma
                ? "неопределённости взяты из столбца σ; веса уточнения 1/σᵢ², "
                  "статистические величины χ², χ²red, Rexp и GOF согласованы "
                  "между собой (GOF² = χ²red)"
                : "файл не содержит σ: подтверждённой модели неопределённостей "
                  "нет, применены равные веса (wᵢ = 1), а статистические "
                  "величины χ², χ²red, Rexp и GOF недоступны; пуассоновская "
                  "модель счётчиков требует явного выбора пользователя и "
                  "исходных целых счётов (сглаживание, нормировка и вычитание "
                  "оценённого фона её разрушают)"));
        refinement.set("uncertainty", uncertainty);
        xrd::Json optimizer = xrd::Json::object();
        optimizer.set("status", xrd::Json::string(result.optimizer.status));
        optimizer.set("stop_reason", xrd::Json::string(result.optimizer.stop_reason));
        optimizer.set("message", xrd::Json::string(result.optimizer.message));
        optimizer.set("n_iterations", xrd::Json::integer(result.optimizer.n_iterations));
        refinement.set("optimizer", optimizer);

        // Площади отражений по фазам — вклад в профиль.
        std::map<std::string, double> phase_area;
        double total_area = 0.0;
        for (const xrd::Reflection& reflection : result.reflections) {
            if (!(reflection.intensity > 0.0)) continue;
            phase_area[reflection.phase_id] += reflection.intensity;
            total_area += reflection.intensity;
        }

        xrd::Json phases = xrd::Json::array();
        for (const PhaseModel& model : sample.active) {
            xrd::Json item = xrd::Json::object();
            item.set("phase_id", xrd::Json::string(model.phase.phase_id));
            item.set("name", xrd::Json::string(model.phase.name));
            item.set("rir", model.phase.has_rir
                               ? xrd::Json::number(model.phase.rir)
                               : xrd::Json::null());
            item.set("rir_source", model.phase.rir_source.empty()
                                       ? xrd::Json::null()
                                       : xrd::Json::string(model.phase.rir_source));
            // Ячейка фазы (по уточнению, если оно было).
            xrd::Cell cell = model.phase.cell;
            const xrd::PhaseFit* fit = nullptr;
            for (const xrd::PhaseFit& item_fit : result.phases) {
                if (item_fit.phase_id == model.phase.phase_id) {
                    cell = item_fit.cell;
                    fit = &item_fit;
                    break;
                }
            }
            xrd::Json cell_json = xrd::Json::object();
            cell_json.set("a", xrd::Json::number(cell.a));
            cell_json.set("b", xrd::Json::number(cell.b));
            cell_json.set("c", xrd::Json::number(cell.c));
            cell_json.set("alpha", xrd::Json::number(cell.alpha));
            cell_json.set("beta", xrd::Json::number(cell.beta));
            cell_json.set("gamma", xrd::Json::number(cell.gamma));
            cell_json.set("system", xrd::Json::string(
                xrd::crystalSystemName(model.phase.system)));
            cell_json.set("volume_A3", xrd::Json::number(
                xrd::cellVolume(model.phase.system, cell)));
            if (fit != nullptr) {
                // Статус ячейки, число отражений и число уточнённых
                // параметров — разные величины, показаны отдельно.
                cell_json.set("status", xrd::Json::string(fit->cell_status));
                cell_json.set("n_reflections", xrd::Json::integer(fit->n_reflections));
                cell_json.set("n_refined_parameters",
                              xrd::Json::integer(fit->n_refined_parameters));
                cell_json.set("parameters", cellParameterDetailsJson(fit->cell_parameters));
            }
            item.set("cell", cell_json);

            const xrd::PhaseQuantity* quantity = nullptr;
            for (std::size_t k = 0; k < sample.quantification.phases.size(); ++k) {
                if (sample.quantification.phases[k].phase_id == model.phase.phase_id) {
                    quantity = &sample.quantification.phases[k];
                }
            }
            if (quantity != nullptr && quantity->has_w) {
                item.set("w_percent", xrd::Json::number(quantity->w_percent));
                item.set("quant_method", xrd::Json::string(sample.quantification.mode));
                item.set("quant_status", xrd::Json::string(quantity->status));
                item.set("quant_reason", xrd::Json::null());
                item.set("scale", xrd::Json::number(quantity->scale));
            } else {
                item.set("w_percent", xrd::Json::null());
                item.set("quant_method", xrd::Json::string(sample.quantification.mode));
                item.set("quant_status", xrd::Json::string(
                    quantity != nullptr ? quantity->status : "unavailable"));
                item.set("quant_reason", xrd::Json::string(
                    quantity != nullptr && !quantity->reason.empty()
                        ? quantity->reason
                        : "количественный анализ не выполнен"));
                item.set("scale", xrd::Json::null());
            }
            const auto area = phase_area.find(model.phase.phase_id);
            if (area != phase_area.end() && total_area > 0.0) {
                item.set("contribution_percent",
                         xrd::Json::number(100.0 * area->second / total_area));
            } else {
                item.set("contribution_percent", xrd::Json::null());
            }
            phases.push(item);
        }
        refinement.set("phases", phases);
        root.set("refinement", refinement);

        // Блок количественного анализа (формат как в команде refine CLI).
        xrd::Json quant_json = xrd::Json::object();
        quant_json.set("mode", xrd::Json::string(sample.quantification.mode));
        quant_json.set("measure", xrd::Json::string(sample.quantification.measure));
        quant_json.set("scale_fit", xrd::Json::string(sample.quantification.scale_fit));
        quant_json.set("denominator", xrd::Json::number(sample.quantification.denominator));
        quant_json.set("denominator_definition",
                       xrd::Json::string(sample.quantification.denominator_definition));
        quant_json.set("basis", xrd::Json::string(sample.quantification.basis));
        quant_json.set("rir_basis", xrd::Json::string(sample.quantification.rir_basis));
        quant_json.set("complete", xrd::Json::boolean(sample.quantification.complete));
        xrd::Json quant_sources = xrd::Json::array();
        for (std::size_t i = 0; i < sample.quantification.rir_sources.size(); ++i) {
            quant_sources.push(xrd::Json::string(sample.quantification.rir_sources[i]));
        }
        quant_json.set("rir_sources", quant_sources);
        xrd::Json quant_notes = xrd::Json::array();
        for (std::size_t i = 0; i < sample.quantification.notes.size(); ++i) {
            quant_notes.push(xrd::Json::string(sample.quantification.notes[i]));
        }
        quant_json.set("notes", quant_notes);
        root.set("quantification", quant_json);
    }

    xrd::Json candidates = xrd::Json::array();
    for (std::size_t i = 0; i < sample.candidates.size(); ++i) {
        const xrd::CandidateEvaluation& evaluation = sample.candidates[i];
        xrd::Json item = xrd::Json::object();
        item.set("phase_id", xrd::Json::string(evaluation.phase_id));
        item.set("decision", xrd::Json::string(evaluation.decision));
        item.set("decision_reason", xrd::Json::string(evaluation.decision_reason));
        item.set("status", xrd::Json::string(evaluation.status));
        xrd::Json trial = xrd::Json::object();
        trial.set("rwp_before", xrd::Json::number(evaluation.rwp_before));
        trial.set("rwp_after", xrd::Json::number(evaluation.rwp_after));
        trial.set("delta_rwp_percent_points",
                  xrd::Json::number(evaluation.delta_rwp_percent_points));
        trial.set("n_newly_explained",
                  xrd::Json::integer(evaluation.n_newly_explained));
        trial.set("n_matched", xrd::Json::integer(evaluation.n_matched));
        trial.set("n_matched_reflections",
                  xrd::Json::integer(evaluation.n_matched_reflections));
        trial.set("n_matched_peaks", xrd::Json::integer(evaluation.n_matched_peaks));
        trial.set("n_exclusive", xrd::Json::integer(evaluation.n_exclusive));
        item.set("trial", trial);
        if (i < sample.diagnostics.size()) {
            const PhaseDiagnostics& diag = sample.diagnostics[i];
            xrd::Json diagnostics = xrd::Json::object();
            diagnostics.set("n_unmatched_ref",
                            xrd::Json::integer(diag.n_unmatched_ref));
            diagnostics.set("n_unmatched_obs",
                            xrd::Json::integer(diag.n_unmatched_obs));
            xrd::Json matched = xrd::Json::array();
            for (const std::string& label : diag.matched_lines) {
                matched.push(xrd::Json::string(label));
            }
            diagnostics.set("diagnostic_lines", matched);
            xrd::Json unmatched_ref = xrd::Json::array();
            for (const double two_theta : diag.unmatched_ref_two_theta) {
                unmatched_ref.push(xrd::Json::number(two_theta));
            }
            diagnostics.set("unmatched_reference_lines", unmatched_ref);
            xrd::Json unmatched_obs = xrd::Json::array();
            for (const double two_theta : diag.unmatched_obs_two_theta) {
                unmatched_obs.push(xrd::Json::number(two_theta));
            }
            diagnostics.set("unexplained_peaks", unmatched_obs);
            if (diag.quantifiable >= 0.0) {
                diagnostics.set("quantifiable_fraction",
                                xrd::Json::number(diag.quantifiable));
            } else {
                diagnostics.set("quantifiable_fraction", xrd::Json::null());
            }
            item.set("diagnostics", diagnostics);
        }
        candidates.push(item);
    }
    root.set("candidates", candidates);

    // Наблюдаемые группы: тот же объект, что показывает окно и что лежит в
    // проекте. Блок аддитивный — старые отчёты читаются без изменений.
    root.set("groups", groupsJson(sample.groups));

    std::ofstream json_stream{xrd::pathFromUtf8(json_path)};
    if (!json_stream) {
        error = "не удалось записать отчёт: " + json_path;
        return false;
    }
    json_stream << root.dump(2);

    std::ofstream csv_stream{xrd::pathFromUtf8(csv_path)};
    if (!csv_stream) {
        error = "не удалось записать сводку: " + csv_path;
        return false;
    }
    csv_stream << "key,value\n";
    csv_stream << "sample," << sample.label << "\n";
    csv_stream << "radiation," << sample.radiation.describe() << "\n";
    csv_stream << "background_method,"
               << (sample.background_manual ? "manual" : sample.background_method)
               << "\n";
    csv_stream << "background_subtracted," << (sample.subtract_background ? 1 : 0)
               << "\n";
    csv_stream << "weights_scheme," << sample.weights_scheme << "\n";
    csv_stream << "refinement_stale," << (sample.refinement_stale ? 1 : 0) << "\n";
    if (sample.has_refinement) {
        csv_stream << "refinement,Rp," << sample.refinement.metrics.Rp << "\n";
        csv_stream << "refinement,Rwp," << sample.refinement.metrics.Rwp << "\n";
        csv_stream << "refinement,RMSE," << sample.refinement.metrics.RMSE << "\n";
        csv_stream << "refinement,chi2," << (sample.refinement.metrics.has_chi2
                                                ? std::to_string(sample.refinement.metrics.chi2)
                                                : std::string("null"))
                   << "\n";
        csv_stream << "refinement,chi2_red,"
                   << (chi2RedAvailable(sample.refinement.metrics)
                           ? std::to_string(sample.refinement.metrics.chi2_red)
                           : std::string("null"))
                   << "\n";
        csv_stream << "refinement,GOF," << (sample.refinement.metrics.has_GOF
                                               ? std::to_string(sample.refinement.metrics.GOF)
                                               : std::string("null"))
                   << "\n";
    }
    if (sample.has_quantification) {
        csv_stream << "quantification,method," << sample.quantification.mode << "\n";
        csv_stream << "quantification,basis," << sample.quantification.basis << "\n";
        csv_stream << "quantification,rir_basis," << sample.quantification.rir_basis
                   << "\n";
        csv_stream << "quantification,denominator,"
                   << sample.quantification.denominator << "\n";
        for (const xrd::PhaseQuantity& quantity : sample.quantification.phases) {
            csv_stream << "phase," << quantity.phase_id << ",w_percent,";
            if (quantity.has_w) {
                csv_stream << quantity.w_percent;
            } else {
                csv_stream << "null";
            }
            csv_stream << "\n";
            if (!quantity.has_w && !quantity.reason.empty()) {
                csv_stream << "phase," << quantity.phase_id << ",quant_reason,"
                           << quantity.reason << "\n";
            }
            csv_stream << "phase," << quantity.phase_id << ",rir,";
            if (quantity.has_rir) {
                csv_stream << quantity.rir;
            } else {
                csv_stream << "null";
            }
            csv_stream << "\n";
            csv_stream << "phase," << quantity.phase_id << ",rir_source,"
                       << (quantity.rir_source.empty() ? std::string("null")
                                                      : quantity.rir_source)
                       << "\n";
        }
    }
    for (const xrd::CandidateEvaluation& evaluation : sample.candidates) {
        csv_stream << "candidate," << evaluation.phase_id << ","
                   << evaluation.decision << " (ΔRwp "
                   << evaluation.delta_rwp_percent_points << " п.п.)\n";
        csv_stream << "candidate," << evaluation.phase_id << ",rwp_before,"
                   << evaluation.rwp_before << "\n";
        csv_stream << "candidate," << evaluation.phase_id << ",rwp_after,"
                   << evaluation.rwp_after << "\n";
        csv_stream << "candidate," << evaluation.phase_id << ",n_newly_explained,"
                   << evaluation.n_newly_explained << "\n";
        csv_stream << "candidate," << evaluation.phase_id << ",n_matched,"
                   << evaluation.n_matched << "\n";
        csv_stream << "candidate," << evaluation.phase_id << ",n_matched_reflections,"
                   << evaluation.n_matched_reflections << "\n";
        csv_stream << "candidate," << evaluation.phase_id << ",n_matched_peaks,"
                   << evaluation.n_matched_peaks << "\n";
        csv_stream << "candidate," << evaluation.phase_id << ",n_exclusive,"
                   << evaluation.n_exclusive << "\n";
    }

    // Профиль и разностная кривая — своей таблицей в том же файле: сначала
    // идёт сводка «key,value», затем строки с точками (те же значения, что
    // в секции profile JSON и в отчёте команды refine).
    csv_stream << "\n# profile: two_theta_deg,observed,calculated,residual\n";
    csv_stream << "two_theta_deg,observed,calculated,residual\n";
    for (std::size_t i = 0; i < sample.x.size(); ++i) {
        const double observed = i < sample.raw.size() ? sample.raw[i] : 0.0;
        std::string calculated = "null";
        std::string residual = "null";
        if (sample.has_refinement && i < sample.refinement.calculated.size()) {
            calculated = std::to_string(sample.refinement.calculated[i]);
        }
        if (sample.has_refinement && i < sample.refinement.residual.size()) {
            residual = std::to_string(sample.refinement.residual[i]);
        }
        csv_stream << sample.x[i] << "," << observed << "," << calculated << ","
                   << residual << "\n";
    }
    return true;
}

}  // namespace xrdqt
