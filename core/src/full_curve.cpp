/**
 * @file full_curve.cpp
 * @brief Полная кривая: фон → I_corr → I_smooth → пики → I_fit и качество.
 *
 * Здесь живут три независимые части, из которых собирается полная
 * обработка дифрактограммы:
 *
 *   1) сегментация сигнала и сглаживание ПО СЕГМЕНТАМ — фильтр не
 *      переносит интенсивность через разрыв измерения и через точки вне
 *      маски;
 *   2) совместная подгонка эмпирических компонент (псевдо-Войги) по всему
 *      выбранному диапазону: перекрывающиеся компоненты уточняются
 *      одновременно, а не по очереди;
 *   3) оценка качества по двум остаткам (ΔI_raw и ΔI_smooth) с локальным
 *      RMSE в скользящем окне и выделением интервалов с наибольшим
 *      остатком.
 *
 * Научные формулы профиля берутся из движка (xrd::pseudoVoigt), метрики —
 * из общего модуля метрик (xrd/metrics.hpp): второй копии расчёта здесь
 * не появляется.
 */

#include "xrd/full_curve.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include "xrd/denoise.hpp"
#include "xrd/engine.hpp"
#include "xrd/linalg.hpp"

namespace xrd {
namespace {

/// Медиана вектора (копия сортируется).
double medianOf(std::vector<double> values) {
    if (values.empty()) return 0.0;
    std::sort(values.begin(), values.end());
    const std::size_t n = values.size();
    if (n % 2 == 1) return values[n / 2];
    return 0.5 * (values[n / 2 - 1] + values[n / 2]);
}

/// Медианный шаг угловой сетки, ° 2θ.
double medianStep(const std::vector<double>& x) {
    if (x.size() < 2) return 0.0;
    std::vector<double> deltas;
    deltas.reserve(x.size() - 1);
    for (std::size_t i = 1; i < x.size(); ++i) {
        const double delta = x[i] - x[i - 1];
        if (delta > 0.0) deltas.push_back(delta);
    }
    return medianOf(deltas);
}

/// Наибольшее нечётное число точек, не превышающее limit (но не меньше 3).
int largestOddAtMost(std::size_t limit) {
    if (limit < 3) return 0;
    std::size_t value = limit;
    if (value % 2 == 0) --value;
    return static_cast<int>(value);
}

/// Компонента разложения во время подгонки.
struct FitComponent {
    double center = 0.0;
    double area = 0.0;
    double fwhm = 0.1;
};

/// Значение модели в одной точке: сумма вкладов компонент над фоном.
///
/// Вклад компоненты за пределами 30 FWHM не учитывается: хвост псевдо-Войга
/// на таком расстоянии не превышает 0,1 % высоты пика, а отбрасывание
/// позволяет считать модель по каждой точке только для близких компонент.
double modelValue(double two_theta, const std::vector<FitComponent>& components,
                  double mixing) {
    double sum = 0.0;
    for (const FitComponent& component : components) {
        const double distance = std::fabs(two_theta - component.center);
        if (distance > 30.0 * component.fwhm) continue;
        sum += component.area *
               xrd::pseudoVoigt(two_theta, component.center, component.fwhm, mixing);
    }
    return sum;
}

/// Разбор вектора параметров в компоненты и общую долю гауссовой части.
///
/// Раскладка параметров: для каждой компоненты подряд идут центр, площадь
/// и ширина; последним (если он есть) идёт общая доля гауссовой части.
void unpackParameters(const std::vector<double>& parameters,
                      std::vector<FitComponent>& components, double& mixing,
                      bool has_mixing) {
    components.clear();
    const std::size_t count = (parameters.size() - (has_mixing ? 1 : 0)) / 3;
    components.reserve(count);
    for (std::size_t k = 0; k < count; ++k) {
        FitComponent component;
        component.center = parameters[3 * k];
        component.area = parameters[3 * k + 1];
        component.fwhm = parameters[3 * k + 2];
        components.push_back(component);
    }
    mixing = has_mixing ? parameters.back() : 0.5;
}

/// Границы параметров компоненты.
struct ParameterBounds {
    double center_min = 0.0;
    double center_max = 0.0;
    double area_min = 0.0;
    double area_max = 0.0;
    double fwhm_min = 0.01;
    double fwhm_max = 1.0;
};

/// Ограничивает параметры допустимыми границами.
void applyBounds(std::vector<double>& parameters, const ParameterBounds& bounds,
                 bool has_mixing) {
    const std::size_t count = (parameters.size() - (has_mixing ? 1 : 0)) / 3;
    for (std::size_t k = 0; k < count; ++k) {
        parameters[3 * k] = std::min(std::max(parameters[3 * k], bounds.center_min),
                                     bounds.center_max);
        parameters[3 * k + 1] = std::min(std::max(parameters[3 * k + 1], bounds.area_min),
                                        bounds.area_max);
        parameters[3 * k + 2] = std::min(std::max(parameters[3 * k + 2], bounds.fwhm_min),
                                         bounds.fwhm_max);
    }
    if (has_mixing) {
        parameters.back() = std::min(std::max(parameters.back(), 0.0), 1.0);
    }
}

}  // namespace

// --- Сегментация и сглаживание ----------------------------------------------

std::vector<CurveSegment> signalSegments(const std::vector<double>& x,
                                          const std::vector<char>& mask,
                                          double max_gap_factor) {
    std::vector<CurveSegment> segments;
    const std::size_t n = x.size();
    if (n == 0) return segments;
    const double step = medianStep(x);
    const double limit = (step > 0.0) ? max_gap_factor * step : 0.0;
    const auto included = [&](std::size_t index) {
        return mask.empty() || index >= mask.size() || mask[index] != 0;
    };
    std::size_t begin = n;  // начало текущего сегмента
    for (std::size_t i = 0; i < n; ++i) {
        if (!included(i)) {
            // Точка вне маски сигнал не разрывает по значению, но из
            // обработки исключается: сегмент на этом заканчивается.
            if (begin < i) segments.push_back(CurveSegment{begin, i});
            begin = i + 1;
            continue;
        }
        if (begin >= i) {
            begin = i;  // начало сегмента
            continue;
        }
        // Разрыв измерения: угловой шаг больше ожидаемого.
        if (limit > 0.0 && (x[i] - x[i - 1]) > limit) {
            segments.push_back(CurveSegment{begin, i});
            begin = i;
        }
    }
    if (begin < n) segments.push_back(CurveSegment{begin, n});
    return segments;
}

int effectiveSmoothWindow(const SmoothSettings& settings, std::size_t segment_length) {
    int window = settings.window_points;
    if (window < 3) window = 3;
    if (window % 2 == 0) ++window;
    const int limit = largestOddAtMost(segment_length);
    if (limit > 0 && window > limit) window = limit;
    return window;
}

std::vector<double> smoothSegmented(const std::vector<double>& signal,
                                     const std::vector<double>& x,
                                     const std::vector<CurveSegment>& segments,
                                     const SmoothSettings& settings) {
    // Выключенное сглаживание — это отсутствие фильтра: сигнал
    // возвращается без изменений (никакой скрытой фильтрации).
    if (!settings.enabled) return signal;
    std::vector<double> out = signal;
    if (signal.empty()) return out;
    for (const CurveSegment& segment : segments) {
        const std::size_t begin = segment.begin;
        const std::size_t end = std::min(segment.end, signal.size());
        if (end <= begin + 1) continue;
        const std::vector<double> part(signal.begin() + static_cast<long>(begin),
                                       signal.begin() + static_cast<long>(end));
        const int window = effectiveSmoothWindow(settings, part.size());
        if (window < 3) continue;
        const int order = std::min(std::max(settings.poly_order, 0), window - 1);
        const std::vector<double> filtered = xrd::savitzkyGolay(part, window, order);
        for (std::size_t i = begin; i < end; ++i) {
            out[i] = filtered[i - begin];
        }
    }
    (void)x;
    return out;
}

// --- Совместная подгонка компонент -------------------------------------------

CurveFit fitEmpiricalCurve(const std::vector<double>& x,
                            const std::vector<double>& observed,
                            const std::vector<char>& mask,
                            const std::vector<Peak>& initial,
                            const std::vector<double>& weights,
                            const CurveFitOptions& options,
                            std::string& error) {
    error.clear();
    CurveFit result;
    result.mode = "empirical";
    if (x.size() != observed.size()) {
        error = "число углов не совпадает с числом наблюдений";
        return result;
    }
    // Набор точек расчёта: точки маски с конечными значениями.
    std::vector<std::size_t> indices;
    indices.reserve(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (!mask.empty() && i < mask.size() && mask[i] == 0) continue;
        if (!std::isfinite(observed[i])) continue;
        indices.push_back(i);
    }
    if (indices.size() < 5) {
        error = "для подгонки нужно не меньше пяти точек анализа";
        return result;
    }

    // Начальные оценки компонент: положение, ширина и высота найденных пиков.
    std::vector<double> parameters;
    std::vector<CurveComponent> seeds;
    const double x_min = x[indices.front()];
    const double x_max = x[indices.back()];
    double signal_max = 0.0;
    for (const std::size_t i : indices) {
        signal_max = std::max(signal_max, observed[i]);
    }
    for (const Peak& peak : initial) {
        if (!(peak.two_theta_deg >= x_min && peak.two_theta_deg <= x_max)) continue;
        // Пик на уровне шума компонентой не является: без порога по
        // отношению сигнал/шум разложение превращало бы шум в пики.
        if (peak.snr_before > 0.0 && peak.snr_before < options.min_snr) continue;
        double fwhm = peak.fwhm_deg;
        if (!(fwhm > 0.0)) fwhm = options.fwhm_min * 5.0;
        fwhm = std::min(std::max(fwhm, options.fwhm_min), options.fwhm_max);
        const double height = peak.intensity;
        const double peak_value = xrd::pseudoVoigt(peak.two_theta_deg,
                                                    peak.two_theta_deg, fwhm,
                                                    options.mixing);
        double area = (peak_value > 1e-12) ? height / peak_value : height * fwhm;
        if (!(area > 0.0)) continue;
        parameters.push_back(peak.two_theta_deg);
        parameters.push_back(area);
        parameters.push_back(fwhm);
        CurveComponent seed;
        seed.two_theta_deg = peak.two_theta_deg;
        seed.height = height;
        seed.fwhm_deg = fwhm;
        seed.area = area;
        seed.parameter_source = "detected";
        seeds.push_back(seed);
    }
    if (parameters.empty()) {
        result.note = "пики не найдены: разложение не выполнялось, I_fit = 0";
        result.warning = "на сигнале не найдено ни одного пика";
        result.fit.assign(x.size(), 0.0);
        return result;
    }

    const bool has_mixing = options.refine_mixing;
    if (has_mixing) parameters.push_back(options.mixing);

    ParameterBounds bounds;
    bounds.center_min = x_min;
    bounds.center_max = x_max;
    bounds.fwhm_min = options.fwhm_min;
    bounds.fwhm_max = options.fwhm_max;
    bounds.area_max = std::max(1.0, signal_max) * std::max(1.0, x_max - x_min) * 1e3;
    applyBounds(parameters, bounds, has_mixing);

    // Взвешенная целевая функция: Σ wᵢ·ΔIᵢ² (равные веса — wᵢ = 1).
    std::vector<double> point_weights(indices.size(), 1.0);
    for (std::size_t k = 0; k < indices.size(); ++k) {
        if (!weights.empty() && indices[k] < weights.size() &&
            std::isfinite(weights[indices[k]]) && weights[indices[k]] > 0.0) {
            point_weights[k] = weights[indices[k]];
        }
    }

    const std::size_t m = indices.size();
    const std::size_t p = parameters.size();

    // Значения модели и остаток для текущего набора параметров.
    const auto evaluate = [&](const std::vector<double>& values,
                              std::vector<double>& model,
                              std::vector<double>& residual) {
        std::vector<FitComponent> components;
        double mixing = options.mixing;
        unpackParameters(values, components, mixing, has_mixing);
        model.assign(m, 0.0);
        residual.assign(m, 0.0);
        double objective = 0.0;
        for (std::size_t k = 0; k < m; ++k) {
            const std::size_t i = indices[k];
            model[k] = modelValue(x[i], components, mixing);
            const double difference = observed[i] - model[k];
            residual[k] = std::sqrt(point_weights[k]) * difference;
            objective += residual[k] * residual[k];
        }
        return objective;
    };

    std::vector<double> model;
    std::vector<double> residual;
    double objective = evaluate(parameters, model, residual);

    // Метод Левенберга–Марквардта с численным якобианом.
    double damping = 1e-3;
    int iteration = 0;
    std::vector<double> normal;
    std::vector<double> gradient;
    std::vector<double> jacobian;
    std::vector<double> trial_parameters;
    for (; iteration < options.max_iterations; ++iteration) {
        // Якобиан: J[k][j] = ∂(√w·(y − модель))/∂pⱼ.
        jacobian.assign(m * p, 0.0);
        for (std::size_t j = 0; j < p; ++j) {
            const double base = parameters[j];
            double step = 1e-6 * std::fabs(base);
            if (step < 1e-8) step = 1e-8;
            trial_parameters = parameters;
            trial_parameters[j] = base + step;
            std::vector<FitComponent> components;
            double mixing = options.mixing;
            unpackParameters(trial_parameters, components, mixing, has_mixing);
            for (std::size_t k = 0; k < m; ++k) {
                const std::size_t i = indices[k];
                const double perturbed = modelValue(x[i], components, mixing);
                jacobian[k * p + j] =
                    -std::sqrt(point_weights[k]) * (perturbed - model[k]) / step;
            }
        }
        // Нормальные уравнения: (JᵀJ + λ·diag(JᵀJ))·δ = −Jᵀr.
        normal.assign(p * p, 0.0);
        gradient.assign(p, 0.0);
        for (std::size_t j = 0; j < p; ++j) {
            double sum = 0.0;
            for (std::size_t k = 0; k < m; ++k) {
                sum += jacobian[k * p + j] * residual[k];
            }
            gradient[j] = -sum;
            for (std::size_t l = j; l < p; ++l) {
                double value = 0.0;
                for (std::size_t k = 0; k < m; ++k) {
                    value += jacobian[k * p + j] * jacobian[k * p + l];
                }
                normal[j * p + l] = value;
                normal[l * p + j] = value;
            }
        }
        bool accepted = false;
        for (int attempt = 0; attempt < 12 && !accepted; ++attempt) {
            std::vector<double> damped = normal;
            for (std::size_t j = 0; j < p; ++j) {
                const double diagonal = normal[j * p + j];
                damped[j * p + j] = diagonal + damping * (diagonal > 0.0 ? diagonal : 1.0) +
                                     1e-12;
            }
            std::vector<double> step_solution;
            if (!xrd::solveLinearSystem(damped, gradient, step_solution)) {
                damping *= 10.0;
                continue;
            }
            trial_parameters = parameters;
            for (std::size_t j = 0; j < p; ++j) trial_parameters[j] += step_solution[j];
            applyBounds(trial_parameters, bounds, has_mixing);
            std::vector<double> trial_model;
            std::vector<double> trial_residual;
            const double trial_objective =
                evaluate(trial_parameters, trial_model, trial_residual);
            if (trial_objective < objective) {
                const double improvement = objective - trial_objective;
                parameters = trial_parameters;
                model = trial_model;
                residual = trial_residual;
                objective = trial_objective;
                damping = std::max(damping * 0.1, 1e-12);
                accepted = true;
                if (improvement <= 1e-12 * (1.0 + objective)) {
                    iteration++;
                    break;
                }
            } else {
                damping *= 10.0;
            }
        }
        if (!accepted) {
            iteration++;
            break;
        }
    }
    result.n_iterations = iteration;
    result.objective = objective;
    result.rmse = std::sqrt(objective / static_cast<double>(m));

    // Итоговая модель на полной сетке.
    std::vector<FitComponent> components;
    double mixing = options.mixing;
    unpackParameters(parameters, components, mixing, has_mixing);
    result.fit.assign(x.size(), 0.0);
    for (std::size_t i = 0; i < x.size(); ++i) {
        result.fit[i] = modelValue(x[i], components, mixing);
    }

    // Параметры компонент и их неопределённость.
    //
    // Неопределённость берётся из ковариационной матрицы (JᵀJ)⁻¹: если
    // несколько разложений дают практически одинаковую суммарную кривую,
    // матрица вырождена (или центр определён хуже четверти ширины), и
    // индивидуальные параметры помечаются как неоднозначные.
    std::vector<double> jacobian_final;
    std::vector<double> normal_final;
    if (p <= 200) {
        jacobian_final.assign(m * p, 0.0);
        for (std::size_t j = 0; j < p; ++j) {
            const double base = parameters[j];
            double step = 1e-6 * std::fabs(base);
            if (step < 1e-8) step = 1e-8;
            trial_parameters = parameters;
            trial_parameters[j] = base + step;
            std::vector<FitComponent> perturbed_components;
            double perturbed_mixing = options.mixing;
            unpackParameters(trial_parameters, perturbed_components, perturbed_mixing,
                             has_mixing);
            for (std::size_t k = 0; k < m; ++k) {
                const std::size_t i = indices[k];
                const double perturbed = modelValue(x[i], perturbed_components,
                                                    perturbed_mixing);
                jacobian_final[k * p + j] =
                    -std::sqrt(point_weights[k]) * (perturbed - model[k]) / step;
            }
        }
        normal_final.assign(p * p, 0.0);
        for (std::size_t j = 0; j < p; ++j) {
            for (std::size_t l = j; l < p; ++l) {
                double value = 0.0;
                for (std::size_t k = 0; k < m; ++k) {
                    value += jacobian_final[k * p + j] * jacobian_final[k * p + l];
                }
                normal_final[j * p + l] = value;
                normal_final[l * p + j] = value;
            }
        }
    }

    std::vector<double> sigma_parameter;
    bool covariance_ok = false;
    if (p <= 200 && p > 0 && m > p) {
        const double variance = objective / static_cast<double>(m - p);
        sigma_parameter.assign(p, 0.0);
        covariance_ok = true;
        for (std::size_t j = 0; j < p && covariance_ok; ++j) {
            std::vector<double> unit(p, 0.0);
            unit[j] = 1.0;
            std::vector<double> inverse_column;
            if (!xrd::solveLinearSystem(normal_final, unit, inverse_column)) {
                covariance_ok = false;
                break;
            }
            const double value = variance * inverse_column[j];
            sigma_parameter[j] = (value > 0.0) ? std::sqrt(value) : 0.0;
        }
    }

    for (std::size_t k = 0; k < components.size(); ++k) {
        CurveComponent component;
        component.two_theta_deg = components[k].center;
        component.fwhm_deg = components[k].fwhm;
        component.area = components[k].area;
        component.mixing = mixing;
        component.height = component.area *
                           xrd::pseudoVoigt(component.two_theta_deg, component.two_theta_deg,
                                            component.fwhm_deg, mixing);
        component.parameter_source = "detected";
        if (k < seeds.size()) {
            component.parameter_source = seeds[k].parameter_source;
        }
        if (covariance_ok) {
            component.center_sigma = sigma_parameter[3 * k];
            component.area_sigma = sigma_parameter[3 * k + 1];
            component.fwhm_sigma = sigma_parameter[3 * k + 2];
            const double width_limit = 0.25 * component.fwhm_deg;
            const double area_limit = 0.5 * std::fabs(component.area);
            if (component.center_sigma > width_limit) {
                component.ambiguous = true;
                component.ambiguity_reason =
                    "центр определён с неопределённостью " +
                    std::to_string(component.center_sigma) +
                    "° (четверть ширины — " + std::to_string(width_limit) +
                    "°): индивидуальные параметры неоднозначны";
            } else if (area_limit > 0.0 && component.area_sigma > area_limit) {
                component.ambiguous = true;
                component.ambiguity_reason =
                    "площадь определена с неопределённостью " +
                    std::to_string(component.area_sigma) +
                    " (половина площади — " + std::to_string(area_limit) +
                    "): индивидуальные параметры неоднозначны";
            }
        } else {
            component.ambiguous = true;
            component.ambiguity_reason =
                "ковариационная матрица не вычислена (вырожденные нормальные "
                "уравнения): индивидуальные параметры неоднозначны";
        }
        result.components.push_back(component);
    }

    // Перекрывающиеся компоненты: суммарная кривая не различает их вклады.
    for (std::size_t a = 0; a < result.components.size(); ++a) {
        for (std::size_t b = a + 1; b < result.components.size(); ++b) {
            const double separation = std::fabs(result.components[a].two_theta_deg -
                                                 result.components[b].two_theta_deg);
            const double overlap = 0.5 * (result.components[a].fwhm_deg +
                                          result.components[b].fwhm_deg);
            if (separation >= overlap) continue;
            for (std::size_t k : {a, b}) {
                result.components[k].ambiguous = true;
                if (result.components[k].ambiguity_reason.empty()) {
                    result.components[k].ambiguity_reason =
                        "компоненты перекрываются (расстояние между центрами " +
                        std::to_string(separation) + "°, сумма половин ширин — " +
                        std::to_string(overlap) +
                        "°): вклады разделяются неоднозначно";
                }
            }
        }
    }

    result.note = std::string("совместная подгонка компонент по всему выбранному ") +
                  "диапазону; перекрывающиеся компоненты уточняются одновременно";
    return result;
}

// --- Качество кривой ---------------------------------------------------------

std::vector<CurveInterval> localRmseWindows(const std::vector<double>& x,
                                             const std::vector<double>& residual,
                                             const std::vector<char>& mask,
                                             double window_deg) {
    std::vector<CurveInterval> windows;
    if (!(window_deg > 0.0) || x.size() != residual.size() || x.empty()) {
        return windows;
    }
    std::vector<std::size_t> indices;
    indices.reserve(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (!mask.empty() && i < mask.size() && mask[i] == 0) continue;
        if (!std::isfinite(residual[i])) continue;
        indices.push_back(i);
    }
    if (indices.empty()) return windows;
    double total_sse = 0.0;
    for (const std::size_t i : indices) total_sse += residual[i] * residual[i];

    const double x_min = x[indices.front()];
    const double x_max = x[indices.back()];
    const double step = 0.5 * window_deg;
    for (double from = x_min; from < x_max; from += step) {
        const double to = from + window_deg;
        CurveInterval interval;
        interval.from_deg = from;
        interval.to_deg = std::min(to, x_max);
        double sse = 0.0;
        for (const std::size_t i : indices) {
            if (x[i] < from || x[i] > to) continue;
            const double value = residual[i];
            sse += value * value;
            ++interval.n_points;
            if (std::fabs(value) > interval.max_abs_delta) {
                interval.max_abs_delta = std::fabs(value);
                interval.max_abs_delta_at_deg = x[i];
            }
        }
        if (interval.n_points == 0) continue;
        interval.sse = sse;
        interval.rmse = std::sqrt(sse / static_cast<double>(interval.n_points));
        if (total_sse > 0.0) interval.share_of_sse = sse / total_sse;
        windows.push_back(interval);
    }
    return windows;
}

CurveQuality computeCurveQuality(const std::vector<double>& x,
                                  const std::vector<double>& residual,
                                  const std::vector<double>& observed,
                                  const std::vector<char>& mask,
                                  const std::vector<double>* sigma,
                                  const std::string& weights_scheme,
                                  const CurveFitOptions& options,
                                  const std::string& kind) {
    CurveQuality quality;
    quality.residual_kind = kind;
    quality.weights_scheme = weights_scheme.empty() ? kWeightsUnit : weights_scheme;
    quality.weights_scheme_label = weightsSchemeLabel(quality.weights_scheme);
    quality.local_window_deg = options.local_window_deg;
    if (x.size() != residual.size()) {
        quality.chi2_reason = "число точек остатка не совпадает с угловой сеткой";
        return quality;
    }
    std::vector<std::size_t> indices;
    indices.reserve(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (!mask.empty() && i < mask.size() && mask[i] == 0) continue;
        if (!std::isfinite(residual[i])) continue;
        indices.push_back(i);
    }
    quality.n_points = static_cast<int>(indices.size());
    if (indices.empty()) {
        quality.chi2_reason = "нет точек анализа: остаток не посчитан";
        return quality;
    }
    double sum_abs = 0.0;
    double sum_observed_abs = 0.0;
    double sum = 0.0;
    double sse = 0.0;
    for (const std::size_t i : indices) {
        const double difference = residual[i];
        sum_abs += std::fabs(difference);
        sum += difference;
        sse += difference * difference;
        if (i < observed.size() && std::isfinite(observed[i])) {
            sum_observed_abs += std::fabs(observed[i]);
        }
    }
    const double count = static_cast<double>(indices.size());
    quality.RMSE = std::sqrt(sse / count);
    quality.mean_bias = sum / count;
    quality.SSE = sse;
    if (sum_observed_abs > 0.0) {
        quality.Rp = sum_abs / sum_observed_abs;
    } else {
        quality.Rp = std::numeric_limits<double>::quiet_NaN();
    }

    // Статистический χ² — только при подтверждённой модели неопределённостей
    // и весах 1/σᵢ²; иначе остаётся понятное объяснение недоступности.
    const bool sigma_usable =
        sigma != nullptr && sigma->size() == x.size() && !sigma->empty();
    if (!sigma_usable) {
        quality.chi2_reason = detail::statisticsUnavailableReason(
            "в файле нет столбца неопределённостей интенсивностей (σ)");
    } else if (quality.weights_scheme != kWeightsFromSigma) {
        quality.chi2_reason =
            "Недоступно: схема весов «" + quality.weights_scheme +
            "» не совпадает с 1/σᵢ² — статистические величины χ², χ²red, "
            "Rexp и GOF определены только для весов 1/σᵢ²";
    } else {
        double chi2 = 0.0;
        bool ok = true;
        for (const std::size_t i : indices) {
            const double value = (*sigma)[i];
            if (!std::isfinite(value) || !(value > 0.0)) {
                ok = false;
                break;
            }
            chi2 += residual[i] * residual[i] / (value * value);
        }
        if (!ok) {
            quality.chi2_reason = detail::statisticsUnavailableReason(
                "столбец неопределённостей содержит неположительные значения");
        } else {
            quality.has_chi2 = true;
            quality.chi2 = chi2;
        }
    }

    quality.local_windows =
        localRmseWindows(x, residual, mask, options.local_window_deg);
    // Интервалы с наибольшим остатком — только диагностика.
    std::vector<CurveInterval> sorted = quality.local_windows;
    std::sort(sorted.begin(), sorted.end(),
              [](const CurveInterval& a, const CurveInterval& b) {
                  if (a.rmse != b.rmse) return a.rmse > b.rmse;
                  return a.from_deg < b.from_deg;
              });
    const std::size_t limit =
        std::min<std::size_t>(sorted.size(),
                              static_cast<std::size_t>(std::max(0, options.n_worst)));
    quality.worst.assign(sorted.begin(), sorted.begin() + static_cast<long>(limit));
    std::sort(quality.worst.begin(), quality.worst.end(),
              [](const CurveInterval& a, const CurveInterval& b) {
                  return a.from_deg < b.from_deg;
              });
    quality.residual_note =
        (kind == "smooth")
            ? "ΔI_smooth = I_smooth − I_fit: качество обработанной кривой"
            : "ΔI_raw = I_raw − (B + I_fit): согласие модели с измерением";
    return quality;
}

CurveComparison compareCurves(const std::vector<double>& x,
                               const std::vector<double>& residual_before,
                               const std::vector<double>& residual_after,
                               const std::vector<char>& mask,
                               double window_deg) {
    CurveComparison comparison;
    comparison.window_deg = window_deg;
    const std::vector<CurveInterval> before =
        localRmseWindows(x, residual_before, mask, window_deg);
    const std::vector<CurveInterval> after =
        localRmseWindows(x, residual_after, mask, window_deg);
    const std::size_t count = std::min(before.size(), after.size());
    comparison.n_windows = static_cast<int>(count);
    for (std::size_t i = 0; i < count; ++i) {
        comparison.from_deg.push_back(before[i].from_deg);
        comparison.to_deg.push_back(before[i].to_deg);
        comparison.rmse_before.push_back(before[i].rmse);
        comparison.rmse_after.push_back(after[i].rmse);
        const double delta = after[i].rmse - before[i].rmse;
        comparison.delta_rmse.push_back(delta);
        const bool improved = delta < 0.0;
        comparison.improved.push_back(improved ? 1 : 0);
        if (improved) {
            ++comparison.n_improved;
        } else {
            ++comparison.n_worsened;
        }
    }
    const auto total = [&](const std::vector<double>& residual) {
        double sse = 0.0;
        std::size_t count_points = 0;
        for (std::size_t i = 0; i < x.size() && i < residual.size(); ++i) {
            if (!mask.empty() && i < mask.size() && mask[i] == 0) continue;
            if (!std::isfinite(residual[i])) continue;
            sse += residual[i] * residual[i];
            ++count_points;
        }
        if (count_points == 0) return 0.0;
        return std::sqrt(sse / static_cast<double>(count_points));
    };
    comparison.rmse_before_total = total(residual_before);
    comparison.rmse_after_total = total(residual_after);
    return comparison;
}

}  // namespace xrd
