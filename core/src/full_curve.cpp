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
#include <chrono>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>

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

// --- Разбор перекрывающихся профилей ----------------------------------------

namespace {

/// Локальный максимум сигнала вместе с границами группы.
struct GroupMaximum {
    std::size_t index = 0;    ///< индекс точки максимума
    std::size_t left = 0;     ///< индекс левой границы группы (впадина)
    std::size_t right = 0;    ///< индекс правой границы группы (впадина)
    double value = 0.0;       ///< значение сигнала в максимуме
    double baseline = 0.0;    ///< уровень основания группы
    double fwhm = 0.0;        ///< ширина на половине высоты, ° 2θ
};

/// Окно подгонки группы (границы группы плюс поля по краям).
struct GroupWindow {
    std::size_t begin = 0;  ///< индекс первой точки окна
    std::size_t end = 0;    ///< индекс первой точки за окном
    /// Число точек окна.
    std::size_t n_points() const { return end > begin ? end - begin : 0; }
};

/// Один старт подгонки: параметры компонент и остаток.
struct FitStart {
    std::vector<CurveComponent> components;
    double objective = 0.0;
    bool ok = false;
};

/// Медиана вектора (копия сортируется).
double medianValue(std::vector<double> values) {
    if (values.empty()) return 0.0;
    std::sort(values.begin(), values.end());
    const std::size_t n = values.size();
    if (n % 2 == 1) return values[n / 2];
    return 0.5 * (values[n / 2 - 1] + values[n / 2]);
}

/// Размах набора значений (max − min).
double valueSpread(const std::vector<double>& values) {
    if (values.empty()) return 0.0;
    double lo = values.front();
    double hi = values.front();
    for (const double value : values) {
        lo = std::min(lo, value);
        hi = std::max(hi, value);
    }
    return hi - lo;
}

/// Относительный размах: размах, отнесённый к медиане.
double relativeSpread(const std::vector<double>& values) {
    const double median = medianValue(values);
    if (!(median > 0.0)) return valueSpread(values);
    return valueSpread(values) / median;
}

/// Число в отчёте: фиксированное число знаков после запятой.
std::string reportNumber(double value) {
    std::ostringstream stream;
    stream << std::fixed << std::setprecision(4) << value;
    return stream.str();
}

/// Ширина на половине высоты относительно основания группы.
double halfHeightWidth(const std::vector<double>& x, const std::vector<double>& signal,
                       const GroupMaximum& maximum) {
    const double level = maximum.baseline + 0.5 * (maximum.value - maximum.baseline);
    std::size_t left = maximum.index;
    while (left > maximum.left && signal[left] > level) --left;
    std::size_t right = maximum.index;
    while (right < maximum.right && signal[right] > level) ++right;
    const double width = x[right] - x[left];
    return (width > 0.0) ? width : 0.0;
}

/// Максимумы сегмента: локальные максимумы с границами групп.
///
/// Граница группы — ближайший локальный минимум сигнала: так соседние
/// максимумы разделены впадиной, а максимум с «плечом» остаётся одной
/// группой. Никаких привязок к имени файла, образцу, углу или заранее
/// известному числу пиков здесь нет.
std::vector<GroupMaximum> detectGroupMaxima(const std::vector<double>& x,
                                             const std::vector<double>& signal,
                                             const CurveSegment& segment,
                                             const GroupModelOptions& options) {
    std::vector<GroupMaximum> maxima;
    const std::size_t begin = segment.begin;
    const std::size_t end = std::min(segment.end, signal.size());
    if (end <= begin + 2) return maxima;

    std::vector<double> part(signal.begin() + static_cast<long>(begin),
                             signal.begin() + static_cast<long>(end));
    const double sigma = std::max(xrd::noiseSigmaFromDifferences(part), 0.0);
    double segment_max = part.front();
    double segment_min = part.front();
    for (const double value : part) {
        segment_max = std::max(segment_max, value);
        segment_min = std::min(segment_min, value);
    }

    // Локальные минимумы: ими ограничены группы.
    std::vector<std::size_t> minima;
    for (std::size_t i = begin + 1; i + 1 < end; ++i) {
        if (signal[i] < signal[i - 1] && signal[i] < signal[i + 1]) minima.push_back(i);
    }

    for (std::size_t i = begin + 1; i + 1 < end; ++i) {
        const double value = signal[i];
        const bool higher = (value > signal[i - 1]) || (value > signal[i + 1]);
        const bool not_lower = (value >= signal[i - 1]) && (value >= signal[i + 1]);
        if (!higher || !not_lower) continue;

        std::size_t left = begin;
        for (std::size_t k = minima.size(); k > 0; --k) {
            if (minima[k - 1] < i) {
                left = minima[k - 1];
                break;
            }
        }
        std::size_t right = end - 1;
        for (const std::size_t k : minima) {
            if (k > i) {
                right = k;
                break;
            }
        }
        if (right < i) right = end - 1;

        const double baseline = std::max(signal[left], signal[right]);
        const double above = value - baseline;
        if (!(above > 0.0)) continue;
        // Пик на уровне шума группой не является.
        if (sigma > 0.0 && above < options.min_snr * sigma) continue;
        const double segment_range = segment_max - segment_min;
        if (segment_range > 0.0 && above < options.min_height_fraction * segment_range) continue;

        GroupMaximum maximum;
        maximum.index = i;
        maximum.left = left;
        maximum.right = right;
        maximum.value = value;
        maximum.baseline = baseline;
        maximum.fwhm = halfHeightWidth(x, signal, maximum);
        maxima.push_back(maximum);
    }
    return maxima;
}

/// Начальная оценка компоненты для подгонки.
///
/// snr_before = 0: оценка задана программой, а не взята из списка пиков,
/// поэтому порог сигнал/шум её не отбрасывает.
Peak groupSeed(const std::vector<double>& x, const GroupMaximum& maximum,
               double center_shift, double width_factor, double height_factor,
               const CurveFitOptions& options) {
    Peak seed;
    seed.two_theta_deg = x[maximum.index] + center_shift;
    seed.intensity = (maximum.value - maximum.baseline) * height_factor;
    double width = maximum.fwhm * width_factor;
    if (!(width > 0.0)) width = options.fwhm_min * 5.0;
    seed.fwhm_deg = std::min(std::max(width, options.fwhm_min), options.fwhm_max);
    seed.snr_before = 0.0;
    return seed;
}

/// Окно подгонки группы: границы группы, расширенные поляями.
GroupWindow groupWindow(const std::vector<double>& x, const std::vector<char>& mask,
                         const GroupMaximum& maximum, const CurveSegment& segment,
                         const GroupModelOptions& options) {
    GroupWindow window;
    const double step = medianStep(x);
    std::size_t margin = 0;
    if (step > 0.0 && options.fit_window_factor > 0.0 && maximum.fwhm > 0.0) {
        margin = static_cast<std::size_t>(
            std::ceil(options.fit_window_factor * maximum.fwhm / step));
    }
    window.begin = (maximum.left > margin) ? maximum.left - margin : segment.begin;
    window.end = std::min(segment.end, maximum.right + 1 + margin);
    // Окно подгонки локально: оно не выходит далеко за максимум группы, иначе
    // в окно попадают чужие пики, и подгонка одной компоненты «размазывает»
    // её ради того, чтобы накрыть чужой сигнал.
    if (step > 0.0 && maximum.fwhm > 0.0) {
        const std::size_t reach = static_cast<std::size_t>(
            std::ceil(options.fit_window_factor * maximum.fwhm / step));
        const std::size_t center = maximum.index;
        window.begin = std::max(window.begin, (center > reach) ? center - reach : 0);
        window.end = std::min(window.end, center + reach + 1);
    }
    // Окно не выходит за точки вне маски.
    while (window.begin < window.end && !mask.empty() && window.begin < mask.size() &&
           mask[window.begin] == 0) {
        ++window.begin;
    }
    while (window.end > window.begin && !mask.empty() && window.end <= mask.size() &&
           mask[window.end - 1] == 0) {
        --window.end;
    }
    if (window.end <= window.begin) {
        window.begin = segment.begin;
        window.end = std::min(segment.end, x.size());
    }
    return window;
}

/// Подгонка компонент в окне группы.
bool fitWindow(const std::vector<double>& x, const std::vector<double>& signal,
               const GroupWindow& window, const std::vector<Peak>& seeds,
               const CurveFitOptions& options, CurveFit& fit) {
    if (window.n_points() < 5 || seeds.empty()) return false;
    std::vector<char> mask(x.size(), 0);
    for (std::size_t i = window.begin; i < window.end && i < mask.size(); ++i) mask[i] = 1;
    const std::vector<double> no_weights;
    std::string error;
    fit = fitEmpiricalCurve(x, signal, mask, seeds, no_weights, options, error);
    return error.empty() && !fit.components.empty();
}

/// Компоненты старта, упорядоченные по центру.
std::vector<CurveComponent> sortedByCenter(const std::vector<CurveComponent>& components) {
    std::vector<CurveComponent> sorted = components;
    std::sort(sorted.begin(), sorted.end(),
              [](const CurveComponent& a, const CurveComponent& b) {
                  return a.two_theta_deg < b.two_theta_deg;
              });
    return sorted;
}

/// Разбор одной группы: две модели, правило принятия и неоднозначность.
///
/// Правило принятия расширенной модели (все условия обязательны):
///   1) улучшение по SSE существенно: ΔSSE/SSE_simple выше порога;
///   2) устойчивость: разброс параметров между стартами мал;
///   3) невырожденность: центры разошлись, высоты компонент не пренебрежимы;
///   4) адекватность: улучшение не съедается штрафом за лишние параметры.
void analyzeGroup(const std::vector<double>& x, const std::vector<double>& signal,
                  const std::vector<char>& mask, const GroupMaximum& maximum,
                  const CurveSegment& segment, const CurveFitOptions& fit_options,
                  const GroupModelOptions& group_options, CurveGroup& group,
                  int& total_iterations, int& total_starts) {
    const int n_starts = std::max(1, group_options.n_starts);
    const GroupWindow window = groupWindow(x, mask, maximum, segment, group_options);

    // Подгонка группы — диагностическая, а не основная: число итераций
    // ограничено, чтобы разбор many групп не стоил дороже основной подгонки.
    CurveFitOptions group_fit_options = fit_options;
    if (group_fit_options.max_iterations > 30) group_fit_options.max_iterations = 30;
    // Доля гауссовой составляющей уточняется в ОБЕИХ моделях: иначе
    // сравнение нечестно — расхождение формы простой псевдо-Войги с формой
    // данных целиком уходило бы в «лишнюю» компоненту.
    group_fit_options.refine_mixing = true;
    // Ширина компоненты не может намного превышать наблюдаемую ширину
    // группы: иначе оптимизатор «размазывает» компоненту и подгонка
    // выигрывает у данных за счёт формы, а не за счёт второй компоненты.
    const double width_limit = std::max(3.0 * maximum.fwhm,
                                         group_fit_options.fwhm_min * 2.0);
    if (group_fit_options.fwhm_max > width_limit) {
        group_fit_options.fwhm_max = width_limit;
    }

    group.two_theta_deg = x[maximum.index];
    group.intensity = maximum.value - maximum.baseline;
    group.fwhm_deg = maximum.fwhm;
    group.first_point = maximum.left;
    group.last_point = maximum.right;
    group.points.clear();
    for (std::size_t i = maximum.left; i <= maximum.right && i < x.size(); ++i) {
        group.points.push_back(i);
    }

    // --- простая модель: одна псевдо-Войга --------------------------------
    std::vector<FitStart> simple_starts;
    for (int k = 0; k < n_starts; ++k) {
        const double sign = (k % 2 == 1) ? 1.0 : -1.0;
        const double shift = (k == 0) ? 0.0 : sign * 0.1 * maximum.fwhm;
        const double width_factor = (k == 0) ? 1.0 : 1.0 + sign * 0.1;
        std::vector<Peak> seeds;
        seeds.push_back(groupSeed(x, maximum, shift, width_factor, 1.0, fit_options));
        CurveFit fit;
        FitStart start;
        ++total_starts;
        if (fitWindow(x, signal, window, seeds, group_fit_options, fit) &&
            fit.components.size() == 1) {
            start.components = fit.components;
            start.objective = fit.objective;
            start.ok = true;
            total_iterations += fit.n_iterations;
        }
        simple_starts.push_back(start);
    }

    std::size_t best_simple = simple_starts.size();
    double sse_simple = 0.0;
    for (std::size_t k = 0; k < simple_starts.size(); ++k) {
        if (!simple_starts[k].ok) continue;
        if (best_simple == simple_starts.size() ||
            simple_starts[k].objective < sse_simple) {
            best_simple = k;
            sse_simple = simple_starts[k].objective;
        }
    }
    if (best_simple == simple_starts.size()) {
        group.chosen_model = "single";
        group.components.clear();
        group.decision_reason =
            "простая модель не сошлась: подгонка одной компоненты не удалась";
        group.ambiguous = true;
        group.ambiguity_reason =
            "индивидуальные параметры группы не определены: подгонка не удалась";
        return;
    }

    // --- расширенная модель: две перекрывающиеся компоненты --------------
    const double separation_floor =
        std::max(group_options.min_separation_deg,
                 group_options.separation_fwhm_fraction * maximum.fwhm);
    std::vector<FitStart> extended_starts;
    std::vector<double> centers_left;
    std::vector<double> centers_right;
    std::vector<double> widths;
    std::vector<double> areas_left;
    std::vector<double> areas_right;
    if (window.n_points() >= 5) {
        const double window_span = x[window.end - 1] - x[window.begin];
        for (int k = 0; k < n_starts; ++k) {
            double delta = std::max(separation_floor * 1.5,
                                    maximum.fwhm * (0.25 + 0.25 * k));
            delta = std::min(delta, 0.45 * std::max(window_span, 0.0));
            if (!(delta > 0.0)) continue;
            const double share = (k == 2) ? 0.35 : 0.5;
            std::vector<Peak> seeds;
            seeds.push_back(groupSeed(x, maximum, -delta, 1.0, share, fit_options));
            seeds.push_back(groupSeed(x, maximum, delta, 1.0, 1.0 - share, fit_options));
            CurveFit fit;
            FitStart start;
            ++total_starts;
            if (fitWindow(x, signal, window, seeds, group_fit_options, fit) &&
                fit.components.size() == 2) {
                const std::vector<CurveComponent> sorted = sortedByCenter(fit.components);
                start.components = sorted;
                start.objective = fit.objective;
                start.ok = true;
                total_iterations += fit.n_iterations;
                centers_left.push_back(sorted.front().two_theta_deg);
                centers_right.push_back(sorted.back().two_theta_deg);
                widths.push_back(sorted.front().fwhm_deg);
                widths.push_back(sorted.back().fwhm_deg);
                areas_left.push_back(sorted.front().area);
                areas_right.push_back(sorted.back().area);
            }
            extended_starts.push_back(start);
        }
    }

    std::size_t best_extended = extended_starts.size();
    double sse_extended = 0.0;
    for (std::size_t k = 0; k < extended_starts.size(); ++k) {
        if (!extended_starts[k].ok) continue;
        if (best_extended == extended_starts.size() ||
            extended_starts[k].objective < sse_extended) {
            best_extended = k;
            sse_extended = extended_starts[k].objective;
        }
    }
    const bool has_extended = (best_extended != extended_starts.size());

    const double improvement =
        (sse_simple > 0.0 && has_extended) ? (sse_simple - sse_extended) / sse_simple : 0.0;
    group.sse_simple = sse_simple;
    group.sse_extended = sse_extended;
    group.sse_improvement = improvement;

    // Устойчивость: разброс параметров между стартами.
    const double center_spread =
        std::max(valueSpread(centers_left), valueSpread(centers_right));
    const double width_spread = relativeSpread(widths);
    const double area_spread =
        std::max(relativeSpread(areas_left), relativeSpread(areas_right));
    const double reference_fwhm = std::max(maximum.fwhm, 1e-9);
    const bool stable = has_extended &&
        center_spread <= group_options.stability_center_frac * reference_fwhm &&
        width_spread <= group_options.stability_fwhm_rel &&
        area_spread <= group_options.stability_area_rel;

    // Невырожденность: разделение центров и высоты компонент.
    double separation = 0.0;
    double min_height = 0.0;
    double max_height = 0.0;
    if (has_extended) {
        const std::vector<CurveComponent>& sorted = extended_starts[best_extended].components;
        separation = std::fabs(sorted.back().two_theta_deg - sorted.front().two_theta_deg);
        min_height = std::min(sorted.front().height, sorted.back().height);
        max_height = std::max(sorted.front().height, sorted.back().height);
    }
    // Компоненты СЛИЛИСЬ: данные не поддерживают две компоненты. Это
    // не неоднозначность, а подтверждение простой модели.
    const bool merged_components =
        has_extended && separation < separation_floor;
    // Компонента с пренебрежимо малой высотой: форма сложнее одиночной,
    // но её параметры определены неоднозначно.
    const bool negligible_height =
        has_extended && max_height > 0.0 &&
        min_height < group_options.min_component_height_ratio * max_height;
    const bool non_degenerate =
        has_extended && !merged_components && !negligible_height;

    // Адекватность: улучшение не съедается штрафом за лишние параметры.
    const double extra_parameters = 3.0;  // центр, площадь и ширина второй компоненты
    const double penalty =
        (window.n_points() > 0)
            ? group_options.parameter_penalty_k * extra_parameters /
                  static_cast<double>(window.n_points())
            : 1e9;
    const bool adequate = has_extended && improvement > penalty;
    const bool improved =
        has_extended && improvement > group_options.sse_improvement_threshold;
    const bool accepted = improved && stable && non_degenerate && adequate;

    // --- решение по группе ------------------------------------------------
    if (group_options.force_extended) {
        if (has_extended) {
            group.chosen_model = "extended";
            group.alternative_model = "single";
            group.decision_reason =
                "экспериментальный режим: расширенная модель выбрана принудительно, "
                "правило принятия не проверялось (улучшение по SSE = " +
                reportNumber(improvement) + ")";
        } else {
            group.chosen_model = "single";
            group.decision_reason =
                "экспериментальный режим: расширенная модель не построилась, "
                "остаётся простая модель";
        }
    } else if (accepted) {
        group.chosen_model = "extended";
        group.alternative_model = "single";
        group.decision_reason =
            "расширенная модель принята: улучшение по SSE = " +
            reportNumber(improvement) + " (порог " +
            reportNumber(group_options.sse_improvement_threshold) +
            "); разброс центров между стартами = " + reportNumber(center_spread) +
            "°, ширин = " + reportNumber(width_spread) +
            ", площадей = " + reportNumber(area_spread) +
            "; разделение центров = " + reportNumber(separation) +
            "°; улучшение покрывает штраф за лишние параметры (" +
            reportNumber(penalty) + ")";
    } else {
        group.chosen_model = "single";
        group.alternative_model = has_extended ? "extended" : "";
        std::string reason;
        if (!has_extended) {
            reason = "расширенная модель не построилась";
        } else if (!improved) {
            reason = "улучшение по SSE = " + reportNumber(improvement) +
                     " ниже порога " +
                     reportNumber(group_options.sse_improvement_threshold);
        } else if (merged_components) {
            // Слитые компоненты — это подтверждение простой модели: разделять
            // группу нечем, и неоднозначности здесь нет.
            reason = "компоненты слились: разделение центров = " +
                     reportNumber(separation) + "° (нужно не меньше " +
                     reportNumber(separation_floor) +
                     "°): данные поддерживают одну компоненту";
        } else if (!stable) {
            reason = "разброс параметров между стартами велик: центры = " +
                     reportNumber(center_spread) + "°, ширины = " +
                     reportNumber(width_spread) + ", площади = " +
                     reportNumber(area_spread);
        } else if (negligible_height) {
            reason = "компонента с пренебрежимо малой высотой: " +
                     reportNumber(min_height) + " (нужно не меньше " +
                     reportNumber(group_options.min_component_height_ratio * max_height) +
                     "): индивидуальные параметры неоднозначны";
        } else {
            reason = "улучшение по SSE = " + reportNumber(improvement) +
                     " не покрывает штраф за лишние параметры (" +
                     reportNumber(penalty) + ")";
        }
        group.decision_reason = "расширенная модель отклонена: " + reason +
                                 "; остаётся простая модель";
    }

    // --- компоненты принятой модели ---------------------------------------
    const std::vector<FitStart>& chosen_starts =
        (group.chosen_model == "extended") ? extended_starts : simple_starts;
    const std::size_t chosen_best =
        (group.chosen_model == "extended") ? best_extended : best_simple;
    group.components.clear();
    if (chosen_best < chosen_starts.size()) {
        for (const CurveComponent& component : chosen_starts[chosen_best].components) {
            CurveGroupComponent group_component;
            group_component.two_theta_deg = component.two_theta_deg;
            group_component.height = component.height;
            group_component.fwhm_deg = component.fwhm_deg;
            group_component.area = component.area;
            group_component.parameter_source = "detected";
            group.components.push_back(group_component);
        }
    }
    if (group.components.size() == 2) {
        group.separation_deg = std::fabs(group.components[1].two_theta_deg -
                                         group.components[0].two_theta_deg);
    }
    // Число выполненных стартов подгонки для этой группы.
    std::size_t done_starts = 0;
    for (const FitStart& start : simple_starts) {
        if (start.ok) ++done_starts;
    }
    for (const FitStart& start : extended_starts) {
        if (start.ok) ++done_starts;
    }
    group.n_starts = static_cast<int>(done_starts);

    // Суммарная площадь — устойчивая величина: медиана по стартам, разброс
    // уходит в неопределённость.
    std::vector<double> chosen_totals;
    for (const FitStart& start : chosen_starts) {
        if (!start.ok) continue;
        double total = 0.0;
        for (const CurveComponent& component : start.components) total += component.area;
        chosen_totals.push_back(total);
    }
    group.total_area = medianValue(chosen_totals);
    group.total_area_uncertainty = 0.5 * valueSpread(chosen_totals);

    // --- неоднозначность ----------------------------------------------------
    //
    // Неоднозначность — это когда индивидуальные параметры определены
    // неоднозначно: разные старты дают разные ответы (неустойчивость) или
    // одна из компонент пренебрежимо мала. Слитые компоненты неоднозначности
    // НЕ создают: это подтверждение простой модели.
    const bool rejected_for_shape =
        has_extended && !merged_components && (!stable || negligible_height);
    if (rejected_for_shape) {
        group.ambiguous = true;
        group.ambiguity_reason =
            "форма группы сложнее одиночной компоненты, но индивидуальные "
            "параметры неоднозначны: ";
        group.ambiguity_reason +=
            !stable ? "разброс параметров между стартами велик (центры = " +
                          reportNumber(center_spread) +
                          "°, ширины = " + reportNumber(width_spread) +
                          ", площади = " + reportNumber(area_spread) + ")"
                    : "компонента с пренебрежимо малой высотой (" +
                          reportNumber(min_height) + ")";
    }
    if (group.ambiguous) {
        for (CurveGroupComponent& component : group.components) {
            component.reliable = false;
            component.reliability_reason = group.ambiguity_reason;
        }
    }
}

}  // namespace

CurveModelSelection analyzeObservedGroups(const std::vector<double>& x,
                                           const std::vector<double>& smoothed,
                                           const std::vector<char>& mask,
                                           const std::vector<CurveSegment>& segments,
                                           const CurveFitOptions& fit_options,
                                           const GroupModelOptions& group_options) {
    const auto started = std::chrono::steady_clock::now();
    CurveModelSelection selection;
    selection.mode = group_options.force_extended ? "forced_extended" : "auto";
    if (x.empty() || x.size() != smoothed.size()) {
        selection.note =
            "разбор не выполнялся: угловая сетка и сигнал не совпадают";
        return selection;
    }
    int total_iterations = 0;
    int total_starts = 0;
    std::size_t index = 0;
    for (const CurveSegment& segment : segments) {
        const std::vector<GroupMaximum> maxima =
            detectGroupMaxima(x, smoothed, segment, group_options);
        for (const GroupMaximum& maximum : maxima) {
            CurveGroup group;
            group.index = index++;
            analyzeGroup(x, smoothed, mask, maximum, segment, fit_options,
                         group_options, group, total_iterations, total_starts);
            selection.groups.push_back(group);
        }
    }
    selection.n_groups = static_cast<int>(selection.groups.size());
    for (const CurveGroup& group : selection.groups) {
        if (group.chosen_model == "extended") {
            ++selection.n_extended_accepted;
        } else if (!group.alternative_model.empty()) {
            ++selection.n_extended_rejected;
        }
    }
    selection.n_starts = total_starts;
    selection.n_iterations = total_iterations;
    const auto finished = std::chrono::steady_clock::now();
    selection.elapsed_ms =
        std::chrono::duration<double, std::milli>(finished - started).count();
    selection.note =
        "наблюдаемые группы найдены на сглаженной кривой по сегментам сигнала; "
        "для каждой группы проверены простая и расширенная модели; по умолчанию "
        "остаётся простая модель";
    return selection;
}


void attachSpectralPair(CurveGroup& group, double wavelength_primary_A,
                         double wavelength_secondary_A, double intensity_ratio) {
    // Пара относится к одной компоненте: у группы с двумя компонентами
    // (расширенная модель) спектрального дублета нет.
    if (group.components.size() != 1) return;
    if (!(wavelength_primary_A > 0.0) || !(wavelength_secondary_A > 0.0)) return;
    if (!(intensity_ratio > 0.0)) return;

    const double kPi = 3.14159265358979323846;
    CurveGroupComponent& primary = group.components.front();
    const double theta = 0.5 * primary.two_theta_deg * kPi / 180.0;
    const double sin_theta = std::sin(theta);
    if (!(sin_theta > 0.0)) return;
    const double sin_theta2 = (wavelength_secondary_A / wavelength_primary_A) * sin_theta;
    if (sin_theta2 > 1.0) return;
    const double two_theta2 = 2.0 * std::asin(sin_theta2) * 180.0 / kPi;

    // Разделённые линии — это две разные группы, а не спектральная пара.
    const double separation = std::fabs(two_theta2 - primary.two_theta_deg);
    if (separation >= 0.5 * primary.fwhm_deg) return;

    CurveGroupComponent secondary = primary;
    secondary.two_theta_deg = two_theta2;
    secondary.parameter_source = "spectral";
    secondary.spectral_component = "Kalpha2";

    // Площадь и высота делятся между линиями по отношению интенсивностей:
    // суммарная площадь группы при этом не меняется.
    const double total = 1.0 + intensity_ratio;
    secondary.area = primary.area * intensity_ratio / total;
    secondary.height = primary.height * intensity_ratio / total;
    primary.area = primary.area / total;
    primary.height = primary.height / total;
    primary.spectral_component = "Kalpha1";
    primary.spectral_ratio = intensity_ratio;
    secondary.spectral_ratio = intensity_ratio;
    primary.reflection_id = "g" + std::to_string(group.index);
    secondary.reflection_id = primary.reflection_id;
    group.components.push_back(secondary);
    group.decision_reason +=
        "; спектральная пара Kα1/Kα2 — одно отражение (общий reflection_id " +
        primary.reflection_id + ", отношение " + reportNumber(intensity_ratio) + ")";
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
