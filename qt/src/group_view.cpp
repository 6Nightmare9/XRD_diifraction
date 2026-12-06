#include "group_view.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

namespace xrdqt {

namespace {

/// Допуск сопоставления компоненты со спектральной линией, ° 2θ.
///
/// Взяты два значения: минимальный допуск (как у сопоставления линий эталона
/// с пиками в ядре) и четверть ширины компоненты — широкие пики отражаются
/// с бо́льшим разбросом центров.
constexpr double kSpectralToleranceMinDeg = 0.06;
constexpr double kSpectralToleranceFwhmShare = 0.25;

/// Нижняя граница ширины группы, ° 2θ: по ней оценивается охват группы,
/// когда ядро не дал ни одной компоненты с площадью.
constexpr double kMinGroupWidthDeg = 0.02;

std::string numberText(double value, int digits) {
    std::ostringstream out;
    out.setf(std::ios::fixed);
    out.precision(digits);
    out << value;
    return out.str();
}

/// Компоненты, относящиеся к одной группе: перекрывающиеся по критерию ядра.
///
/// Критерий тот же, что и в ядре (xrd::fitEmpiricalCurve): две компоненты
/// перекрываются, если расстояние между центрами меньше суммы половин их
/// ширин. Соседние по 2θ компоненты объединяются цепочкой.
std::vector<std::vector<std::size_t>> clusterComponents(
    const std::vector<xrd::CurveComponent>& components) {
    std::vector<std::vector<std::size_t>> clusters;
    for (std::size_t i = 0; i < components.size(); ++i) {
        if (!clusters.empty()) {
            const std::vector<std::size_t>& last = clusters.back();
            const xrd::CurveComponent& previous = components[last.back()];
            const double separation =
                std::fabs(components[i].two_theta_deg - previous.two_theta_deg);
            const double overlap =
                0.5 * (components[i].fwhm_deg + previous.fwhm_deg);
            if (separation < overlap) {
                clusters.back().push_back(i);
                continue;
            }
        }
        clusters.push_back({i});
    }
    return clusters;
}

/// Ближайшая спектральная линия к компоненте.
///
/// Сопоставление выполняется только если линия единственная в пределах
/// допуска: две близкие линии разных отражений не должны выбираться «по
/// умолчанию» — тогда отображение честно говорит, что отражение не
/// определено.
const SpectralLine* nearestSpectralLine(const GroupSource& source,
                                        const xrd::CurveComponent& component) {
    const double tolerance = std::max(
        kSpectralToleranceMinDeg,
        kSpectralToleranceFwhmShare * std::fabs(component.fwhm_deg));
    const SpectralLine* best = nullptr;
    double best_distance = tolerance;
    int matches = 0;
    for (const SpectralLine& line : source.spectral_lines) {
        const double distance =
            std::fabs(line.two_theta_deg - component.two_theta_deg);
        if (distance > tolerance) continue;
        ++matches;
        if (distance < best_distance) {
            best_distance = distance;
            best = &line;
        }
    }
    if (matches != 1) return nullptr;
    return best;
}

}  // namespace

std::string groupDecisionKey(const ObservedGroupView& group) {
    if (group.ambiguous) return "ambiguous";
    if (group.components.size() > 1) return "extended";
    return "single";
}

std::string groupDecisionLabel(const ObservedGroupView& group) {
    if (group.ambiguous) return "неоднозначно";
    if (group.components.size() > 1) return "несколько компонент";
    return "одна компонента";
}

std::string groupModelLabel(const std::string& chosen_model) {
    if (chosen_model == "extended") return "несколько компонент";
    return "одна компонента";
}

std::vector<ObservedGroupView> buildObservedGroups(const GroupSource& source) {
    std::vector<ObservedGroupView> groups;
    if (source.components.empty()) return groups;

    // Компоненты в порядке 2θ: группы нумеруются в порядке 2θ.
    std::vector<xrd::CurveComponent> components = source.components;
    std::sort(components.begin(), components.end(),
              [](const xrd::CurveComponent& a, const xrd::CurveComponent& b) {
                  return a.two_theta_deg < b.two_theta_deg;
              });

    const std::vector<std::vector<std::size_t>> clusters = clusterComponents(components);
    groups.reserve(clusters.size());
    for (const std::vector<std::size_t>& cluster : clusters) {
        ObservedGroupView group;
        group.index = groups.size();

        // --- компоненты группы -------------------------------------------
        double weighted_center = 0.0;
        double weight_sum = 0.0;
        double area_uncertainty = 0.0;
        double left = 0.0;
        double right = 0.0;
        for (std::size_t k = 0; k < cluster.size(); ++k) {
            const xrd::CurveComponent& core_component = components[cluster[k]];
            GroupComponentView component;
            component.id = "g" + std::to_string(group.index) + "c" +
                           std::to_string(k);
            component.two_theta_deg = core_component.two_theta_deg;
            component.height = core_component.height;
            component.fwhm_deg = core_component.fwhm_deg;
            component.area = core_component.area;
            component.parameter_source = core_component.parameter_source;
            // Надёжность и причина — из ядра: оно помечает компоненты с
            // вырожденной ковариационной матрицей и перекрывающиеся вклады.
            component.reliable = !core_component.ambiguous;
            component.reliability_reason = core_component.ambiguity_reason;
            const SpectralLine* line = nearestSpectralLine(source, core_component);
            if (line != nullptr) {
                component.reflection_id = line->reflection_id;
                component.spectral_component = line->spectral_component;
                component.spectral_ratio = line->ratio;
                component.phase_id = line->phase_id;
                component.hkl = line->hkl;
            }
            // Неопределённость площади берётся из ядра: она нужна только
            // для суммарной площади группы, в контракт она не входит.
            area_uncertainty += std::fabs(core_component.area_sigma);
            const double weight = std::fabs(core_component.area);
            weighted_center += core_component.two_theta_deg * weight;
            weight_sum += weight;
            const double half = 0.5 * std::fabs(core_component.fwhm_deg);
            const double from = core_component.two_theta_deg - half;
            const double to = core_component.two_theta_deg + half;
            if (k == 0) {
                left = from;
                right = to;
            } else {
                left = std::min(left, from);
                right = std::max(right, to);
            }
            group.components.push_back(component);
        }
        const double center = (weight_sum > 0.0)
                                  ? weighted_center / weight_sum
                                  : components[cluster.front()].two_theta_deg;

        // --- наблюдаемые свойства группы ---------------------------------
        // Наблюдаемый максимум — тот, что ядро нашёл по I_smooth: его поло-
        // жение, высота и ширина. Если ни один пик не попал в охват группы,
        // берётся максимум сигнала за вычетом фона в её пределах.
        double observed_center = center;
        double observed_intensity = 0.0;
        double observed_fwhm = 0.0;
        bool peak_found = false;
        double best_distance = 0.0;
        for (const xrd::Peak& peak : source.peaks) {
            if (peak.two_theta_deg < left || peak.two_theta_deg > right) continue;
            const double distance = std::fabs(peak.two_theta_deg - center);
            if (!peak_found || distance < best_distance) {
                peak_found = true;
                best_distance = distance;
                observed_center = peak.two_theta_deg;
                observed_intensity = peak.intensity;
                observed_fwhm = peak.fwhm_deg;
            }
        }
        if (!peak_found) {
            // Пика нет: максимум сигнала за вычетом фона в охвате группы.
            double best = -std::numeric_limits<double>::infinity();
            for (std::size_t i = 0; i < source.x.size(); ++i) {
                if (source.x[i] < left || source.x[i] > right) continue;
                if (i >= source.corrected.size()) continue;
                if (source.corrected[i] > best) {
                    best = source.corrected[i];
                    observed_center = source.x[i];
                    observed_intensity = source.corrected[i];
                }
            }
            if (!std::isfinite(best)) observed_intensity = 0.0;
            observed_fwhm = std::max(right - left, kMinGroupWidthDeg);
        }
        group.two_theta_deg = observed_center;
        group.intensity = observed_intensity;
        group.fwhm_deg = observed_fwhm;

        // --- точки группы на полной сетке ----------------------------------
        for (std::size_t i = 0; i < source.x.size(); ++i) {
            if (source.x[i] < left || source.x[i] > right) continue;
            group.points.push_back(i);
        }
        if (!group.points.empty()) {
            group.first_point = group.points.front();
            group.last_point = group.points.back();
        }

        // --- решение по группе --------------------------------------------
        group.chosen_model = (group.components.size() > 1) ? "extended" : "single";
        bool ambiguous = false;
        std::string ambiguity_reason;
        double total_area = 0.0;
        for (const GroupComponentView& component : group.components) {
            if (!component.reliable) {
                ambiguous = true;
                if (!component.reliability_reason.empty()) {
                    if (!ambiguity_reason.empty()) ambiguity_reason += "; ";
                    ambiguity_reason += component.reliability_reason;
                }
            }
            total_area += component.area;
        }
        group.total_area = total_area;
        group.total_area_uncertainty = area_uncertainty;
        group.ambiguous = ambiguous;
        group.ambiguity_reason = ambiguity_reason;
        if (ambiguous) {
            // Форма сложнее одиночной, но индивидуальные параметры неодно-
            // значны: альтернатива — одиночная компонента (третий случай
            // контракта).
            group.alternative_model = "single";
            group.decision_reason =
                "форма сложнее одиночной, но индивидуальные параметры "
                "неоднозначны: " +
                (ambiguity_reason.empty()
                     ? std::string("причина не указана ядром")
                     : ambiguity_reason);
        } else if (group.components.size() > 1) {
            group.decision_reason =
                "наблюдаемый максимум 2θ = " + numberText(group.two_theta_deg, 3) +
                "° описывается несколькими компонентами (" +
                std::to_string(group.components.size()) +
                "): перекрывающиеся вклады различимы и устойчивы";
        } else {
            group.decision_reason =
                "данных достаточно для одной компоненты: максимум 2θ = " +
                numberText(group.two_theta_deg, 3) + "° описывается одной " +
                "компонентой (FWHM = " + numberText(group.fwhm_deg, 3) +
                "°, площадь = " + numberText(group.total_area, 1) + ")";
        }
        groups.push_back(group);
    }
    return groups;
}

}  // namespace xrdqt
