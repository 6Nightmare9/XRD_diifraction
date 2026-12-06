#include "xrd/ranking.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace xrd {
namespace ranking {
namespace {

// --- вспомогательные функции ранжирования (перенесены из engine.cpp) -------
//
// Перенос выполнен без изменения формул: значения, пороги и формулировки
// причин те же, что и до переноса.

/// Допуск сопоставления линии с пиком (°) — как analyze.position_tolerance_deg.
constexpr double kMatchToleranceDeg = 0.06;
/// Минимальная дистанция между соседними пиками (°).
constexpr double kMinPeakDistanceDeg = 0.3;
/// Окно поиска ближайшего пика для линии эталона без совпадения (°).
constexpr double kNearPeakWindowDeg = 0.5;
/// Окно скользящей медианы для оценки фона (°).
constexpr double kBaselineWindowDeg = 0.5;

/// Наблюдаемый пик: положение, высота над фоном и (для пиков состояния)
/// ширина — по ней допуск сопоставления расширяется, как в окне.
struct ObservedPeak {
    double two_theta = 0.0;
    double intensity = 0.0;   ///< высота над фоном
    double fwhm_deg = 0.0;    ///< ширина пика (0 — ширина неизвестна)
};

/// Устойчивая оценка шума по первым разностям (MAD).
double estimateNoiseLevel(const std::vector<double>& y) {
    if (y.size() < 3) return 0.0;
    std::vector<double> diffs;
    diffs.reserve(y.size() - 1);
    for (std::size_t i = 0; i + 1 < y.size(); ++i) diffs.push_back(y[i + 1] - y[i]);
    std::sort(diffs.begin(), diffs.end());
    const double median = diffs[diffs.size() / 2];
    std::vector<double> deviations;
    deviations.reserve(diffs.size());
    for (double v : diffs) deviations.push_back(std::abs(v - median));
    std::sort(deviations.begin(), deviations.end());
    const double mad = deviations[deviations.size() / 2];
    return 1.4826 * mad / std::sqrt(2.0);
}

/// Скользящая медиана — устойчивая оценка фона.
std::vector<double> rollingMedian(const std::vector<double>& y, int half_window) {
    const std::size_t n = y.size();
    std::vector<double> out(n, 0.0);
    std::vector<double> buffer;
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t lo = (i > static_cast<std::size_t>(half_window))
                                   ? i - static_cast<std::size_t>(half_window) : 0;
        std::size_t hi = i + static_cast<std::size_t>(half_window);
        if (hi >= n) hi = n - 1;
        buffer.assign(y.begin() + static_cast<std::ptrdiff_t>(lo),
                      y.begin() + static_cast<std::ptrdiff_t>(hi) + 1);
        const std::size_t mid = buffer.size() / 2;
        std::nth_element(buffer.begin(), buffer.begin() + static_cast<std::ptrdiff_t>(mid),
                         buffer.end());
        out[i] = buffer[mid];
    }
    return out;
}

/// Обнаружение пиков над оценкой фона (локальный максимум + высота + значимость).
std::vector<ObservedPeak> detectObservedPeaks(const std::vector<double>& x,
                                               const std::vector<double>& y,
                                               double noise,
                                               double min_distance_deg) {
    const std::size_t n = x.size();
    std::vector<ObservedPeak> peaks;
    if (n < 5) return peaks;
    double step = 0.01;
    if (n > 1) {
        std::vector<double> steps;
        steps.reserve(n - 1);
        for (std::size_t i = 0; i + 1 < n; ++i) steps.push_back(x[i + 1] - x[i]);
        std::sort(steps.begin(), steps.end());
        step = steps[steps.size() / 2];
        if (!(step > 0.0)) step = 0.01;
    }
    const int half_window = std::max(3, static_cast<int>(std::lround(kBaselineWindowDeg / step)));
    const std::vector<double> baseline = rollingMedian(y, half_window);
    std::vector<double> signal(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) signal[i] = y[i] - baseline[i];
    const double threshold = 4.0 * noise;
    for (std::size_t i = 2; i + 2 < n; ++i) {
        if (!(signal[i] >= signal[i - 1] && signal[i] > signal[i + 1])) continue;
        if (signal[i] <= threshold) continue;
        double left_min = signal[i];
        double right_min = signal[i];
        for (std::size_t j = i; j-- > 0;) {
            left_min = std::min(left_min, signal[j]);
            if (signal[j] <= 0.0) break;
        }
        for (std::size_t j = i + 1; j < n; ++j) {
            right_min = std::min(right_min, signal[j]);
            if (signal[j] <= 0.0) break;
        }
        const double prominence = signal[i] - std::max(left_min, right_min);
        if (prominence <= threshold) continue;
        peaks.push_back(ObservedPeak{x[i], signal[i], 0.0});
    }
    // слияние близких пиков: остаётся самый сильный
    std::vector<ObservedPeak> merged;
    for (const ObservedPeak& peak : peaks) {
        if (!merged.empty() && peak.two_theta - merged.back().two_theta < min_distance_deg) {
            if (peak.intensity > merged.back().intensity) merged.back() = peak;
            continue;
        }
        merged.push_back(peak);
    }
    return merged;
}

/// Эталонные линии фазы: одна запись на hkl (компоненты спектра — внутри).
struct PhaseLine {
    Hkl hkl;
    std::vector<double> two_thetas;
    double rel_intensity = 1.0;
};

std::vector<PhaseLine> phaseLines(const ReferencePhase& phase,
                                   const std::vector<SpectrumComponent>& spectrum) {
    std::vector<PhaseLine> lines;
    for (std::size_t i = 0; i < phase.hkl.size(); ++i) {
        const double d = dSpacing(phase.system, phase.cell, phase.hkl[i]);
        PhaseLine line;
        line.hkl = phase.hkl[i];
        line.rel_intensity = (i < phase.reference_intensities.size())
                                 ? phase.reference_intensities[i]
                                 : 1.0;
        for (const SpectrumComponent& comp : spectrum) {
            double tt = 0.0;
            if (!twoThetaBragg(d, comp.wavelength_A, tt)) continue;
            line.two_thetas.push_back(tt);
        }
        if (!line.two_thetas.empty()) lines.push_back(line);
    }
    return lines;
}

/// Индекс ближайшего наблюдаемого пика к линии (или -1).
///
/// Допуск не меньше половины ширины пика: широкий пик (в том числе заданный
/// вручную) сопоставляется с линией шире. Для пиков, найденных по сигналу,
/// ширина неизвестна (0) — допуск остаётся постоянным.
int matchPeak(const std::vector<ObservedPeak>& peaks, const PhaseLine& line,
                  double* observed_two_theta = nullptr,
                  double* theoretical_two_theta = nullptr,
                  double* deviation_deg = nullptr) {
    int best = -1;
    double best_distance = 0.0;
    double best_observed = 0.0;
    double best_theoretical = 0.0;
    for (double tt : line.two_thetas) {
        for (std::size_t i = 0; i < peaks.size(); ++i) {
            const double distance = std::abs(peaks[i].two_theta - tt);
            const double tolerance = std::max(kMatchToleranceDeg, 0.5 * peaks[i].fwhm_deg);
            if (distance <= tolerance && (best < 0 || distance < best_distance)) {
                best = static_cast<int>(i);
                best_distance = distance;
                best_observed = peaks[i].two_theta;
                best_theoretical = tt;
            }
        }
    }
    if (observed_two_theta != nullptr) *observed_two_theta = best_observed;
    if (theoretical_two_theta != nullptr) *theoretical_two_theta = best_theoretical;
    if (deviation_deg != nullptr) *deviation_deg = best_distance;
    return best;
}

/// Расстояние от линии эталона до ближайшего наблюдаемого пика, °.
///
/// Отрицательное значение — рядом (в пределах kNearPeakWindowDeg) пиков нет.
/// Используется в карточке кандидата: для линии без совпадения показывается,
/// насколько далеко от неё ближайший пик.
double nearestPeakDistance(const std::vector<ObservedPeak>& peaks,
                           const std::vector<double>& two_thetas) {
    double best = -1.0;
    for (double tt : two_thetas) {
        for (const ObservedPeak& peak : peaks) {
            const double distance = std::abs(peak.two_theta - tt);
            if (distance > kNearPeakWindowDeg) continue;
            if (best < 0.0 || distance < best) best = distance;
        }
    }
    return best;
}

/// Отражение УТОЧНЁННОЙ модели: одна запись на hkl и компонент спектра.
///
/// Положение берётся из общего результата движка, поэтому в нём уже учтены
/// ячейка (уточнённая), спектр излучения и нулевой сдвиг. Компоненты
/// Kα1/Kα2 одного hkl различаются положением, но имеют общий
/// reflection_id — группировка компонентов сохраняется.
struct ModelLine {
    double two_theta = 0.0;            ///< положение с учётом ячейки, спектра и сдвига, ° 2θ
    double relative_intensity = 1.0;   ///< относительная интенсивность в модели
    double intensity = 0.0;            ///< площадь отражения в модели
    std::string phase_id;              ///< фаза-владелец
    Hkl hkl;
    std::string reflection_id;         ///< общий для компонентов спектра одного hkl
    std::string group_id;              ///< группа перекрытия в модели
};

/// Линии уточнённой модели по результату движка.
std::vector<ModelLine> modelLines(const RefineResult& result) {
    std::vector<ModelLine> lines;
    lines.reserve(result.reflections.size());
    for (const Reflection& refl : result.reflections) {
        ModelLine line;
        line.two_theta = refl.two_theta_deg;
        line.relative_intensity = refl.relative_intensity;
        line.intensity = refl.intensity;
        line.phase_id = refl.phase_id;
        line.hkl = refl.hkl;
        line.reflection_id = refl.reflection_id;
        line.group_id = refl.group_id;
        lines.push_back(line);
    }
    return lines;
}

/// Сопоставление линии модели с наблюдаемым пиком.
struct LineMatch {
    std::size_t line = 0;          ///< индекс линии в массиве линий
    int peak = -1;                 ///< индекс наблюдаемого пика (−1 — нет совпадения)
    double deviation = 0.0;        ///< |наблюдаемое − расчётное|, °
    double observed_two_theta = 0.0;
};

/// Сопоставление линий модели с наблюдаемыми пиками.
///
/// Для каждой линии ищется ближайший пик в пределах допуска. НЕСКОЛЬКО линий
/// могут сопоставиться с ОДНИМ и тем же пиком (перекрытие линий) — это
/// отдельный случай, поэтому дедупликация по пику выполняется позже и
/// явно: свидетельством считается РАЗНЫЙ пик.
std::vector<LineMatch> matchModelLines(const std::vector<ObservedPeak>& peaks,
                                        const std::vector<ModelLine>& lines) {
    std::vector<LineMatch> matches;
    matches.reserve(lines.size());
    for (std::size_t i = 0; i < lines.size(); ++i) {
        int best = -1;
        double best_distance = 0.0;
        for (std::size_t p = 0; p < peaks.size(); ++p) {
            const double distance = std::abs(peaks[p].two_theta - lines[i].two_theta);
            const double tolerance = std::max(kMatchToleranceDeg, 0.5 * peaks[p].fwhm_deg);
            if (distance <= tolerance && (best < 0 || distance < best_distance)) {
                best = static_cast<int>(p);
                best_distance = distance;
            }
        }
        if (best < 0) continue;
        LineMatch match;
        match.line = i;
        match.peak = best;
        match.deviation = best_distance;
        match.observed_two_theta = peaks[static_cast<std::size_t>(best)].two_theta;
        matches.push_back(match);
    }
    return matches;
}

/// Форматирование числа с запятой в качестве десятичного разделителя.
std::string formatNumber(double value, int precision) {
    std::ostringstream stream;
    stream.setf(std::ios::fixed);
    stream.precision(precision);
    stream << value;
    std::string text = stream.str();
    for (char& ch : text) {
        if (ch == '.') ch = ',';
    }
    return text;
}

/// Пики состояния: внешний список (найденные и ручные) или детектирование
/// по сигналу — тот же путь, что и до переноса.
std::vector<ObservedPeak> observedPeaksOf(const std::vector<double>& x,
                                           const std::vector<double>& y,
                                           const std::vector<double>* sigma,
                                           const std::vector<Peak>* peaks,
                                           const RefineConfig& cfg) {
    std::vector<ObservedPeak> out;
    if (peaks != nullptr && !peaks->empty()) {
        out.reserve(peaks->size());
        for (const Peak& peak : *peaks) {
            ObservedPeak item;
            item.two_theta = peak.two_theta_deg;
            item.intensity = (peak.intensity_corrected > 0.0) ? peak.intensity_corrected
                                                                : peak.intensity;
            item.fwhm_deg = peak.fwhm_deg;
            out.push_back(item);
        }
        return out;
    }
    double noise = 0.0;
    if (sigma != nullptr && sigma->size() == y.size()) {
        std::vector<double> sigmas = *sigma;
        std::sort(sigmas.begin(), sigmas.end());
        noise = sigmas[sigmas.size() / 2];
    } else {
        noise = estimateNoiseLevel(y);
    }
    (void)cfg;
    return detectObservedPeaks(x, y, noise, kMinPeakDistanceDeg);
}

/// Пики состояния по готовому FitInput.
std::vector<ObservedPeak> observedPeaksOf(const FitInput& input,
                                           const TrialOptions& options) {
    const std::vector<double>* sigma =
        (input.has_sigma && input.sigma.size() == input.y.size()) ? &input.sigma : nullptr;
    return observedPeaksOf(input.x, input.y, sigma, options.observed_peaks, input.config);
}

/// Сильные линии эталона (доля от максимальной интенсивности фазы).
bool isStrongLine(double rel_intensity, double max_rel, double threshold) {
    return max_rel > 0.0 && rel_intensity / max_rel >= threshold;
}

/// Источник начальных значений параметров фазы.
std::string initialValuesSource(const ReferencePhase& phase) {
    if (phase.source.rfind("cif:", 0) == 0) {
        return "файл CIF: " + phase.source.substr(4);
    }
    if (!phase.source.empty()) return phase.source;
    return "не указан";
}

// --- наблюдаемые группы: единица независимого свидетельства ----------------
//
// Правило модуля: ОДИН НАБЛЮДАЕМЫЙ МАКСИМУМ — ОДНО НЕЗАВИСИМОЕ
// СВИДЕТЕЛЬСТВО. Разложение одного измеренного максимума на несколько
// модельных компонент (спектральная пара Kα1/Kα2 одного отражения,
// несколько перекрывающихся отражений) даёт одну группу и один голос:
// математическое разложение не создаёт второго голоса в пользу фазы.
//
// Обратное верно и тоже проверяется: одна и та же фаза, описанная РАЗНЫМИ
// измеренными максимумами, даёт несколько свидетельств.

/// Объединение множеств: группировка измеренных максимумов.
class DisjointSets {
public:
    /// Добавить элемент и вернуть его номер.
    std::size_t add() {
        parent_.push_back(parent_.size());
        return parent_.size() - 1;
    }
    /// Представитель множества (сжатие путей).
    std::size_t find(std::size_t node) {
        while (parent_[node] != node) {
            parent_[node] = parent_[parent_[node]];
            node = parent_[node];
        }
        return node;
    }
    /// Объединить два множества.
    void unite(std::size_t a, std::size_t b) {
        const std::size_t root_a = find(a);
        const std::size_t root_b = find(b);
        if (root_a == root_b) return;
        if (root_a < root_b) {
            parent_[root_b] = root_a;
        } else {
            parent_[root_a] = root_b;
        }
    }

private:
    std::vector<std::size_t> parent_;
};

/// Сопоставленная линия кандидата в терминах наблюдаемых групп.
struct GroupedLine {
    std::string reflection_id;   ///< общее для компонент спектра одного hkl
    Hkl hkl;
    int peak = -1;               ///< индекс наблюдаемого максимума (−1 — нет)
    double two_theta = 0.0;      ///< расчётное положение, ° 2θ
    double observed_two_theta = 0.0;  ///< положение наблюдаемого максимума
    bool explained_by_active = false;  ///< максимум объяснён активной фазой
    bool redistributed = false;  ///< максимум объяснён сдвинувшейся активной фазой
};

/// Происхождение группы по её составу.
std::string groupOrigin(int n_reflections, int n_components) {
    const bool spectral = n_components > n_reflections;
    const bool overlap = n_reflections > 1;
    if (spectral && overlap) return "mixed";
    if (spectral) return "spectral";
    if (overlap) return "overlap";
    return "measured";
}

/// Почему группа даёт ровно один голос (текст для отчёта).
std::string groupOriginReason(const std::string& origin, int n_components,
                               int n_reflections) {
    if (origin == "spectral") {
        return "спектральное разложение одного отражения на " +
               std::to_string(n_components) +
               " компоненты (Kα1/Kα2) — один измеренный максимум даёт один голос";
    }
    if (origin == "overlap") {
        return std::to_string(n_reflections) +
               " отражений в одном измеренном максимуме — один максимум даёт один голос";
    }
    if (origin == "mixed") {
        return "спектральное разложение и перекрытие отражений в одном "
               "измеренном максимуме — один максимум даёт один голос";
    }
    return "один измеренный максимум, одна модельная компонента — один голос";
}

/// Наблюдаемые группы по списку сопоставленных линий кандидата.
///
/// Группировка: максимумы, к которым отнесено ОДНО И ТО ЖЕ отражение
/// (спектральная пара Kα1/Kα2), образуют одну группу; несколько отражений,
/// попавших в один максимум, — тоже одна группа. Итог: один измеренный
/// максимум (или объединённый участок) — одна группа — один голос.
std::vector<ObservedGroupEvidence> buildGroups(const std::vector<GroupedLine>& lines) {
    std::vector<ObservedGroupEvidence> groups;
    if (lines.empty()) return groups;

    std::vector<int> peaks;
    peaks.reserve(lines.size());
    for (const GroupedLine& line : lines) {
        if (line.peak < 0) continue;
        peaks.push_back(line.peak);
    }
    std::sort(peaks.begin(), peaks.end());
    peaks.erase(std::unique(peaks.begin(), peaks.end()), peaks.end());

    DisjointSets sets;
    std::map<int, std::size_t> node_of_peak;
    for (int peak : peaks) node_of_peak[peak] = sets.add();

    // Одно отражение — один голос: несколько максимумов одного отражения
    // (спектральная пара) объединяются в одну группу.
    std::map<std::string, std::size_t> node_of_reflection;
    for (const GroupedLine& line : lines) {
        if (line.peak < 0) continue;
        const std::size_t node = node_of_peak[line.peak];
        const auto it = node_of_reflection.find(line.reflection_id);
        if (it == node_of_reflection.end()) {
            node_of_reflection[line.reflection_id] = node;
        } else {
            sets.unite(node, it->second);
        }
    }

    // Сбор групп по представителю объединения.
    std::map<std::size_t, std::size_t> group_of_root;
    std::vector<std::size_t> group_of_line(lines.size(), 0);
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (lines[i].peak < 0) continue;
        const std::size_t root = sets.find(node_of_peak[lines[i].peak]);
        auto it = group_of_root.find(root);
        if (it == group_of_root.end()) {
            it = group_of_root.emplace(root, groups.size()).first;
            groups.emplace_back();
            // Номер группы в порядке 2θ — иначе в отчёте все группы имели бы
            // индекс 0 и их нельзя было бы различать.
            groups.back().index = groups.size() - 1;
        }
        group_of_line[i] = it->second;
    }

    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (lines[i].peak < 0) continue;
        ObservedGroupEvidence& group = groups[group_of_line[i]];
        ++group.n_components;
        const std::string& reflection_id = lines[i].reflection_id;
        if (std::find(group.reflection_ids.begin(), group.reflection_ids.end(),
                      reflection_id) == group.reflection_ids.end()) {
            group.reflection_ids.push_back(reflection_id);
        }
        if (std::find(group.observed_peak_indices.begin(),
                      group.observed_peak_indices.end(),
                      lines[i].peak) == group.observed_peak_indices.end()) {
            group.observed_peak_indices.push_back(lines[i].peak);
        }
    }

    for (std::size_t g = 0; g < groups.size(); ++g) {
        ObservedGroupEvidence& group = groups[g];
        std::sort(group.observed_peak_indices.begin(), group.observed_peak_indices.end());
        group.n_reflections = static_cast<int>(group.reflection_ids.size());
        group.n_removed_votes = group.n_components - 1;
        group.origin = groupOrigin(group.n_reflections, group.n_components);
        group.origin_reason = groupOriginReason(group.origin, group.n_components,
                                                 group.n_reflections);
        // Центр и размах группы — по положениям измеренных максимумов.
        double min_observed = 0.0;
        double max_observed = 0.0;
        bool first = true;
        bool explained_by_active = false;
        bool redistributed = false;
        for (std::size_t i = 0; i < lines.size(); ++i) {
            if (lines[i].peak < 0) continue;
            if (group_of_line[i] != g) continue;
            if (first) {
                min_observed = lines[i].observed_two_theta;
                max_observed = lines[i].observed_two_theta;
                first = false;
            } else {
                min_observed = std::min(min_observed, lines[i].observed_two_theta);
                max_observed = std::max(max_observed, lines[i].observed_two_theta);
            }
            explained_by_active = explained_by_active || lines[i].explained_by_active;
            redistributed = redistributed || lines[i].redistributed;
        }
        group.two_theta_deg = 0.5 * (min_observed + max_observed);
        group.span_deg = max_observed - min_observed;
        // Новая группа — та, которую активная модель не объясняет ни до, ни
        // после совместного уточнения.
        if (explained_by_active) {
            group.is_new = false;
            group.status = redistributed ? "redistributed" : "explained_by_active";
        } else {
            group.is_new = true;
            group.status = "new";
        }
        group.vote = group.is_new ? 1.0 : 0.0;
    }
    // Группы нумеруются в порядке 2θ — так карточка читается как ход
    // графика, а не в порядке появления сопоставлений.
    std::sort(groups.begin(), groups.end(),
              [](const ObservedGroupEvidence& a, const ObservedGroupEvidence& b) {
                  if (a.two_theta_deg != b.two_theta_deg) {
                      return a.two_theta_deg < b.two_theta_deg;
                  }
                  return a.index < b.index;
              });
    for (std::size_t g = 0; g < groups.size(); ++g) {
        groups[g].index = g;
    }
    return groups;
}

/// Счётчики свидетельств по списку сопоставлений кандидата.
EvidenceCounters evidenceCountersInternal(const std::vector<MatchedRef>& matched_ref,
                                           const std::vector<std::vector<MatchedRef>>*
                                               all_matched) {
    EvidenceCounters counters;
    std::vector<GroupedLine> lines;
    lines.reserve(matched_ref.size());
    for (const MatchedRef& line : matched_ref) {
        GroupedLine item;
        item.reflection_id = line.reflection_id;
        item.hkl = line.hkl;
        item.peak = line.observed_peak_index;
        item.two_theta = line.two_theta_deg;
        item.observed_two_theta = line.observed_two_theta_deg;
        item.explained_by_active = line.overlap;
        item.redistributed = line.redistributed;
        lines.push_back(item);
    }
    counters.groups = buildGroups(lines);

    // Совпавшие кристаллографические отражения: спектральные компоненты
    // одного отражения считаются ОДНИМ отражением.
    std::set<std::string> distinct_hkl;
    for (const MatchedRef& line : matched_ref) {
        distinct_hkl.insert(std::to_string(line.hkl.h) + "," +
                             std::to_string(line.hkl.k) + "," +
                             std::to_string(line.hkl.l));
    }
    counters.n_matched_hkl = static_cast<int>(distinct_hkl.size());
    counters.n_observed_groups = static_cast<int>(counters.groups.size());
    for (const ObservedGroupEvidence& group : counters.groups) {
        if (group.is_new) ++counters.n_new_evidence;
        counters.n_spectral_duplicates += group.n_removed_votes;
    }

    // Разделение голоса группы между претендентами: один измеренный
    // максимум — один голос, и если его объясняют несколько кандидатов,
    // голос делится между ними (сумма голосов на группу = 1).
    if (all_matched == nullptr) {
        for (ObservedGroupEvidence& group : counters.groups) {
            counters.evidence_score += group.vote;
        }
        return counters;
    }
    std::map<int, std::set<std::size_t>> claimants_of_peak;
    for (std::size_t c = 0; c < all_matched->size(); ++c) {
        std::vector<GroupedLine> other_lines;
        other_lines.reserve((*all_matched)[c].size());
        for (const MatchedRef& line : (*all_matched)[c]) {
            GroupedLine item;
            item.reflection_id = line.reflection_id;
            item.hkl = line.hkl;
            item.peak = line.observed_peak_index;
            item.two_theta = line.two_theta_deg;
            item.observed_two_theta = line.observed_two_theta_deg;
            item.explained_by_active = line.overlap;
            item.redistributed = line.redistributed;
            other_lines.push_back(item);
        }
        for (const ObservedGroupEvidence& group : buildGroups(other_lines)) {
            if (!group.is_new) continue;
            for (int peak : group.observed_peak_indices) {
                claimants_of_peak[peak].insert(c);
            }
        }
    }
    for (ObservedGroupEvidence& group : counters.groups) {
        if (!group.is_new) continue;
        std::set<std::size_t> claimants;
        for (int peak : group.observed_peak_indices) {
            const auto it = claimants_of_peak.find(peak);
            if (it == claimants_of_peak.end()) continue;
            claimants.insert(it->second.begin(), it->second.end());
        }
        group.n_claimants = claimants.empty() ? 1 : static_cast<int>(claimants.size());
        group.is_shared = group.n_claimants > 1;
        group.vote = 1.0 / static_cast<double>(group.n_claimants);
        if (group.is_shared) ++counters.n_shared_groups;
        counters.evidence_score += group.vote;
    }
    return counters;
}

}  // namespace

EvidenceCounters evidenceCounters(const std::vector<MatchedRef>& matched_ref,
                                  const std::vector<std::vector<MatchedRef>>* all_matched) {
    return evidenceCountersInternal(matched_ref, all_matched);
}

std::vector<CandidateEvaluation> rankCandidates(const std::vector<double>& x,
                                                 const std::vector<double>& y,
                                                 const std::vector<ReferencePhase>& active,
                                                 const std::vector<ReferencePhase>& candidates,
                                                 const std::vector<SpectrumComponent>& spectrum,
                                                 const RefineConfig& cfg,
                                                 const std::vector<double>* sigma,
                                                 double min_delta_rwp_percent_points,
                                                 int min_exclusive_matches,
                                                 std::vector<std::vector<UnmatchedRef>>* unmatched_ref,
                                                 std::vector<std::vector<UnmatchedObs>>* unmatched_obs,
                                                 const TrialOptions& options,
                                                 double ambiguity_delta_rwp_percent_points) {
    std::vector<CandidateEvaluation> evaluations;
    std::vector<std::size_t> order;
    std::vector<std::vector<UnmatchedRef>> all_refs;
    std::vector<std::vector<UnmatchedObs>> all_obs;
    if (candidates.empty()) return evaluations;
    if (x.size() != y.size()) {
        throw std::invalid_argument("размеры массивов углов и интенсивностей не совпадают");
    }
    const std::size_t n = y.size();
    if (n < 5) return evaluations;

    // --- фон, вычтенный на предобработке (шкала R-факторов) -------------
    std::vector<double> background_offset(n, 0.0);
    if (options.background_offset != nullptr && options.background_offset->size() == n) {
        background_offset = *options.background_offset;
    }

    // --- веса: один набор для фоновой, активной и совместной моделей ---
    //
    // Схема весов разрешается ОДИН раз общим путём xrd::resolveWeights и
    // передаётся во все три расчёта Rwp (фон, активная модель, совместная
    // модель). Иначе улучшение Rwp сравнивало бы разные шкалы R-факторов.
    // Приоритет источников (явные веса → σ → счётчики → равные) — в
    // xrd::resolveWeights.
    const ResolvedWeights resolved_weights = resolveWeights(
        y, options.weights, sigma, &y, &background_offset, cfg);
    const std::vector<double> weights = resolved_weights.values;

    // --- наблюдаемые пики ---
    const std::vector<ObservedPeak> peaks =
        observedPeaksOf(x, y, sigma, options.observed_peaks, cfg);

    // --- активная смесь ---
    //
    // Исходные (входные) положения линий активных фаз нужны только для
    // ПРЕДВАРИТЕЛЬНОГО отбора: они показывают, какие линии вообще попадают
    // в измеряемый диапазон. Итоговое сопоставление делается по уточнённой
    // модели (см. ниже).

    // --- подгонка активных фаз (rwp_before) ---
    //
    // Результат этой подгонки нужен не только для Rwp: из него берутся
    // положения отражений УТОЧНЁННОЙ активной модели — это модель «до».
    double rwp_before = 0.0;
    bool have_before = false;
    RefineResult active_result;
    if (!active.empty()) {
        active_result =
            refinePattern(x, y, active, spectrum, cfg, sigma, options.background,
                          options.background_offset, nullptr, 1.0, &resolved_weights);
        rwp_before = active_result.metrics.Rwp;
        have_before = true;
    }
    const double rwp_base = backgroundOnlyRwp(x, y, weights, background_offset, cfg);

    // --- модель «до»: отражения уточнённой активной модели -------------
    //
    // Пики, которые объясняет активная модель «до», не могут быть
    // независимым свидетельством в пользу кандидата: активная фаза уже
    // объясняла этот пик.
    std::vector<bool> peak_explained_by_active_before(peaks.size(), false);
    if (have_before) {
        const std::vector<ModelLine> before_lines = modelLines(active_result);
        for (const LineMatch& match : matchModelLines(peaks, before_lines)) {
            peak_explained_by_active_before[static_cast<std::size_t>(match.peak)] = true;
        }
    }

    // --- пробная подгонка каждого кандидата ---
    for (const ReferencePhase& candidate : candidates) {
        CandidateEvaluation ev;
        ev.phase_id = candidate.phase_id;
        ev.status = "evaluated";
        ev.rwp_base = rwp_base;
        ev.rwp_before = have_before ? rwp_before : rwp_base;

        std::vector<UnmatchedRef> refs_local;
        std::vector<UnmatchedObs> obs_local;
        const std::vector<PhaseLine> all_lines = phaseLines(candidate, spectrum);
        std::vector<PhaseLine> visible;
        for (const PhaseLine& line : all_lines) {
            bool in_range = false;
            for (double tt : line.two_thetas) {
                if (tt >= x.front() && tt <= x.back()) in_range = true;
            }
            if (in_range) visible.push_back(line);
        }
        if (visible.empty()) {
            ev.status = "excluded";
            ev.exclusion_reason =
                "все отражения кандидата лежат вне измеряемого диапазона 2θ — "
                "сопоставление не выполнялось";
            ev.decision = "rejected";
            ev.decision_reason = ev.exclusion_reason;
            evaluations.push_back(ev);
            order.push_back(evaluations.size() - 1);
            all_refs.push_back(refs_local);
            all_obs.push_back(obs_local);
            continue;
        }

        bool already_active = false;
        for (const ReferencePhase& phase : active) {
            if (phase.phase_id == candidate.phase_id) already_active = true;
        }
        if (already_active) {
            // Фаза уже в активном наборе: повторная оценка не проводилась.
            ev.decision = "active";
            ev.decision_reason =
                "фаза уже включена в активный набор — повторная оценка не проводилась";
            ev.rwp_after = ev.rwp_before;
            ev.delta_rwp = 0.0;
            ev.delta_rwp_percent_points = 0.0;
            evaluations.push_back(ev);
            order.push_back(evaluations.size() - 1);
            all_refs.push_back(refs_local);
            all_obs.push_back(obs_local);
            continue;
        }

        std::vector<ReferencePhase> joint = active;
        joint.push_back(candidate);
        const RefineResult joint_result =
            refinePattern(x, y, joint, spectrum, cfg, sigma, options.background,
                          options.background_offset, nullptr, 1.0, &resolved_weights);
        ev.rwp_after = joint_result.metrics.Rwp;
        ev.rwp_before = have_before ? rwp_before : rwp_base;
        ev.delta_rwp = ev.rwp_before - ev.rwp_after;
        ev.delta_rwp_percent_points = 100.0 * ev.delta_rwp;

        // --- сопоставление с наблюдаемыми пиками по уточнённым моделям ---
        //
        // Подтверждающие линии берутся из общего результата движка:
        //   «до»   — отражения УТОЧНЁННОЙ активной модели;
        //   «после» — отражения СОВМЕСТНОЙ модели (активные фазы + кандидат).
        // Положения в них уже учли ячейку (уточнённую), спектр излучения и
        // нулевой сдвиг.
        //
        // ТРИ РАЗНЫЕ ВЕЛИЧИНЫ (по определению не сводятся друг к другу):
        //   (а) n_matched_reflections — совпавшие ТЕОРЕТИЧЕСКИЕ отражения
        //       (запись на hkl и компонент спектра): два hkl, попавшие в один
        //       пик, дают здесь 2;
        //   (б) n_matched_peaks — РАЗНЫЕ экспериментальные пики, с которыми
        //       эти отражения сопоставлены: для тех же двух hkl — 1;
        //   (в) n_newly_explained — РАЗНЫЕ пики, впервые объяснённые
        //       кандидатом относительно активной модели. Именно (в) —
        //       число независимых свидетельств, по которому принимается
        //       решение.
        const std::vector<ModelLine> after_lines = modelLines(joint_result);
        std::vector<ModelLine> candidate_lines;
        std::vector<ModelLine> active_lines_after;
        for (const ModelLine& line : after_lines) {
            if (line.phase_id == candidate.phase_id) {
                candidate_lines.push_back(line);
            } else {
                active_lines_after.push_back(line);
            }
        }
        const std::vector<LineMatch> candidate_matches =
            matchModelLines(peaks, candidate_lines);
        std::vector<bool> line_matched(candidate_lines.size(), false);
        std::vector<bool> peak_explained_by_candidate(peaks.size(), false);
        for (const LineMatch& match : candidate_matches) {
            line_matched[match.line] = true;
            peak_explained_by_candidate[static_cast<std::size_t>(match.peak)] = true;
        }
        std::vector<bool> peak_explained_by_active_after(peaks.size(), false);
        for (const LineMatch& match : matchModelLines(peaks, active_lines_after)) {
            peak_explained_by_active_after[static_cast<std::size_t>(match.peak)] = true;
        }
        // --- НАБЛЮДАЕМЫЕ ГРУППЫ: единица независимого свидетельства ---
        //
        // Один измеренный максимум — одно независимое свидетельство.
        //
        // Спектральная пара Kα1/Kα2 одного отражения и несколько отражений,
        // попавших в один максимум, дают ОДНУ группу и ОДИН голос:
        // математическое разложение максимума не создаёт второго голоса в
        // пользу фазы. Обратное верно: РАЗНЫЕ измеренные максимумы, описанные
        // одной и той же фазой, дают несколько свидетельств.
        //
        // Пик, объяснённый активной фазой «после», но не «до», — это
        // перераспределение: активная фаза сдвинулась на этот пик при
        // совместном уточнении. Само по себе такое совпадение независимым
        // свидетельством не является.
        std::vector<GroupedLine> grouped_lines;
        grouped_lines.reserve(candidate_matches.size());
        for (const LineMatch& match : candidate_matches) {
            const ModelLine& line = candidate_lines[match.line];
            GroupedLine item;
            item.reflection_id = line.reflection_id;
            item.hkl = line.hkl;
            item.peak = match.peak;
            item.two_theta = line.two_theta;
            item.observed_two_theta = match.observed_two_theta;
            const std::size_t peak = static_cast<std::size_t>(match.peak);
            item.explained_by_active = peak_explained_by_active_before[peak] ||
                                       peak_explained_by_active_after[peak];
            item.redistributed = peak_explained_by_active_after[peak] &&
                                 !peak_explained_by_active_before[peak];
            grouped_lines.push_back(item);
        }
        const std::vector<ObservedGroupEvidence> groups = buildGroups(grouped_lines);
        std::vector<bool> peak_is_evidence(peaks.size(), false);
        int n_evidence = 0;
        for (const ObservedGroupEvidence& group : groups) {
            if (!group.is_new) continue;
            ++n_evidence;
            for (int peak : group.observed_peak_indices) {
                if (peak < 0) continue;
                peak_is_evidence[static_cast<std::size_t>(peak)] = true;
            }
        }
        int n_candidate_peaks = 0;
        for (bool value : peak_explained_by_candidate) {
            if (value) ++n_candidate_peaks;
        }

        // Предварительный отбор (исходные положения): сколько линий эталона
        // кандидата попадает в измеренный диапазон и сколько из них сильные.
        double max_rel = 0.0;
        for (const PhaseLine& line : visible) max_rel = std::max(max_rel, line.rel_intensity);
        ev.n_expected_lines = static_cast<int>(visible.size());
        for (const PhaseLine& line : visible) {
            if (isStrongLine(line.rel_intensity, max_rel, cfg.output_threshold)) {
                ++ev.n_expected_strong_lines;
            }
        }

        std::vector<MatchedRef> matched_local;
        for (const LineMatch& match : candidate_matches) {
            const ModelLine& line = candidate_lines[match.line];
            const std::size_t peak = static_cast<std::size_t>(match.peak);
            MatchedRef item;
            item.hkl = line.hkl;
            item.two_theta_deg = line.two_theta;
            item.observed_two_theta_deg = match.observed_two_theta;
            item.deviation_deg = match.deviation;
            item.intensity = line.relative_intensity;
            item.phase_id = line.phase_id;
            item.reflection_id = line.reflection_id;
            item.group_id = line.group_id;
            item.observed_peak_index = match.peak;
            item.exclusive = peak_is_evidence[peak];
            item.overlap = peak_explained_by_active_before[peak] ||
                           peak_explained_by_active_after[peak];
            item.redistributed = peak_explained_by_active_after[peak] &&
                                 !peak_explained_by_active_before[peak];
            matched_local.push_back(item);
        }
        ev.matched_ref = matched_local;
        ev.n_matched_reflections = static_cast<int>(candidate_matches.size());
        ev.n_matched = ev.n_matched_reflections;
        ev.n_matched_peaks = n_candidate_peaks;
        ev.n_newly_explained = n_evidence;
        ev.n_exclusive = n_evidence;

        // Сильные линии эталона кандидата без наблюдаемого пика — из той же
        // уточнённой модели, что и совпавшие линии.
        double max_rel_model = 0.0;
        for (const ModelLine& line : candidate_lines) {
            max_rel_model = std::max(max_rel_model, line.relative_intensity);
        }
        for (std::size_t i = 0; i < candidate_lines.size(); ++i) {
            if (line_matched[i]) continue;
            if (!isStrongLine(candidate_lines[i].relative_intensity, max_rel_model,
                               cfg.output_threshold)) {
                continue;
            }
            UnmatchedRef ref;
            ref.hkl = candidate_lines[i].hkl;
            ref.two_theta_deg = candidate_lines[i].two_theta;
            ref.intensity = candidate_lines[i].relative_intensity;
            const std::vector<double> single{candidate_lines[i].two_theta};
            ref.deviation_deg = nearestPeakDistance(peaks, single);
            refs_local.push_back(ref);
        }
        ev.n_unmatched_ref = static_cast<int>(refs_local.size());
        for (std::size_t i = 0; i < peaks.size(); ++i) {
            if (!peak_explained_by_candidate[i] &&
                !peak_explained_by_active_before[i] &&
                !peak_explained_by_active_after[i]) {
                UnmatchedObs obs;
                obs.two_theta_deg = peaks[i].two_theta;
                obs.intensity = peaks[i].intensity;
                obs_local.push_back(obs);
            }
        }
        ev.n_unmatched_obs = static_cast<int>(obs_local.size());
        ev.name = candidate.name;
        ev.source = candidate.source;

        // --- решение ---
        //
        // Порог независимых свидетельств проверяется по (в) — числу РАЗНЫХ
        // пиков, впервые объяснённых кандидатом. Число совпавших отражений
        // (а) порогом не является: два hkl, попавшие в один пик, — это одно
        // свидетельство, а не два.
        const std::string improvement = formatNumber(ev.delta_rwp_percent_points, 2);
        const std::string threshold = formatNumber(min_delta_rwp_percent_points, 2);
        const std::string evidence_note =
            "разных новых наблюдаемых максимумов (групп), впервые объяснённых "
            "кандидатом, " +
            std::to_string(ev.n_newly_explained) + " (минимум " +
            std::to_string(min_exclusive_matches) + "); совпавших отражений " +
            std::to_string(ev.n_matched_reflections) + " сопоставлено с " +
            std::to_string(ev.n_matched_peaks) + " разными максимумами образца";
        if (ev.delta_rwp_percent_points < 0.0) {
            ev.decision = "rejected";
            ev.decision_reason = "совместная подгонка ухудшила Rwp на " + improvement +
                                 " п.п. — кандидат не подтверждается";
        } else if (ev.delta_rwp_percent_points < min_delta_rwp_percent_points) {
            ev.decision = "ambiguous";
            ev.decision_reason = "улучшение " + improvement + " п.п. ниже порога " +
                                 threshold + " п.п.";
        } else if (ev.n_newly_explained < min_exclusive_matches) {
            ev.decision = "ambiguous";
            ev.decision_reason =
                "улучшение " + improvement +
                " п.п. не подтверждено независимыми свидетельствами: " + evidence_note;
        } else {
            ev.decision = "recommended";
            ev.decision_reason = "улучшение " + improvement + " п.п. выше порога " +
                                 threshold + " п.п.; " + evidence_note;
        }
        evaluations.push_back(ev);
        order.push_back(evaluations.size() - 1);
        all_refs.push_back(refs_local);
        all_obs.push_back(obs_local);
    }

    // --- неоднозначность: неразличимые кандидаты ---
    //
    // Если два кандидата проходят пороги, но их улучшения Rwp различаются
    // меньше порога неразличимости, данные НЕ позволяют выбрать один из
    // них. Тогда оба получают решение «ambiguous» с указанием партнёра:
    // «recommended» наугад не выдаётся.
    std::vector<std::size_t> recommended;
    for (std::size_t i = 0; i < evaluations.size(); ++i) {
        if (evaluations[i].decision == "recommended") recommended.push_back(i);
    }
    for (std::size_t a = 0; a < recommended.size(); ++a) {
        for (std::size_t b = a + 1; b < recommended.size(); ++b) {
            const std::size_t i = recommended[a];
            const std::size_t j = recommended[b];
            const double difference = std::abs(evaluations[i].delta_rwp_percent_points -
                                               evaluations[j].delta_rwp_percent_points);
            if (difference > ambiguity_delta_rwp_percent_points) continue;
            for (const std::size_t pair_index : {i, j}) {
                const std::size_t other = (pair_index == i) ? j : i;
                CandidateEvaluation& item = evaluations[pair_index];
                item.decision = "ambiguous";
                item.ambiguous_with = evaluations[other].phase_id;
                std::ostringstream reason;
                reason << "неразличим с кандидатом " << evaluations[other].phase_id
                       << ": улучшения " << formatNumber(item.delta_rwp_percent_points, 2)
                       << " и "
                       << formatNumber(evaluations[other].delta_rwp_percent_points, 2)
                       << " п.п. различаются на " << formatNumber(difference, 2)
                       << " п.п. (порог неразличимости "
                       << formatNumber(ambiguity_delta_rwp_percent_points, 2)
                       << " п.п.) — данные не позволяют выбрать один из них";
                item.decision_reason = reason.str();
            }
        }
    }

    // --- сортировка: сначала приоритет решения, затем улучшение Rwp ---
    // Подтверждённые кандидаты идут выше неоднозначных и отклонённых, иначе
    // посторонний эталон с большим «улучшением» (полученным перераспределением
    // площади перекрывающихся линий) вытеснял бы истинную фазу из списка.
    auto decisionPriority = [](const std::string& decision) {
        if (decision == "recommended") return 0;
        if (decision == "active") return 1;
        if (decision == "ambiguous") return 2;
        return 3;
    };
    std::vector<std::size_t> sorted_order = order;
    std::stable_sort(sorted_order.begin(), sorted_order.end(),
                     [&evaluations, &decisionPriority](std::size_t a, std::size_t b) {
                         const int priority_a = decisionPriority(evaluations[a].decision);
                         const int priority_b = decisionPriority(evaluations[b].decision);
                         if (priority_a != priority_b) return priority_a < priority_b;
                         return evaluations[a].delta_rwp > evaluations[b].delta_rwp;
                     });
    std::vector<CandidateEvaluation> sorted;
    sorted.reserve(evaluations.size());
    std::vector<std::vector<UnmatchedRef>> refs_sorted;
    std::vector<std::vector<UnmatchedObs>> obs_sorted;
    for (std::size_t index : sorted_order) {
        sorted.push_back(evaluations[index]);
        refs_sorted.push_back(all_refs[index]);
        obs_sorted.push_back(all_obs[index]);
    }
    // Списки несоответствий приводятся к порядку отсортированного отчёта.
    if (unmatched_ref != nullptr) *unmatched_ref = refs_sorted;
    if (unmatched_obs != nullptr) *unmatched_obs = obs_sorted;
    return sorted;
}

RefineResult fit(const FitInput& input, const std::vector<ReferencePhase>& phases) {
    const std::vector<double>* sigma =
        (input.has_sigma && input.sigma.size() == input.y.size()) ? &input.sigma : nullptr;
    const std::vector<double>* background =
        (!input.background.empty() && input.background.size() == input.y.size())
            ? &input.background
            : nullptr;
    const std::vector<double>* background_offset =
        (!input.background_offset.empty() && input.background_offset.size() == input.y.size())
            ? &input.background_offset
            : nullptr;
    return refinePattern(input.x, input.y, phases, input.spectrum, input.config, sigma,
                         background, background_offset);
}

RankingSession rankWithFitInput(const FitInput& input,
                                 const std::vector<ReferencePhase>& active,
                                 const std::vector<ReferencePhase>& candidates,
                                 const RankingPolicy& policy,
                                 const RefineResult* active_fit) {
    RankingSession session;
    TrialOptions options;
    // Фон передаётся движку тем же способом, что и при итоговом уточнении,
    // поэтому Rwp пробной и итоговой подгонок считаются в одной шкале.
    if (!input.background.empty() && input.background.size() == input.y.size()) {
        options.background = &input.background;
    }
    if (!input.background_offset.empty() && input.background_offset.size() == input.y.size()) {
        options.background_offset = &input.background_offset;
    }
    if (!input.peaks.empty()) options.observed_peaks = &input.peaks;
    if (!input.weights.empty() && input.weights.size() == input.y.size()) {
        options.weights = &input.weights;
    }
    const std::vector<double>* sigma =
        (input.has_sigma && input.sigma.size() == input.y.size()) ? &input.sigma : nullptr;

    std::vector<std::vector<UnmatchedRef>> refs;
    std::vector<std::vector<UnmatchedObs>> obs;
    // Явное имя namespace: в xrd есть и переадресация с тем же списком
    // параметров, и без уточнения вызов стал бы неоднозначным.
    const std::vector<CandidateEvaluation> evaluations = ranking::rankCandidates(
        input.x, input.y, active, candidates, input.spectrum, input.config, sigma,
        policy.min_delta_rwp_percent_points, policy.min_exclusive_matches, &refs, &obs,
        options, policy.ambiguity_delta_rwp_percent_points);

    if (active_fit != nullptr) {
        session.has_active_fit = true;
        session.rwp_active = active_fit->metrics.Rwp;
    } else if (!active.empty() && !evaluations.empty()) {
        session.has_active_fit = true;
        session.rwp_active = evaluations.front().rwp_before;
    }
    if (!evaluations.empty()) session.rwp_base = evaluations.front().rwp_base;

    // Сопоставления всех кандидатов: нужны, чтобы разделить голос
    // одного измеренного максимума между претендентами (без двойного счёта).
    std::vector<std::vector<MatchedRef>> all_matched;
    all_matched.reserve(evaluations.size());
    for (const CandidateEvaluation& ev : evaluations) {
        all_matched.push_back(ev.matched_ref);
    }

    for (std::size_t i = 0; i < evaluations.size(); ++i) {
        const CandidateEvaluation& ev = evaluations[i];
        PhaseSuggestion suggestion;
        suggestion.phase_id = ev.phase_id;
        for (const ReferencePhase& candidate : candidates) {
            if (candidate.phase_id == ev.phase_id) {
                suggestion.name = candidate.name;
                suggestion.source = candidate.source;
                break;
            }
        }
        suggestion.decision = ev.decision;
        suggestion.decision_reason = ev.decision_reason;
        suggestion.exclusion_reason = ev.exclusion_reason;
        suggestion.rwp_before = ev.rwp_before;
        suggestion.rwp_after = ev.rwp_after;
        suggestion.delta_rwp = ev.delta_rwp;
        suggestion.delta_rwp_percent_points = ev.delta_rwp_percent_points;
        suggestion.rwp_base = ev.rwp_base;
        suggestion.n_matched = ev.n_matched;
        suggestion.n_matched_reflections = ev.n_matched_reflections;
        suggestion.n_matched_peaks = ev.n_matched_peaks;
        suggestion.n_exclusive = ev.n_exclusive;
        suggestion.n_newly_explained = ev.n_newly_explained;
        // Явный счёт по типам свидетельств: единица — наблюдаемая группа
        // (измеренный максимум), а не модельная компонента.
        const EvidenceCounters counters = evidenceCounters(ev.matched_ref, &all_matched);
        suggestion.n_matched_hkl = counters.n_matched_hkl;
        suggestion.n_observed_groups = counters.n_observed_groups;
        suggestion.n_new_evidence = counters.n_new_evidence;
        suggestion.n_spectral_duplicates = counters.n_spectral_duplicates;
        suggestion.n_shared_groups = counters.n_shared_groups;
        suggestion.evidence_score = counters.evidence_score;
        suggestion.groups = counters.groups;
        suggestion.n_expected_lines = ev.n_expected_lines;
        suggestion.n_expected_strong_lines = ev.n_expected_strong_lines;
        suggestion.n_unmatched_ref = ev.n_unmatched_ref;
        suggestion.n_unmatched_obs = ev.n_unmatched_obs;
        suggestion.matched_ref = ev.matched_ref;
        suggestion.ambiguous_with = ev.ambiguous_with;
        if (i < refs.size()) suggestion.unmatched_ref = refs[i];
        if (i < obs.size()) suggestion.unmatched_obs = obs[i];
        session.suggestions.push_back(suggestion);
    }

    // --- правило остановки ---
    {
        std::vector<CandidateEvaluation> evaluations;
        evaluations.reserve(session.suggestions.size());
        for (const PhaseSuggestion& suggestion : session.suggestions) {
            CandidateEvaluation ev;
            ev.phase_id = suggestion.phase_id;
            ev.decision = suggestion.decision;
            ev.delta_rwp_percent_points = suggestion.delta_rwp_percent_points;
            evaluations.push_back(ev);
        }
        const StopRule rule = stopRule(evaluations, policy);
        session.stop_rule = rule.text;
        session.has_recommended = rule.has_recommended;
    }
    return session;
}

StopRule stopRule(const std::vector<CandidateEvaluation>& evaluations,
                  const RankingPolicy& policy) {
    StopRule rule;
    std::ostringstream text;
    text << "правило остановки: кандидат добавляется, если (1) улучшение Rwp ≥ "
         << formatNumber(policy.min_delta_rwp_percent_points, 2)
         << " п.п., (2) улучшение положительно, (3) независимых свидетельств (разных "
         << "новых наблюдаемых максимумов — групп, впервые объяснённых кандидатом) ≥ "
         << policy.min_exclusive_matches
         << ", (4) кандидат не неразличим с другим (порог "
         << formatNumber(policy.ambiguity_delta_rwp_percent_points, 2) << " п.п.)";
    for (const CandidateEvaluation& ev : evaluations) {
        if (ev.decision == "recommended") {
            rule.has_recommended = true;
            break;
        }
    }
    if (!rule.has_recommended) {
        rule.reason =
            "ни один кандидат не проходит условия одновременно — подбор остановлен";
        text << "; " << rule.reason;
    }
    rule.text = text.str();
    return rule;
}

std::vector<PhaseProperties> phaseProperties(const FitInput& input,
                                              const std::vector<ReferencePhase>& active,
                                              const RefineResult& refinement,
                                              const std::vector<PhaseMassFraction>& masses) {
    std::vector<PhaseProperties> properties;
    if (active.empty()) return properties;
    TrialOptions options;
    if (!input.peaks.empty()) options.observed_peaks = &input.peaks;
    const std::vector<ObservedPeak> peaks = observedPeaksOf(input, options);

    // Что объясняют активные фазы (для счёта необъяснённых пиков).
    std::vector<bool> explained(peaks.size(), false);
    for (const ReferencePhase& phase : active) {
        const std::vector<PhaseLine> lines = phaseLines(phase, input.spectrum);
        for (const PhaseLine& line : lines) {
            const int index = matchPeak(peaks, line);
            if (index >= 0) explained[static_cast<std::size_t>(index)] = true;
        }
    }

    for (const ReferencePhase& phase : active) {
        PhaseProperties props;
        props.phase_id = phase.phase_id;
        props.name = phase.name;
        props.cell = phase.cell;
        for (const PhaseFit& fit : refinement.phases) {
            if (fit.phase_id == phase.phase_id) {
                props.cell = fit.cell;
                break;
            }
        }
        if (props.cell.a > 0.0 && props.cell.b > 0.0 && props.cell.c > 0.0) {
            props.cell_volume_A3 = cellVolume(phase.system, props.cell);
        }

        const std::vector<PhaseLine> lines = phaseLines(phase, input.spectrum);
        double max_rel = 0.0;
        for (const PhaseLine& line : lines) max_rel = std::max(max_rel, line.rel_intensity);
        for (const PhaseLine& line : lines) {
            // Определимость — доля СИЛЬНЫХ линий, объяснённых пиками образца,
            // поэтому в знаменателе и в числителе одни и те же линии.
            if (!isStrongLine(line.rel_intensity, max_rel, input.config.output_threshold)) continue;
            ++props.n_strong_lines;
            if (matchPeak(peaks, line) >= 0) ++props.n_matched;
        }
        if (props.n_strong_lines > 0) {
            props.quantifiable = static_cast<double>(props.n_matched) /
                                 static_cast<double>(props.n_strong_lines);
        }

        // Вклад фазы в профиль: доля площади её пиков.
        double phase_area = 0.0;
        double total_area = 0.0;
        for (const Reflection& reflection : refinement.reflections) {
            if (!(reflection.intensity > 0.0)) continue;
            total_area += reflection.intensity;
            if (reflection.phase_id == phase.phase_id) phase_area += reflection.intensity;
        }
        if (total_area > 0.0) {
            props.has_contribution = true;
            props.contribution_percent = 100.0 * phase_area / total_area;
        }

        for (const PhaseMassFraction& mass : masses) {
            if (mass.phase_id != phase.phase_id) continue;
            props.has_mass = mass.has_w;
            props.mass_percent = mass.w_percent;
            props.mass_status = mass.status;
            props.mass_reason = mass.reason;
        }

        // --- уточняемые параметры решётки, ограничения симметрии, начальные
        //     значения и устойчивость параметров ---
        // Ограничения симметрии берутся из ядра (xrd::cellSymmetryConstraints):
        // список ограничений единственный — и в отчёте, и в окне.
        props.symmetry_constraints = cellSymmetryConstraints(phase.system);
        props.initial_values_source = initialValuesSource(phase);
        props.cell_parameters = cellParameterNames(phase.system);
        bool cell_refined = false;
        for (const PhaseFit& fit : refinement.phases) {
            if (fit.phase_id != phase.phase_id) continue;
            cell_refined = (fit.cell_status == "refined");
            // Подробности по параметрам решётки (начало → конец, статус).
            props.cell_parameter_details = fit.cell_parameters;
            props.n_reflections = fit.n_reflections;
            props.n_refined_parameters = fit.n_refined_parameters;
            // Что уточнялось ДЕЙСТВИТЕЛЬНО — только по факту прогона, а не по
            // списку независимых параметров: параметр, зафиксированный
            // спецификацией фазы, уточнённым не был.
            props.refined_cell_parameters = fit.refined_parameters;
            props.symmetry_fixed_cell_parameters = fit.symmetry_fixed_parameters;
            props.user_fixed_cell_parameters = fit.user_fixed_parameters;
            props.phase_spec_fixed_cell_parameters = fit.phase_spec_fixed_parameters;
            break;
        }
        props.cell_refined = cell_refined;
        // Устойчивость: параметр ячейки определяется, только если у фазы есть
        // не менее двух независимых сильных линий в измеренном диапазоне.
        // Иначе подгонка ячейки неоднозначна, и такой параметр помечается.
        if (cell_refined && !props.refined_cell_parameters.empty()) {
            int n_strong_observed = 0;
            std::vector<double> observed_positions;
            for (const PhaseLine& line : lines) {
                if (!isStrongLine(line.rel_intensity, max_rel, input.config.output_threshold)) {
                    continue;
                }
                if (matchPeak(peaks, line) < 0) continue;
                ++n_strong_observed;
                for (double tt : line.two_thetas) observed_positions.push_back(tt);
            }
            if (n_strong_observed < 2) {
                props.unstable_parameters = props.refined_cell_parameters;
                props.unstable_reason =
                    "в измеренном диапазоне " + std::to_string(n_strong_observed) +
                    " сильных линий фазы (нужно не менее 2) — параметры ячейки "
                    "определяются неоднозначно";
                // Тот же вывод переносится в подробности по параметрам:
                // уточнявшийся параметр без достаточного числа линий не
                // считается определённым устойчиво.
                for (CellParameterResult& item : props.cell_parameter_details) {
                    if (item.status != "refined") continue;
                    item.status = "unstable";
                    item.reason = props.unstable_reason;
                }
            }
            // Параметр, упёршийся в границу оптимизатора, тоже неустойчив.
            for (const std::string& parameter : props.refined_cell_parameters) {
                const std::string suffix = ".cell." + parameter;
                bool at_bound = false;
                for (const std::string& bound : refinement.optimizer.parameters_at_bounds) {
                    if (bound.size() > suffix.size() &&
                        bound.compare(bound.size() - suffix.size(), suffix.size(), suffix) == 0) {
                        at_bound = true;
                        break;
                    }
                }
                if (!at_bound) continue;
                if (std::find(props.unstable_parameters.begin(),
                              props.unstable_parameters.end(),
                              parameter) == props.unstable_parameters.end()) {
                    props.unstable_parameters.push_back(parameter);
                }
                if (props.unstable_reason.empty()) {
                    props.unstable_reason = "параметр " + parameter +
                                            " упёрся в границу оптимизатора";
                }
            }
        }
        properties.push_back(props);
    }
    return properties;
}

SequentialResult refineActiveSet(const FitInput& input,
                                  const std::vector<ReferencePhase>& active,
                                  const std::vector<ReferencePhase>& candidates,
                                  const std::vector<PhaseMassFraction>& masses,
                                  const RankingPolicy& policy) {
    SequentialResult result;
    if (!active.empty()) {
        result.fit = fit(input, active);
        result.has_fit = true;
    }
    result.session = rankWithFitInput(input, active, candidates, policy,
                                       result.has_fit ? &result.fit : nullptr);
    result.properties = phaseProperties(input, active, result.fit, masses);
    return result;
}

}  // namespace ranking
}  // namespace xrd
