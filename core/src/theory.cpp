/**
 * @file theory.cpp
 * @brief Теоретический расчёт порошкового паттерна: по составу (формула +
 *        группа + ячейка) и по структуре (CIF или встроенный шаблон).
 *
 * Научные формулы не дублируются: расчёт опирается на общие модули ядра —
 *
 *   * core/src/reference.cpp    — parseFormula(), molarMass(), powderLines()
 *     (структурные факторы |F|², группировка семейств, интенсивности);
 *   * core/src/space_groups.cpp — операции симметрии (settingsFor(),
 *     operationsFor(), spaceGroupNumberFromSymbol());
 *   * core/src/crystal.cpp      — metricTensor(), dSpacingFromMetric();
 *   * core/src/scattering.cpp   — scatteringFactor() (Кромер–Манн);
 *   * core/src/profile.cpp      — twoThetaFromD() (закон Брэгга);
 *   * core/src/engine.cpp       — pseudoVoigt() (профиль, нормирован на площадь).
 *
 * Своя реализация есть только там, чего в ядре нет:
 *
 *   * проверка систематических погашений — строго по операциям группы, суммы
 *     фаз считаются точно в кольце Z[ζ₂₄] (как в эталонном Python-конвейере
 *     xrdtoolkit/symmetry.py; таблица операций — одна на ядро и эталон);
 *   * оценка интенсивностей по модели «средней структуры» (I ∝ m·Z·Σf²·LP) —
 *     для режима без координат атомов;
 *   * каноническая запись индексов семейства и сборка профиля/дублета.
 *
 * Эталонный Python-конвейер (xrdtoolkit/theory.py) остаётся проверочным:
 * значения совпадают в пределах округления.
 */

#include "xrd/theory.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <functional>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "xrd/cif.hpp"
#include "xrd/crystal.hpp"
#include "xrd/profile.hpp"
#include "xrd/reference.hpp"
#include "xrd/scattering.hpp"
#include "xrd/space_groups.hpp"

namespace xrd {
namespace {

// ---------------------------------------------------------------------------
// Константы
// ---------------------------------------------------------------------------

/// π.
constexpr double kPi = 3.14159265358979323846;
/// Градусы в радианы.
constexpr double kDeg2Rad = kPi / 180.0;
/// Общий знаменатель переносов операций симметрии (1/24 — International Tables).
constexpr int kDen = 24;
/// Отношение длин волн Cu Kα2 / Kα1 (1,54439 / 1,54184).
constexpr double kKalpha2Ratio = 1.54439 / 1.54184;
/// Относительный допуск группировки отражений с одинаковым d.
constexpr double kFamilyTolerance = 1e-6;
/// До какого l проверяются правила систематических погашений.
constexpr int kAbsenceProbe = 12;
/// Ограничение на индекс перебора в структурном режиме (защита от очень долгого счёта).
constexpr int kMaxIndexLimit = 64;
/// Допуск сравнения параметров ячейки, Å.
constexpr double kCellTolerance = 0.01;
/// Допуск сравнения составов (доля от общего числа атомов).
constexpr double kCompositionTolerance = 0.02;

// ---------------------------------------------------------------------------
// Кольцо Z[ζ₂₄]: базис фаз 24-го порядка
// ---------------------------------------------------------------------------

/// Базисный вектор кольца: 8 целых коэффициентов при 1, ζ, …, ζ⁷.
using Mono = std::array<int, 8>;

/// Степень ζ₂₄ в базисе кольца (x⁸ ≡ x⁴ − 1 по модулю Φ₂₄).
Mono monoPower(int e) {
    e %= kDen;
    if (e < 0) e += kDen;
    Mono vector{};
    if (e < 8) {
        vector[static_cast<std::size_t>(e)] = 1;
        return vector;
    }
    const Mono a = monoPower(e - 4);
    const Mono b = monoPower(e - 8);
    for (int i = 0; i < 8; ++i) {
        vector[static_cast<std::size_t>(i)] =
            a[static_cast<std::size_t>(i)] - b[static_cast<std::size_t>(i)];
    }
    return vector;
}

/// Таблица 24 базисных векторов.
const std::array<Mono, kDen>& monoTable() {
    static const std::array<Mono, kDen> table = [] {
        std::array<Mono, kDen> values{};
        for (int e = 0; e < kDen; ++e) {
            values[static_cast<std::size_t>(e)] = monoPower(e);
        }
        return values;
    }();
    return table;
}

// ---------------------------------------------------------------------------
// Систематические погашения: сумма фаз по орбитам операций
// ---------------------------------------------------------------------------

/// Разрешено ли отражение в данной группе.
///
/// Отражение систематически погашено тогда и только тогда, когда сумма фаз
/// равна нулю для **всех** орбит операций: только в этом случае структурный
/// фактор равен нулю при любом содержимом асимметричной единицы. Суммы фаз
/// считаются точно (корни из единицы порядка 24), поэтому «почти нулевая»
/// сумма не считается нулём.
bool reflectionAllowed(int h, int k, int l, const std::vector<SymOp>& ops) {
    if (h == 0 && k == 0 && l == 0) return false;
    const std::array<Mono, kDen>& mono = monoTable();
    std::map<std::array<int, 3>, Mono> buckets;
    for (const SymOp& op : ops) {
        const std::array<int, 3> image = {
            op.rot[0] * h + op.rot[3] * k + op.rot[6] * l,
            op.rot[1] * h + op.rot[4] * k + op.rot[7] * l,
            op.rot[2] * h + op.rot[5] * k + op.rot[8] * l};
        int t0 = static_cast<int>(std::lround(op.trans[0] * kDen)) % kDen;
        int t1 = static_cast<int>(std::lround(op.trans[1] * kDen)) % kDen;
        int t2 = static_cast<int>(std::lround(op.trans[2] * kDen)) % kDen;
        if (t0 < 0) t0 += kDen;
        if (t1 < 0) t1 += kDen;
        if (t2 < 0) t2 += kDen;
        const int phase = ((h * t0 + k * t1 + l * t2) % kDen + kDen) % kDen;
        Mono& sum = buckets[image];
        const Mono& basis = mono[static_cast<std::size_t>(phase)];
        for (int i = 0; i < 8; ++i) {
            sum[static_cast<std::size_t>(i)] += basis[static_cast<std::size_t>(i)];
        }
    }
    for (const auto& bucket : buckets) {
        for (int i = 0; i < 8; ++i) {
            if (bucket.second[static_cast<std::size_t>(i)] != 0) return true;
        }
    }
    return false;
}

/// Правило погашений для одной зоны (например «00l» или «hhl»).
///
/// Правило выводится из операций группы: перебираются l от 1 до
/// kAbsenceProbe и устанавливается модуль, которому должны быть кратны
/// разрешённые l.
std::string zoneRule(const std::vector<SymOp>& ops, int h, int k, const std::string& name) {
    std::vector<int> allowed;
    for (int l = 1; l <= kAbsenceProbe; ++l) {
        if (reflectionAllowed(h, k, l, ops)) allowed.push_back(l);
    }
    if (allowed.empty()) return name + ": отражения погашены полностью";
    if (allowed.size() == static_cast<std::size_t>(kAbsenceProbe)) {
        return name + ": без ограничений";
    }
    const int modulus = allowed.front();
    bool regular = modulus > 1;
    for (int l = 1; l <= kAbsenceProbe && regular; ++l) {
        const bool is_allowed =
            std::find(allowed.begin(), allowed.end(), l) != allowed.end();
        if (is_allowed != (l % modulus == 0)) regular = false;
    }
    if (regular) {
        return name + ": l = " + std::to_string(modulus) + "n";
    }
    std::ostringstream text;
    text << name << ": разрешены l =";
    for (std::size_t i = 0; i < allowed.size(); ++i) {
        text << (i == 0 ? " " : ", ") << allowed[i];
    }
    return text.str();
}

/// Человекочитаемые условия погашений группы (по операциям симметрии).
std::vector<std::string> absenceRules(const std::vector<SymOp>& ops) {
    std::vector<std::string> rules;
    rules.push_back(zoneRule(ops, 0, 0, "00l"));
    rules.push_back(zoneRule(ops, 1, 1, "hhl"));
    rules.push_back(zoneRule(ops, 1, -1, "h-hl"));
    return rules;
}

// ---------------------------------------------------------------------------
// Каноническая запись индексов
// ---------------------------------------------------------------------------

/// Все перестановки тройки (без повторов).
void permutations(const std::array<int, 3>& values,
                  std::vector<std::array<int, 3>>& out) {
    const int a = values[0], b = values[1], c = values[2];
    out.push_back({a, b, c});
    out.push_back({a, c, b});
    out.push_back({b, a, c});
    out.push_back({b, c, a});
    out.push_back({c, a, b});
    out.push_back({c, b, a});
}

/// Приводит индексы к общепринятой записи семейства.
///
/// Преобразования сохраняют межплоскостное расстояние, поэтому кратность
/// семейства не меняется. Правила те же, что в эталонном конвейере
/// (xrdtoolkit/theory.py).
Hkl canonicalHkl(const Hkl& input, CrystalSystem system) {
    const std::array<int, 3> raw = {input.h, input.k, input.l};
    const int h = std::abs(input.h);
    const int k = std::abs(input.k);
    const int l = std::abs(input.l);
    switch (system) {
        case CrystalSystem::Cubic: {
            std::array<int, 3> sorted = {h, k, l};
            std::sort(sorted.begin(), sorted.end(), std::greater<int>());
            return Hkl{sorted[0], sorted[1], sorted[2]};
        }
        case CrystalSystem::Tetragonal:
            return Hkl{std::max(h, k), std::min(h, k), l};
        case CrystalSystem::Orthorhombic:
            return Hkl{h, k, l};
        case CrystalSystem::Rhombohedral: {
            std::vector<std::array<int, 3>> options;
            permutations(raw, options);
            bool found = false;
            std::array<int, 3> best = raw;
            for (const std::array<int, 3>& candidate : options) {
                for (const int sign : {1, -1}) {
                    const std::array<int, 3> option = {sign * candidate[0], sign * candidate[1],
                                                      sign * candidate[2]};
                    if (option[0] < 0 || (option[0] == 0 && option[1] < 0)) continue;
                    if (!found || option > best) {
                        best = option;
                        found = true;
                    }
                }
            }
            return Hkl{best[0], best[1], best[2]};
        }
        case CrystalSystem::Hexagonal: {
            // Шесть поворотов в плоскости (h, k) сохраняют d в гексагональной ячейке.
            const std::array<std::array<int, 2>, 6> rotations = {
                std::array<int, 2>{raw[0], raw[1]},
                std::array<int, 2>{-raw[1], raw[0] + raw[1]},
                std::array<int, 2>{-raw[0] - raw[1], raw[0]},
                std::array<int, 2>{-raw[0], -raw[1]},
                std::array<int, 2>{raw[1], -raw[0] - raw[1]},
                std::array<int, 2>{raw[0] + raw[1], -raw[0]}};
            std::vector<std::array<int, 2>> preferred;
            for (const std::array<int, 2>& item : rotations) {
                if (item[0] > 0 && item[1] >= 0) preferred.push_back(item);
            }
            if (preferred.empty()) {
                for (const std::array<int, 2>& item : rotations) {
                    if (item[0] >= 0 && item[1] > 0) preferred.push_back(item);
                }
            }
            if (preferred.empty()) preferred.assign(rotations.begin(), rotations.end());
            std::array<int, 2> best = preferred.front();
            for (const std::array<int, 2>& item : preferred) {
                if (item < best) best = item;
            }
            return Hkl{best[0], best[1], std::abs(raw[2])};
        }
        case CrystalSystem::Monoclinic:
        case CrystalSystem::Triclinic: {
            for (int i = 0; i < 3; ++i) {
                if (raw[static_cast<std::size_t>(i)] != 0) {
                    if (raw[static_cast<std::size_t>(i)] > 0) {
                        return Hkl{raw[0], raw[1], raw[2]};
                    }
                    return Hkl{-raw[0], -raw[1], -raw[2]};
                }
            }
            return Hkl{raw[0], raw[1], raw[2]};
        }
    }
    return Hkl{raw[0], raw[1], raw[2]};
}

/// Канонический индекс одной линии (по индексу, заданному ядром).
///
/// Для гексагональной установки одно d-семейство может содержать две орбиты
/// (h, k) и (k, h); выбирается форма с h ≥ k — как в International Tables.
Hkl canonicalLineHkl(const Hkl& hkl, CrystalSystem system) {
    const Hkl direct = canonicalHkl(hkl, system);
    if (system != CrystalSystem::Hexagonal) return direct;
    const Hkl swapped = canonicalHkl(Hkl{hkl.k, hkl.h, hkl.l}, system);
    if (swapped.h > direct.h ||
        (swapped.h == direct.h && (swapped.k > direct.k || (swapped.k == direct.k && swapped.l > direct.l)))) {
        return swapped;
    }
    return direct;
}

/// Канонический представитель семейства отражений.
///
/// В гексагональной установке семейство по d может содержать две орбиты
/// (h, k) и (k, h) — например (210) и (120). Представителем выбирается форма
/// с h ≥ k, как в International Tables; в остальных системах семейство даёт
/// один и тот же канонический индекс, поэтому берётся первая форма.
Hkl canonicalFamilyHkl(const std::vector<Hkl>& members, CrystalSystem system) {
    Hkl best = canonicalHkl(members.front(), system);
    if (system != CrystalSystem::Hexagonal) return best;
    for (const Hkl& member : members) {
        const Hkl item = canonicalHkl(member, system);
        if (item.h > best.h ||
            (item.h == best.h && (item.k > best.k || (item.k == best.k && item.l > best.l)))) {
            best = item;
        }
    }
    return best;
}

// ---------------------------------------------------------------------------
// Индексные границы, метрика и профиль
// ---------------------------------------------------------------------------

/// Границы индексов по осям для отражений с d ≥ d_min.
///
/// Максимум |h_i| по эллипсу hᵀG⁻¹h ≤ 1/d_min² равен sqrt(G_ii)/d_min.
std::array<int, 3> indexLimits(const Cell& cell, CrystalSystem system, double d_min) {
    double g[3][3];
    metricTensor(system, cell, g);
    std::array<int, 3> limits = {1, 1, 1};
    for (int i = 0; i < 3; ++i) {
        const double value = std::sqrt(g[i][i]) / d_min;
        const int limit = static_cast<int>(std::floor(value));
        limits[static_cast<std::size_t>(i)] = std::max(1, limit);
    }
    return limits;
}

/// Фактор Лоренца–поляризации для порошковой линии.
///
/// Та же формутура, что в core/src/reference.cpp: (1 + cos²2θ)/(sin²θ·cosθ).
double lorentzPolarization(double theta_rad) {
    const double sin_theta = std::sin(theta_rad);
    const double cos_theta = std::cos(theta_rad);
    if (sin_theta <= 0.0 || cos_theta <= 0.0) return 0.0;
    return (1.0 + std::cos(2.0 * theta_rad) * std::cos(2.0 * theta_rad)) /
           (sin_theta * sin_theta * cos_theta);
}

/// Оценка интенсивности по модели «средней структуры»: I ∝ m·Z·Σf²·LP.
double estimateIntensity(const std::map<std::string, double>& counts, int multiplicity,
                         double z, double d_A, double wavelength) {
    if (!(d_A > 0.0)) return 0.0;
    const double s = 1.0 / (2.0 * d_A);
    double sum_f2 = 0.0;
    for (const auto& item : counts) {
        const double factor = scatteringFactor(item.first, s);
        sum_f2 += item.second * factor * factor;
    }
    double two_theta = 0.0;
    if (!twoThetaFromD(d_A, wavelength, two_theta)) return 0.0;
    const double lp = lorentzPolarization(0.5 * two_theta * kDeg2Rad);
    return multiplicity * z * sum_f2 * lp;
}

// ---------------------------------------------------------------------------
// Работа с формулами и группами
// ---------------------------------------------------------------------------

/// Сведения о пространственной группе.
struct GroupInfo {
    int number = 0;
    int setting = 0;
    std::string symbol;
    std::string label;
    std::string centering;
};

/// Определяет группу по номеру или символу.
bool resolveGroup(const std::string& text, GroupInfo& out, std::string& error) {
    std::string trimmed;
    for (const char ch : text) {
        if (!std::isspace(static_cast<unsigned char>(ch))) trimmed.push_back(ch);
    }
    if (trimmed.empty()) {
        error = "не указана пространственная группа (номер 1…230 или символ, например 194 или P6_3/mmc)";
        return false;
    }
    bool numeric = true;
    for (const char ch : trimmed) {
        if (!std::isdigit(static_cast<unsigned char>(ch))) {
            numeric = false;
            break;
        }
    }
    if (numeric) {
        const int number = std::atoi(trimmed.c_str());
        const std::vector<SpaceGroupSetting>& settings = settingsFor(number);
        if (settings.empty()) {
            error = "неизвестная пространственная группа: " + trimmed + " (допустимо 1…230)";
            return false;
        }
        out.number = number;
        out.setting = 0;
        out.symbol = settings.front().hm;
        out.label = settings.front().label;
        out.centering = settings.front().centering;
        return true;
    }
    int number = 0;
    int setting = 0;
    if (!spaceGroupNumberFromSymbol(trimmed, number, setting)) {
        error = "неизвестный символ пространственной группы: «" + text +
                "» (укажите номер 1…230 или символ, например 194 или P6_3/mmc)";
        return false;
    }
    const std::vector<SpaceGroupSetting>& settings = settingsFor(number);
    if (settings.empty() || static_cast<std::size_t>(setting) >= settings.size()) {
        error = "неизвестный символ пространственной группы: «" + text + "»";
        return false;
    }
    out.number = number;
    out.setting = setting;
    out.symbol = settings[static_cast<std::size_t>(setting)].hm;
    out.label = settings[static_cast<std::size_t>(setting)].label;
    out.centering = settings[static_cast<std::size_t>(setting)].centering;
    return true;
}

/// Строит ячейку по параметрам запроса (a и c) для заданной группы.
///
/// Симметрия определяет часть параметров сама: в гексагональной установке
/// b = a, α = β = 90°, γ = 120°; в тетрагональной b = a; в кубической
/// a = b = c. Для систем, где симметрия не определяет ячейку по паре (a, c),
/// нужен CIF — об этом сообщается явно.
bool cellFromRequest(int number, double a, double c, Cell& cell,
                     CrystalSystem& system, std::string& error) {
    const std::string name = crystalSystemNameByNumber(number);
    cell = Cell{};
    cell.alpha = 90.0;
    cell.beta = 90.0;
    cell.gamma = 90.0;
    if (name == "cubic") {
        if (!(a > 0.0)) {
            error = "для кубической группы задайте параметр ячейки a";
            return false;
        }
        cell.a = a;
        cell.b = a;
        cell.c = a;
    } else if (name == "tetragonal") {
        if (!(a > 0.0) || !(c > 0.0)) {
            error = "для тетрагональной группы задайте параметры ячейки a и c";
            return false;
        }
        cell.a = a;
        cell.b = a;
        cell.c = c;
    } else if (name == "hexagonal" || name == "trigonal") {
        if (!(a > 0.0) || !(c > 0.0)) {
            error = "для гексагональной группы задайте параметры ячейки a и c";
            return false;
        }
        cell.a = a;
        cell.b = a;
        cell.c = c;
        cell.gamma = 120.0;
    } else {
        error = "для системы «" + name +
                "» параметров (a, c) недостаточно: нужны все параметры решётки — "
                "задайте структуру файлом CIF";
        return false;
    }
    system = crystalSystemFor(number, cell);
    return true;
}

/// Число в тексте: до четырёх знаков после запятой, без хвостовых нулей.
std::string formatCount(double value) {
    std::ostringstream text;
    text << std::fixed << std::setprecision(4) << value;
    std::string out = text.str();
    while (!out.empty() && out.back() == '0') out.pop_back();
    if (!out.empty() && out.back() == '.') out.pop_back();
    return out;
}

/// Формула состава в виде «Co2.165 Fe15.835 O27 Sr1».
std::string formatCounts(const std::map<std::string, double>& counts) {
    std::ostringstream text;
    bool first = true;
    for (const auto& item : counts) {
        if (!first) text << " ";
        first = false;
        text << item.first << formatCount(item.second);
    }
    return text.str();
}

/// Сравнивает составы по относительным долям атомов (Z не нужен).
///
/// @return true, если составы согласуются (в пределах kCompositionTolerance)
bool sameComposition(const std::map<std::string, double>& a,
                     const std::map<std::string, double>& b,
                     std::string& detail) {
    double total_a = 0.0;
    double total_b = 0.0;
    for (const auto& item : a) total_a += item.second;
    for (const auto& item : b) total_b += item.second;
    if (total_a <= 0 || total_b <= 0) return true;
    std::set<std::string> elements;
    for (const auto& item : a) elements.insert(item.first);
    for (const auto& item : b) elements.insert(item.first);
    bool equal = true;
    std::ostringstream text;
    bool first = true;
    for (const std::string& element : elements) {
        const auto it_a = a.find(element);
        const auto it_b = b.find(element);
        const double share_a = (it_a == a.end()) ? 0.0
                                                 : static_cast<double>(it_a->second) / total_a;
        const double share_b = (it_b == b.end()) ? 0.0
                                                 : static_cast<double>(it_b->second) / total_b;
        const double difference = std::abs(share_a - share_b);
        if (difference > kCompositionTolerance) {
            equal = false;
            if (!first) text << ", ";
            first = false;
            text << element << ": " << formatCount(it_a == a.end() ? 0.0 : it_a->second)
                 << " против " << formatCount(it_b == b.end() ? 0.0 : it_b->second);
        }
    }
    if (!equal) detail = text.str();
    return equal;
}

// ---------------------------------------------------------------------------
// Встроенные шаблоны структур
// ---------------------------------------------------------------------------

/// Позиция атома в шаблоне структуры.
struct TemplateSite {
    std::string label;
    std::string element;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    double occupancy = 1.0;
    double b_iso = 0.0;
    std::string note;
};

/// Шаблон структуры: ячейка, группа, состав и позиции атомов.
struct StructureTemplate {
    std::string key;
    std::string title;
    std::string formula;
    int number = 0;
    Cell cell;
    int z = 0;
    std::vector<TemplateSite> sites;
    std::vector<std::string> provenance;
};

/// W-гексаферрит SrCo₂Fe₁₆O₂₇ (P6₃/mmc).
///
/// Ячейка и координаты — публикация: Mączka M. et al., IUCrJ 6 (2019) 1151,
/// «Structure and magnetic properties of W-type hexaferrites», табл. S4 (ячейка
/// и изотропные B) и табл. S5 (координаты) для образца SrCo₂Fe₁₆O₂₇.
///
/// Принятые допущения (перечислены пользователю):
///   * Sr — на позиции 2b (0, 0, 1/4);
///   * Co — на позиции 6g oct(S–S) с долей 2/3, остальная доля 6g — Fe;
///   * позиция 4f ½bi(R) занята наполовину (2 Fe на ячейку);
///   * температурные факторы изотропные: B(Sr) = 0,86 Å², B(Fe/Me) = 0,242 Å²,
///     B(O) = 0,368 Å².
const StructureTemplate& wHexaferriteTemplate() {
    static const StructureTemplate tmpl = [] {
        StructureTemplate item;
        item.key = "w_hexaferrite";
        item.title = "W-гексаферрит SrCo2Fe16O27 (P6_3/mmc, № 194)";
        item.formula = "SrCo2Fe16O27";
        item.number = 194;
        item.cell = Cell{5.8946, 5.8946, 32.7411, 90.0, 90.0, 120.0};
        item.z = 2;
        item.sites = {
            {"Sr1", "Sr", 0.0, 0.0, 0.25, 1.0, 0.86, "2b — Sr"},
            {"Fe1", "Fe", 1.0 / 3.0, 2.0 / 3.0, 0.74568, 0.5, 0.242,
             "4f ½bi(R) — занятость 1/2, только Fe"},
            {"Fe2", "Fe", 1.0 / 3.0, 2.0 / 3.0, -0.07422, 1.0, 0.242, "4f oct(S)"},
            {"Co1", "Co", 0.5, 0.0, 0.0, 2.0 / 3.0, 0.242, "6g oct(S–S) — доля Co"},
            {"Fe3", "Fe", 0.5, 0.0, 0.0, 1.0 / 3.0, 0.242, "6g oct(S–S) — доля Fe"},
            {"Fe4", "Fe", 0.0, 0.0, 0.05608, 1.0, 0.242, "4e tet(S)"},
            {"Fe5", "Fe", 1.0 / 3.0, 2.0 / 3.0, 0.09304, 1.0, 0.242, "4f tet(S)"},
            {"Fe6", "Fe", 1.0 / 3.0, 2.0 / 3.0, 0.20840, 1.0, 0.242, "4f oct(R)"},
            {"Fe7", "Fe", 0.83536, 0.67068, 0.15114, 1.0, 0.242, "12k oct(R–S)"},
            {"O1", "O", 0.82515, 0.65040, 0.03663, 1.0, 0.368, "12k"},
            {"O2", "O", 1.0 / 3.0, 2.0 / 3.0, 0.03495, 1.0, 0.368, "4f"},
            {"O3", "O", 0.51082, 0.02152, 0.11088, 1.0, 0.368, "12k"},
            {"O4", "O", 0.0, 0.0, 0.11353, 1.0, 0.368, "4e"},
            {"O5", "O", 0.16317, 0.32632, 0.18000, 1.0, 0.368, "12k"},
            {"O6", "O", 1.0 / 3.0, 2.0 / 3.0, -0.18080, 1.0, 0.368, "4f"},
            {"O7", "O", 0.48320, 0.96651, 0.25, 1.0, 0.368, "6h"},
        };
        item.provenance = {
            "встроенный шаблон структуры «W-гексаферрит SrCo2Fe16O27»",
            "ячейка и координаты атомов: Mączka M. et al., IUCrJ 6 (2019) 1151 "
            "(табл. S4 — ячейка и изотропные B, табл. S5 — координаты), образец SrCo2Fe16O27",
        };
        return item;
    }();
    return tmpl;
}

/// Все встроенные шаблоны.
std::vector<const StructureTemplate*> allTemplates() {
    return {&wHexaferriteTemplate()};
}

/// Нормализует имя шаблона для сравнения.
std::string normalizeTemplateName(const std::string& text) {
    std::string out;
    for (const char ch : text) {
        const unsigned char uch = static_cast<unsigned char>(ch);
        if (std::isspace(uch) || ch == '_' || ch == '-' || ch == '.') continue;
        out.push_back(static_cast<char>(std::tolower(uch)));
    }
    return out;
}

/// Ищет шаблон по имени или по формуле.
const StructureTemplate* findTemplate(const std::string& name) {
    const std::string key = normalizeTemplateName(name);
    if (key.empty()) return nullptr;
    for (const StructureTemplate* item : allTemplates()) {
        if (normalizeTemplateName(item->key) == key) return item;
        if (normalizeTemplateName(item->title) == key) return item;
        if (normalizeTemplateName(item->formula) == key) return item;
    }
    return nullptr;
}

// ---------------------------------------------------------------------------
// Сборка результата
// ---------------------------------------------------------------------------

/// Линия теоретического паттерна до разбиения по компонентам излучения.
struct RawLine {
    Hkl hkl;
    double d_A = 0.0;
    double two_theta_deg = 0.0;
    double intensity = 0.0;
    int multiplicity = 1;
};

/// Собирает структуру шаблона (с подстановкой ячейки из запроса).
CifStructure structureFromTemplate(const StructureTemplate& tmpl, const Cell& cell) {
    CifStructure structure;
    structure.name = tmpl.title;
    structure.formula = tmpl.formula;
    structure.source = "шаблон: " + tmpl.key;
    structure.system = crystalSystemNameByNumber(tmpl.number);
    structure.geometry = crystalSystemFor(tmpl.number, cell);
    structure.space_group_number = tmpl.number;
    structure.has_space_group_number = true;
    structure.space_group_symbol = settingsFor(tmpl.number).front().hm;
    structure.z = tmpl.z;
    structure.has_z = true;
    structure.cell = cell;
    for (const TemplateSite& site : tmpl.sites) {
        CifAtom atom;
        atom.label = site.label;
        atom.element = site.element;
        atom.fx = site.x;
        atom.fy = site.y;
        atom.fz = site.z;
        atom.occupancy = site.occupancy;
        atom.has_b_iso = true;
        atom.b_iso = site.b_iso;
        structure.atoms.push_back(atom);
    }
    structure.symops = operationsFor(tmpl.number, 0);
    return structure;
}

/// Спектр излучения по запросу (внутренняя часть theorySpectrum).
///
/// Если в запросе задан готовый список компонент, он возвращается без
/// изменений: это «один источник излучения» для теории, поиска фаз и
/// уточнения. Иначе список собирается из wavelength_A / doublet /
/// doublet_ratio / wavelength2_A.
std::vector<SpectrumComponent> spectrumOfRequest(const TheoryRequest& request,
                                                 std::string& note) {
    std::vector<SpectrumComponent> out;
    if (!request.spectrum.empty()) {
        note = "излучение задано готовым списком компонент (" +
               std::to_string(request.spectrum.size()) +
               " компонент(ы)) — тот же спектр идёт в поиск фаз и уточнение";
        return request.spectrum;
    }
    SpectrumComponent primary;
    primary.wavelength_A = request.wavelength_A;
    primary.intensity_ratio = 1.0;
    primary.role = "primary";
    primary.source = "user";
    if (!request.doublet) {
        std::ostringstream text;
        text << "одночастотное излучение, λ = " << request.wavelength_A << " Å";
        note = text.str();
        out.push_back(primary);
        return out;
    }
    SpectrumComponent secondary = primary;
    secondary.wavelength_A = (request.wavelength2_A > 0.0)
                                 ? request.wavelength2_A
                                 : request.wavelength_A * kKalpha2Ratio;
    secondary.intensity_ratio = request.doublet_ratio;
    secondary.role = "secondary";
    std::ostringstream text;
    text << "дублет: λ₁ = " << primary.wavelength_A << " Å, λ₂ = "
         << secondary.wavelength_A << " Å, I(λ₂)/I(λ₁) = "
         << request.doublet_ratio
         << "; два положения одного отражения при общей площади";
    note = text.str();
    out.push_back(primary);
    out.push_back(secondary);
    return out;
}

/// Основная длина волны запроса (первая компонента спектра).
double primaryWavelengthOf(const TheoryRequest& request) {
    std::string note;
    const std::vector<SpectrumComponent> spectrum = spectrumOfRequest(request, note);
    if (spectrum.empty()) return request.wavelength_A;
    return spectrum.front().wavelength_A;
}

/// Разбивает линии по компонентам излучения и строит профиль.
///
/// Для дублета Kα1/Kα2 одно отражение даёт две записи с общей площадью:
/// интенсивности делятся в отношении компонент, сумма площадей равна
/// площади одиночной линии.
void buildReflections(const TheoryRequest& request, const std::vector<RawLine>& lines,
                      TheoryResult& result) {
    // Спектр запроса — тот же, что идёт в уточнение и в поиск фаз:
    // одно физическое отражение даёт по одной записи на КАЖДУЮ компоненту
    // излучения (для дублета — два положения одной линии при общей площади).
    std::string note;
    const std::vector<SpectrumComponent> spectrum = spectrumOfRequest(request, note);
    double ratio_sum = 0.0;
    for (const SpectrumComponent& component : spectrum) {
        ratio_sum += std::max(0.0, component.intensity_ratio);
    }
    if (!(ratio_sum > 0.0)) ratio_sum = 1.0;

    std::vector<TheoryReflection> reflections;
    reflections.reserve(lines.size() * spectrum.size());
    for (const RawLine& line : lines) {
        for (std::size_t c = 0; c < spectrum.size(); ++c) {
            double two_theta = 0.0;
            if (!twoThetaFromD(line.d_A, spectrum[c].wavelength_A, two_theta)) continue;
            const double share =
                std::max(0.0, spectrum[c].intensity_ratio) / ratio_sum;
            TheoryReflection item;
            item.h = line.hkl.h;
            item.k = line.hkl.k;
            item.l = line.hkl.l;
            item.d_A = line.d_A;
            item.two_theta_deg = two_theta;
            item.intensity = line.intensity * share;
            item.area = line.intensity * share;
            item.component = static_cast<int>(c);
            item.multiplicity = line.multiplicity;
            reflections.push_back(item);
        }
    }
    std::stable_sort(reflections.begin(), reflections.end(),
                     [](const TheoryReflection& a, const TheoryReflection& b) {
                         if (a.two_theta_deg != b.two_theta_deg) {
                             return a.two_theta_deg < b.two_theta_deg;
                         }
                         return a.component < b.component;
                     });
    result.reflections = std::move(reflections);

    // --- непрерывный профиль: псевдо-Войг с единичной площадью ---
    const double step = request.step_deg;
    const double from = request.two_theta_min_deg;
    const double to = request.two_theta_max_deg;
    const int count = static_cast<int>(std::floor((to - from) / step + 0.5)) + 1;
    result.two_theta_deg.clear();
    result.profile.clear();
    result.two_theta_deg.reserve(static_cast<std::size_t>(std::max(0, count)));
    result.profile.reserve(static_cast<std::size_t>(std::max(0, count)));
    for (int i = 0; i < count; ++i) {
        const double x = from + step * static_cast<double>(i);
        double y = 0.0;
        for (const TheoryReflection& line : result.reflections) {
            if (line.area <= 0.0) continue;
            y += line.area * pseudoVoigt(x, line.two_theta_deg, request.fwhm_deg, 0.5);
        }
        result.two_theta_deg.push_back(x);
        result.profile.push_back(y);
    }
}

/// Границы d по диапазону 2θ.
bool dRange(const TheoryRequest& request, double& d_min, double& d_max,
            std::string& error) {
    const double theta_max = 0.5 * request.two_theta_max_deg * kDeg2Rad;
    const double theta_min = 0.5 * request.two_theta_min_deg * kDeg2Rad;
    const double sin_max = std::sin(theta_max);
    const double sin_min = std::sin(theta_min);
    if (!(sin_max > 0.0)) {
        error = "неверный диапазон 2θ";
        return false;
    }
    const double lambda = primaryWavelengthOf(request);
    d_min = lambda / (2.0 * sin_max);
    if (!(sin_min > 0.0)) {
        error = "нижняя граница диапазона 2θ должна быть больше нуля";
        return false;
    }
    d_max = lambda / (2.0 * sin_min);
    return true;
}

// ---------------------------------------------------------------------------
// Режим 1: формула + группа + ячейка
// ---------------------------------------------------------------------------

void calculateFromFormula(const TheoryRequest& request, TheoryResult& result) {
    std::string error;
    if (request.formula.empty()) {
        result.error = "задайте химическую формулу";
        return;
    }
    std::map<std::string, double> counts;
    if (!parseFormula(request.formula, counts, error)) {
        result.error = error;
        return;
    }
    result.molar_mass = molarMass(request.formula);

    GroupInfo group;
    if (!resolveGroup(request.space_group, group, error)) {
        result.error = error;
        return;
    }
    result.space_group_number = group.number;
    result.space_group_symbol = group.symbol;
    result.space_group_label = group.label;
    result.centering = group.centering;

    Cell cell;
    CrystalSystem system = CrystalSystem::Cubic;
    if (!cellFromRequest(group.number, request.cell_a, request.cell_c, cell, system, error)) {
        result.error = error;
        return;
    }
    result.cell = cell;
    result.crystal_system = crystalSystemName(CrystalSystem(system));
    result.volume_A3 = cellVolume(system, cell);

    double d_min = 0.0;
    double d_max = 0.0;
    if (!dRange(request, d_min, d_max, error)) {
        result.error = error;
        return;
    }

    const std::vector<SymOp> ops = operationsFor(group.number, group.setting);
    if (ops.empty()) {
        result.error = "для группы " + std::to_string(group.number) + " нет операций симметрии";
        return;
    }

    double g[3][3];
    metricTensor(system, cell, g);
    const std::array<int, 3> limits = indexLimits(cell, system, d_min);

    struct Entry {
        Hkl hkl;
        double d = 0.0;
    };
    std::vector<Entry> allowed;
    std::vector<Entry> absent;
    for (int h = -limits[0]; h <= limits[0]; ++h) {
        for (int k = -limits[1]; k <= limits[1]; ++k) {
            for (int l = -limits[2]; l <= limits[2]; ++l) {
                if (h == 0 && k == 0 && l == 0) continue;
                const Hkl hkl{h, k, l};
                const double d = dSpacingFromMetric(g, hkl);
                if (!(d > 0.0)) continue;
                if (d > d_max || d < d_min) continue;
                if (reflectionAllowed(h, k, l, ops)) {
                    allowed.push_back({hkl, d});
                } else {
                    absent.push_back({hkl, d});
                }
            }
        }
    }

    // Группировка отражений с одинаковым d в семейства.
    struct Family {
        std::vector<Hkl> members;
        double d = 0.0;
        int multiplicity = 0;
    };
    auto groupFamilies = [](std::vector<Entry>& items) {
        std::vector<Family> families;
        std::stable_sort(items.begin(), items.end(),
                         [](const Entry& a, const Entry& b) { return a.d > b.d; });
        for (const Entry& item : items) {
            if (!families.empty() &&
                std::abs(families.back().d - item.d) <= kFamilyTolerance * families.back().d) {
                families.back().multiplicity += 1;
                families.back().members.push_back(item.hkl);
                continue;
            }
            Family family;
            family.d = item.d;
            family.multiplicity = 1;
            family.members.push_back(item.hkl);
            families.push_back(family);
        }
        return families;
    };
    const std::vector<Family> families = groupFamilies(allowed);
    const std::vector<Family> absent_families = groupFamilies(absent);

    // Оценка интенсивностей по модели «средней структуры».
    std::vector<RawLine> lines;
    lines.reserve(families.size());
    double strongest = 0.0;
    std::vector<double> weights;
    weights.reserve(families.size());
    for (const Family& family : families) {
        const double weight = estimateIntensity(counts, family.multiplicity, 1.0, family.d,
                                                primaryWavelengthOf(request));
        weights.push_back(weight);
        strongest = std::max(strongest, weight);
    }
    for (std::size_t i = 0; i < families.size(); ++i) {
        RawLine line;
        line.hkl = canonicalFamilyHkl(families[i].members, system);
        line.d_A = families[i].d;
        line.two_theta_deg = 0.0;
        if (!twoThetaFromD(families[i].d, primaryWavelengthOf(request),
                           line.two_theta_deg)) continue;
        line.intensity = (strongest > 0.0) ? weights[i] / strongest * 100.0 : 0.0;
        line.multiplicity = families[i].multiplicity;
        lines.push_back(line);
    }

    // Погашенные систематически семейства — отдельным списком.
    for (const Family& family : absent_families) {
        const Hkl hkl = canonicalFamilyHkl(family.members, system);
        TheoryReflection item;
        item.h = hkl.h;
        item.k = hkl.k;
        item.l = hkl.l;
        item.d_A = family.d;
        item.two_theta_deg = 0.0;
        twoThetaFromD(family.d, primaryWavelengthOf(request), item.two_theta_deg);
        item.intensity = 0.0;
        item.systematic_absent = true;
        item.multiplicity = family.multiplicity;
        result.absent_reflections.push_back(item);
    }
    std::sort(result.absent_reflections.begin(), result.absent_reflections.end(),
              [](const TheoryReflection& a, const TheoryReflection& b) {
                  return a.two_theta_deg < b.two_theta_deg;
              });

    buildReflections(request, lines, result);

    result.structure_provenance =
        "структура не задана: расчёт по формуле " + request.formula + ", группе " +
        std::to_string(group.number) + " (" + group.label + ") и ячейке a = " +
        std::to_string(request.cell_a) + " Å, c = " + std::to_string(request.cell_c) +
        " Å; интенсивности — оценка по модели «средней структуры»";
    result.assumptions.push_back(
        "интенсивности — оценка по модели «средней структуры» (I ∝ m·Z·Σf²·LP): "
        "координаты атомов не заданы, реальные значения могут отличаться в разы — "
        "для точных значений нужен CIF");
    result.assumptions.push_back(
        "Z = 1 (структура не задана): интенсивности нормированы на сильнейшую линию");
    result.assumptions.push_back(
        "погашения рассчитаны строго по операциям симметрии группы " +
        std::to_string(group.number));
    for (const std::string& rule : absenceRules(ops)) {
        result.assumptions.push_back("условие погашений: " + rule);
    }
    if (result.absent_reflections.size() > 0) {
        std::ostringstream text;
        text << "систематически погашено семейств в диапазоне: "
             << result.absent_reflections.size();
        result.assumptions.push_back(text.str());
    }
    result.ok = true;
}

// ---------------------------------------------------------------------------
// Режим 2: структура (CIF или шаблон)
// ---------------------------------------------------------------------------

/// Проверяет согласованность запроса со структурой из CIF.
void checkConsistency(const TheoryRequest& request, const CifStructure& structure,
                      TheoryResult& result) {
    if (!request.formula.empty()) {
        std::map<std::string, double> requested;
        std::map<std::string, double> actual;
        std::string error;
        const bool parsed_request = parseFormula(request.formula, requested, error);
        const bool parsed_actual = parseFormula(structure.formula, actual, error);
        if (parsed_request && parsed_actual) {
            std::string detail;
            if (!sameComposition(requested, actual, detail)) {
                result.warnings.push_back(
                    "состав CIF (" + formatCounts(actual) + ") не совпадает с формулой из "
                    "запроса (" + formatCounts(requested) + "): расхождение по " + detail +
                    "; расчёт выполнен по структуре CIF");
            }
        }
    }
    if (!request.space_group.empty()) {
        GroupInfo group;
        std::string error;
        if (resolveGroup(request.space_group, group, error)) {
            if (structure.has_space_group_number && group.number != structure.space_group_number) {
                result.warnings.push_back(
                    "в CIF группа " + std::to_string(structure.space_group_number) +
                    ", а в запросе " + std::to_string(group.number) +
                    " — расчёт выполнен по структуре CIF");
            }
        }
    }
    if (request.cell_a > 0.0 && structure.cell.a > 0.0 &&
        std::abs(request.cell_a - structure.cell.a) > kCellTolerance) {
        result.warnings.push_back(
            "в CIF a = " + std::to_string(structure.cell.a) + " Å, а в запросе " +
            std::to_string(request.cell_a) + " Å — расчёт выполнен по ячейке из CIF");
    }
    if (request.cell_c > 0.0 && structure.cell.c > 0.0 &&
        std::abs(request.cell_c - structure.cell.c) > kCellTolerance) {
        result.warnings.push_back(
            "в CIF c = " + std::to_string(structure.cell.c) + " Å, а в запросе " +
            std::to_string(request.cell_c) + " Å — расчёт выполнен по ячейке из CIF");
    }
}

/// Общий расчёт по структуре: линии ядра + профиль + происхождение модели.
void calculateFromStructure(const TheoryRequest& request, const CifStructure& structure,
                            const std::string& provenance, TheoryResult& result) {
    std::string error;
    if (structure.atoms.empty()) {
        result.error = "в структуре нет атомных позиций";
        return;
    }
    double d_min = 0.0;
    double d_max = 0.0;
    if (!dRange(request, d_min, d_max, error)) {
        result.error = error;
        return;
    }
    const std::array<int, 3> limits = indexLimits(structure.cell, structure.geometry, d_min);
    int limit = limits[0];
    for (const int value : limits) limit = std::max(limit, value);
    if (limit > kMaxIndexLimit) {
        result.warnings.push_back(
            "индекс перебора ограничен значением " + std::to_string(kMaxIndexLimit) +
            " (расчёт по очень большой ячейке): часть дальних отражений не учтена");
        limit = kMaxIndexLimit;
    }

    const std::vector<PowderLine> core_lines =
        powderLines(structure, primaryWavelengthOf(request), d_min, limit, true);
    if (core_lines.empty()) {
        result.error = "в заданном диапазоне 2θ не найдено ни одного отражения";
        return;
    }

    std::vector<RawLine> lines;
    lines.reserve(core_lines.size());
    for (const PowderLine& item : core_lines) {
        RawLine line;
        line.hkl = canonicalLineHkl(item.hkl, structure.geometry);
        line.d_A = item.d_A;
        line.two_theta_deg = item.two_theta_deg;
        line.intensity = item.intensity;
        line.multiplicity = item.multiplicity;
        lines.push_back(line);
    }
    std::stable_sort(lines.begin(), lines.end(),
                     [](const RawLine& a, const RawLine& b) {
                         return a.two_theta_deg < b.two_theta_deg;
                     });
    buildReflections(request, lines, result);

    result.space_group_number = structure.space_group_number;
    result.space_group_symbol = structure.space_group_symbol;
    result.crystal_system = crystalSystemName(structure.geometry);
    result.cell = structure.cell;
    result.volume_A3 = cellVolume(structure.geometry, structure.cell);
    result.molar_mass = structure.formula.empty() ? 0.0 : molarMass(structure.formula);
    result.z = structure.has_z ? structure.z : 0;

    std::ostringstream text;
    text << provenance;
    text << "; группа " << structure.space_group_number;
    if (!structure.space_group_symbol.empty()) text << " (" << structure.space_group_symbol << ")";
    text << ", ячейка a = " << structure.cell.a << " Å, c = " << structure.cell.c << " Å";
    if (structure.has_z) text << ", Z = " << structure.z;
    text << "; интенсивности рассчитаны по структуре: |F(hkl)|² с учётом симметрии, "
         << "заселённостей и изотропных тепловых факторов";
    bool has_b = false;
    for (const CifAtom& atom : structure.atoms) {
        if (atom.has_b_iso) {
            has_b = true;
            break;
        }
    }
    if (has_b) {
        text << "; поправка Дебая–Валлера учтена (изотропные B_iso из структуры)";
    } else {
        text << "; температурные факторы в структуре не заданы — поправка Дебая–Валлера "
             << "не учтена";
    }
    result.structure_provenance = text.str();
    result.assumptions.push_back(
        "интенсивности рассчитаны по структуре (|F|²·LP·m), а не оценены по модели "
        "«средней структуры»");
    result.assumptions.push_back(
        "погашения учтены автоматически: отражения с нулевым структурным фактором "
        "(систематические и случайные) не дают вклада");
    for (const std::string& note : structure.notes) {
        result.assumptions.push_back(note);
    }
    result.ok = true;
}

void calculateFromCif(const TheoryRequest& request, TheoryResult& result) {
    CifBlock block;
    std::string error;
    if (!readCif(request.cif_path, block, error)) {
        result.error = "не удалось прочитать CIF: " + error;
        return;
    }
    const CifStructure structure = structureFromCif(block, request.cif_path);
    if (structure.atoms.empty()) {
        result.error = "в файле CIF нет атомных позиций";
        return;
    }
    checkConsistency(request, structure, result);
    calculateFromStructure(request, structure,
                           "структура: файл CIF «" + request.cif_path + "»", result);
}

void calculateFromTemplate(const TheoryRequest& request, TheoryResult& result) {
    const StructureTemplate* tmpl = findTemplate(request.structure_template);
    if (tmpl == nullptr) {
        std::ostringstream text;
        text << "неизвестный шаблон структуры: «" << request.structure_template << "». ";
        text << "Доступные шаблоны:";
        for (const StructureTemplate* item : allTemplates()) {
            text << " " << item->key << " (" << item->title << ")";
        }
        result.error = text.str();
        return;
    }

    Cell cell = tmpl->cell;
    bool cell_overridden = false;
    if (request.cell_a > 0.0 || request.cell_c > 0.0) {
        if (request.cell_a > 0.0) {
            cell.a = request.cell_a;
            cell.b = request.cell_a;
        }
        if (request.cell_c > 0.0) cell.c = request.cell_c;
        cell_overridden = true;
    }

    if (!request.formula.empty()) {
        std::map<std::string, double> requested;
        std::map<std::string, double> actual;
        std::string error;
        const bool parsed_request = parseFormula(request.formula, requested, error);
        const bool parsed_actual = parseFormula(tmpl->formula, actual, error);
        if (parsed_request && parsed_actual) {
            std::string detail;
            if (!sameComposition(requested, actual, detail)) {
                result.warnings.push_back(
                    "шаблон «" + tmpl->key + "» описывает состав " + formatCounts(actual) +
                    ", а в запросе указана формула " + formatCounts(requested) +
                    " — расчёт выполнен по структуре шаблона");
            }
        }
    }
    if (!request.space_group.empty()) {
        GroupInfo group;
        std::string error;
        if (resolveGroup(request.space_group, group, error) && group.number != tmpl->number) {
            result.warnings.push_back(
                "шаблон «" + tmpl->key + "» задан для группы " + std::to_string(tmpl->number) +
                ", а в запросе " + std::to_string(group.number) +
                " — расчёт выполнен по структуре шаблона");
        }
    }

    const CifStructure structure = structureFromTemplate(*tmpl, cell);

    std::ostringstream provenance;
    provenance << "структура: ";
    for (const std::string& line : tmpl->provenance) {
        provenance << line << "; ";
    }
    provenance << "Z = " << tmpl->z << " (состав " << tmpl->formula << ")";
    if (cell_overridden) {
        provenance << "; ячейка заменена на параметры запроса: a = " << cell.a
                   << " Å, c = " << cell.c << " Å";
    } else {
        provenance << "; ячейка шаблона: a = " << cell.a << " Å, c = " << cell.c << " Å";
    }
    provenance << "; принятые позиции и заселённости:";
    for (const TemplateSite& site : tmpl->sites) {
        provenance << " " << site.label << " (" << site.element << ", " << site.note
                   << ", заселённость " << site.occupancy << ")";
    }
    provenance << "; не задано: магнитное упорядочение, анизотропные тепловые параметры, "
                  "параметры ДВ-подгонки";

    std::vector<std::string> assumptions;
    assumptions.push_back(
        "структура шаблона: координаты и ячейка взяты из публикации; Sr помещён на "
        "позицию 2b (0, 0, 1/4), Co принят на позиции 6g oct(S–S) с долей 2/3 "
        "(остальная доля 6g — Fe), позиция 4f ½bi(R) занята наполовину");
    assumptions.push_back(
        "тепловые факторы изотропные (из публикации): B(Sr) = 0,86 Å², "
        "B(Fe/Me) = 0,242 Å², B(O) = 0,368 Å²");
    assumptions.push_back(
        "магнитное упорядочение не учитывается: интенсивности — для ядерной структуры");
    assumptions.push_back(
        "для точных интенсивностей образца нужен собственный CIF (координаты, "
        "заселённости и тепловые факторы именно этого образца)");

    calculateFromStructure(request, structure, provenance.str(), result);
    for (const std::string& line : assumptions) result.assumptions.push_back(line);
}

}  // namespace

// ---------------------------------------------------------------------------
// Публичный API
// ---------------------------------------------------------------------------

TheoryResult calculateTheory(const TheoryRequest& request) {
    TheoryResult result;
    // Излучение проверяется как список компонент: одна и та же проверка
    // покрывает и готовый спектр, и режим «длина волны + опциональный
    // дублет». Значение по умолчанию не подставляется.
    std::string radiation_note;
    const std::vector<SpectrumComponent> spectrum = spectrumOfRequest(request, radiation_note);
    if (spectrum.empty()) {
        result.error = "не задано излучение: список компонент спектра пуст";
        return result;
    }
    double ratio_sum = 0.0;
    for (const SpectrumComponent& component : spectrum) {
        if (!(component.wavelength_A > 0.0)) {
            result.error = "длина волны должна быть больше нуля";
            return result;
        }
        if (component.intensity_ratio < 0.0) {
            result.error =
                "отношение интенсивностей компонент спектра не может быть отрицательным";
            return result;
        }
        ratio_sum += component.intensity_ratio;
    }
    if (!(ratio_sum > 0.0)) {
        result.error = "сумма отношений интенсивностей компонент спектра равна нулю";
        return result;
    }
    if (!(request.two_theta_max_deg > request.two_theta_min_deg)) {
        result.error = "верхняя граница диапазона 2θ должна быть больше нижней";
        return result;
    }
    if (!(request.two_theta_min_deg > 0.0)) {
        result.error = "нижняя граница диапазона 2θ должна быть больше нуля";
        return result;
    }
    if (!(request.two_theta_max_deg < 180.0)) {
        result.error = "верхняя граница диапазона 2θ должна быть меньше 180°";
        return result;
    }
    if (!(request.step_deg > 0.0)) {
        result.error = "шаг сетки должен быть больше нуля";
        return result;
    }
    if (!(request.fwhm_deg > 0.0)) {
        result.error = "ширина линии (FWHM) должна быть больше нуля";
        return result;
    }
    if (request.spectrum.empty() && request.doublet && !(request.doublet_ratio >= 0.0)) {
        result.error = "отношение интенсивностей компонент дублета не может быть отрицательным";
        return result;
    }

    result.spectrum = spectrum;
    result.radiation_note = radiation_note;
    result.wavelength_A = spectrum.front().wavelength_A;
    result.doublet_ratio = spectrum.size() > 1 ? spectrum[1].intensity_ratio : 0.0;
    result.wavelength2_A = spectrum.size() > 1 ? spectrum[1].wavelength_A : 0.0;
    result.assumptions.push_back("излучение: " + radiation_note);

    const bool has_cif = !request.cif_path.empty();
    const bool has_template = !request.structure_template.empty();
    if (has_cif && has_template) {
        result.warnings.push_back(
            "заданы и файл CIF, и шаблон структуры: использован файл CIF");
    }

    if (has_cif) {
        result.mode = "structure";
        calculateFromCif(request, result);
    } else if (has_template) {
        result.mode = "structure";
        calculateFromTemplate(request, result);
    } else {
        result.mode = "formula_group_cell";
        calculateFromFormula(request, result);
    }
    if (!result.ok && result.error.empty()) {
        result.error = "расчёт не выполнен";
    }
    return result;
}

std::vector<std::pair<std::string, std::string>> theoryStructureTemplates() {
    std::vector<std::pair<std::string, std::string>> items;
    for (const StructureTemplate* item : allTemplates()) {
        items.emplace_back(item->key, item->title);
    }
    return items;
}

std::vector<SpectrumComponent> theorySpectrum(const TheoryRequest& request,
                                               std::string& note) {
    return spectrumOfRequest(request, note);
}

}  // namespace xrd
