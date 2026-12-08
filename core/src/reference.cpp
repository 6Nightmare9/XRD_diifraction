/**
 * @file reference.cpp
 * @brief CIF → эталон: структурные факторы, линии, рассеивающие
 * характеристики фазы.
 *
 * Расчёт повторяет эталонный Python-конвейер:
 *   * xrdtoolkit/cif.py — powder_lines (линии для базы эталонов);
 *   * xrdtoolkit/scattering_factor.py — structure_lines и
 *     scattering_from_structure (коэффициент рассеяния, I/Ic).
 *
 * Отличия от эталонного кода, зафиксированные намеренно:
 *   * группировка отражений по d и выбор представителя семейства — как в
 *     эталоне (первое встреченное отражение).
 *
 * Массовый коэффициент поглощения μ/ρ (NIST XCOM) считает отдельный модуль
 * ядра — xrd/absorption.hpp; сам расчёт рассеивающих характеристик фазы
 * (I/Ic к корундуму) μ/ρ не требует.
 */

#include "xrd/reference.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <set>
#include <sstream>
#include <stdexcept>

#include "xrd/crystal.hpp"
#include "xrd/scattering.hpp"

namespace xrd {

namespace {

/// Градусы в радианы.
constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;
/// N_A в см³/моль (перевод объёма ячейки из Å³ в см³).
constexpr double kAvogadroCm3 = 0.602214076;
/// Допуск группировки отражений с одинаковым d, Å.
constexpr double kLineTolerance = 2e-3;
/// Порог отбрасывания отражений с пренебрежимо малым структурным фактором.
constexpr double kFactorFloor = 1e-6;

/// Допуск при сравнении составов ячейки: абсолютный (атомов на ячейку) и
/// относительный (доля от большего из двух значений).
///
/// Абсолютный допуск покрывает накопленную погрешность округления
/// заселённостей, записанных в CIF двумя-тремя знаками.
constexpr double kCompositionToleranceAbsolute = 0.25;
constexpr double kCompositionToleranceRelative = 0.01;

/// Символ безусловного разделителя частей формулы (после нормализации).
constexpr char kPartSeparator = '\x01';

/// Параметры ячейки эталонного корундума (Al₂O₃, R-3c, гексагональные оси).
const Cell kCorundumCell = {4.7607, 4.7607, 12.9943, 90.0, 90.0, 120.0};

/// Канонический знак индексов: первый ненулевой индекс — положительный.
/// Так индексируются линии в базе эталонов (xrdtoolkit/cif.py и
/// tools/build_reference_db_from_cod.py).
Hkl canonicalHkl(Hkl hkl) {
    const int values[3] = {hkl.h, hkl.k, hkl.l};
    for (int i = 0; i < 3; ++i) {
        if (values[i] != 0) {
            if (values[i] < 0) {
                hkl.h = -hkl.h;
                hkl.k = -hkl.k;
                hkl.l = -hkl.l;
            }
            break;
        }
    }
    return hkl;
}

/// Ключ семейства линий: отражения с одинаковым d попадают в одну линию.
long long lineKey(double d) {
    return static_cast<long long>(std::llround(d / kLineTolerance));
}

/// Фактор Лоренца–поляризации для порошковой линии.
double lorentzPolarization(double theta_rad) {
    const double sin_theta = std::sin(theta_rad);
    const double cos_theta = std::cos(theta_rad);
    if (sin_theta <= 0.0 || cos_theta <= 0.0) return 0.0;
    return (1.0 + std::cos(2.0 * theta_rad) * std::cos(2.0 * theta_rad)) /
           (sin_theta * sin_theta * cos_theta);
}

/// Температурный фактор T = exp(−B·s²).
double temperatureFactor(bool has_b, double b_iso, double s) {
    if (!has_b) return 1.0;
    return std::exp(-b_iso * s * s);
}

/// Совпадают ли позиция и уже сохранённая (с учётом периодичности).
bool sameSite(const AtomPosition& entry, double x, double y, double z, double tolerance) {
    const double values[3] = {x, y, z};
    const double saved[3] = {entry.x, entry.y, entry.z};
    for (int i = 0; i < 3; ++i) {
        double difference = std::abs(saved[i] - values[i]);
        difference = std::fmod(difference, 1.0);
        if (std::min(difference, 1.0 - difference) > tolerance) return false;
    }
    return true;
}

/// Расстояние между углами Брэгга в градусах (для проверок).
double twoTheta(double d, double wavelength) {
    const double sin_theta = wavelength / (2.0 * d);
    if (!(sin_theta > 0.0) || sin_theta >= 1.0) return 0.0;
    return 2.0 * std::asin(sin_theta) / kDeg2Rad;
}

/// Копия строки без пробелов по краям.
std::string trimCopy(const std::string& text) {
    std::size_t begin = 0;
    std::size_t end = text.size();
    while (begin < end && std::isspace(static_cast<unsigned char>(text[begin]))) ++begin;
    while (end > begin && std::isspace(static_cast<unsigned char>(text[end - 1]))) --end;
    return text.substr(begin, end - begin);
}

/// Читает число (целое или десятичное), стоящее в начале строки.
///
/// Десятичная точка читается вместе с дробной частью: «2.165» → 2,165.
/// @param text   строка
/// @param index  позиция, с которой начинается число
/// @param value  считанное значение (1, если цифр нет)
/// @return позиция за прочитанным числом
std::size_t readNumber(const std::string& text, std::size_t index, double& value) {
    value = 1.0;
    const std::size_t start = index;
    while (index < text.size() && std::isdigit(static_cast<unsigned char>(text[index]))) ++index;
    if (index == start) return index;
    double whole = std::stod(text.substr(start, index - start));
    if (index + 1 < text.size() && text[index] == '.' &&
        std::isdigit(static_cast<unsigned char>(text[index + 1]))) {
        ++index;
        const std::size_t fraction_start = index;
        while (index < text.size() && std::isdigit(static_cast<unsigned char>(text[index]))) ++index;
        const std::size_t digits = index - fraction_start;
        double fraction = std::stod(text.substr(fraction_start, digits));
        for (std::size_t i = 0; i < digits; ++i) fraction /= 10.0;
        whole += fraction;
    }
    value = whole;
    return index;
}

/// Роль точки в формуле.
enum class DotKind {
    Decimal,   ///< десятичная точка внутри числа
    Separator  ///< разделитель частей формулы (запись гидрата)
};

/// Глубина вложенных скобок перед позицией index.
std::size_t parenDepthBefore(const std::string& text, std::size_t index) {
    std::size_t depth = 0;
    for (std::size_t i = 0; i < index && i < text.size(); ++i) {
        if (text[i] == '(') ++depth;
        else if (text[i] == ')' && depth > 0) --depth;
    }
    return depth;
}

/// Число различных элементов в части формулы перед позицией index.
///
/// Учитываются элементы той части, в которой стоит точка: часть начинается
/// после последнего безусловного разделителя («·», «*», «–», «—»).
std::size_t distinctElementsBefore(const std::string& text, std::size_t index) {
    std::size_t start = 0;
    for (std::size_t i = index; i > 0; --i) {
        if (text[i - 1] == kPartSeparator) {
            start = i;
            break;
        }
    }
    std::set<std::string> elements;
    for (std::size_t i = start; i < index && i < text.size(); ++i) {
        if (!std::isupper(static_cast<unsigned char>(text[i]))) continue;
        std::string symbol(1, text[i]);
        if (i + 1 < text.size() && std::islower(static_cast<unsigned char>(text[i + 1]))) {
            symbol.push_back(text[i + 1]);
        }
        elements.insert(symbol);
    }
    return elements.size();
}

/// Разбирает группу формулы (объявлено раньше определения: проверка «вода»
/// использует тот же разбор, что и основной парсер).
bool parseGroup(const std::string& text, std::size_t& index,
                std::map<std::string, double>& counts, bool nested = false);

/// Похоже ли содержимое части формулы на воду (H2O или кратное ему).
///
/// Часть разбирается тем же parseGroup, поэтому точки внутри неё читаются
/// как десятичные, а рекурсии нет.
bool looksLikeWater(const std::string& part) {
    std::map<std::string, double> counts;
    std::size_t index = 0;
    if (!parseGroup(part, index, counts, true)) return false;
    for (std::size_t i = index; i < part.size(); ++i) {
        if (!std::isspace(static_cast<unsigned char>(part[i]))) return false;
    }
    if (counts.size() != 2) return false;
    const auto hydrogen = counts.find("H");
    const auto oxygen = counts.find("O");
    if (hydrogen == counts.end() || oxygen == counts.end()) return false;
    if (!(oxygen->second > 0.0)) return false;
    return std::abs(hydrogen->second - 2.0 * oxygen->second) < 1e-9;
}

/// Классифицирует точку формулы.
///
/// Правило (зафиксировано тестами formula_ascii_dot_rule,
/// formula_ascii_dot_is_space_independent, formula_hydrate_dot_multiplier,
/// formula_legacy_hydrate_needs_two_elements, formula_hydrate_dot_subrules,
/// formula_leading_zero_multiplier_is_decimal,
/// formula_zero_coefficients_are_dropped и
/// formula_coefficient_may_be_separated_by_space):
///   * точка внутри скобок — всегда десятичная: структура группы важнее;
///   * точка, после которой нет цифр, — разделитель частей формулы;
///   * точка перед ЦЕЛЫМ числом без ведущих нулей, за которым идёт вода
///     (состав ровно H2O), — разделитель частей: это legacy-запись гидрата
///     («CaSO4.2H2O»); при этом перед точой должно стоять не менее двух
///     различных элементов, иначе запись («Co1.5H2O») читается как дробный
///     коэффициент элемента;
///   * во всех остальных случаях точка десятичная: число относится к тому
///     же элементу («Co1.5Fe16.5O27Sr»).
///
/// Пробелы и хвостовые нули на результат не влияют, числовых порогов нет.
DotKind classifyDot(const std::string& text, std::size_t dot) {
    if (parenDepthBefore(text, dot) > 0) return DotKind::Decimal;
    std::size_t after = dot + 1;
    while (after < text.size() && std::isdigit(static_cast<unsigned char>(text[after]))) ++after;
    const std::size_t digits_after = after - (dot + 1);
    if (digits_after == 0) return DotKind::Separator;
    // За цифрами идёт вторая точка — число не целое: это дробный коэффициент.
    if (after < text.size() && text[after] == '.') return DotKind::Decimal;
    // Множитель должен быть целым числом без ведущих нулей: «.05» — дробь.
    if (digits_after > 1 && text[dot + 1] == '0') return DotKind::Decimal;
    // Legacy-запись гидрата узнаётся только по формуле из двух и более
    // элементов: иначе («Co1.5H2O») точка — десятичная.
    if (distinctElementsBefore(text, dot) < 2) return DotKind::Decimal;
    std::size_t part_end = after;
    while (part_end < text.size() && text[part_end] != kPartSeparator) ++part_end;
    if (looksLikeWater(text.substr(after, part_end - after))) return DotKind::Separator;
    return DotKind::Decimal;
}

/// Нормализует разделители частей формулы.
///
/// «·», «*», «–», «—» — однозначные разделители (запись гидрата), поэтому
/// они заменяются на служебный символ, который всегда разделяет части.
std::string normalizeSeparators(const std::string& formula) {
    static const char* const kSeparators[] = {"\xc2\xb7", "*", "\xe2\x80\x93", "\xe2\x80\x94"};
    std::string out;
    out.reserve(formula.size());
    std::size_t index = 0;
    while (index < formula.size()) {
        bool matched = false;
        for (const char* separator : kSeparators) {
            const std::size_t length = std::string(separator).size();
            if (formula.compare(index, length, separator) == 0) {
                out.push_back(kPartSeparator);
                index += length;
                matched = true;
                break;
            }
        }
        if (!matched) {
            out.push_back(formula[index]);
            ++index;
        }
    }
    return out;
}

/// Разбивает формулу на части по разделителям.
std::vector<std::string> splitFormulaParts(const std::string& text) {
    std::vector<std::string> parts;
    std::size_t start = 0;
    for (std::size_t index = 0; index <= text.size(); ++index) {
        bool cut = false;
        if (index == text.size()) {
            cut = true;
        } else if (text[index] == kPartSeparator) {
            cut = true;
        } else if (text[index] == '.' && classifyDot(text, index) == DotKind::Separator) {
            cut = true;
        }
        if (!cut) continue;
        parts.push_back(text.substr(start, index - start));
        start = index + 1;
    }
    return parts;
}

/// Разбирает группу формулы (рекурсивно, со скобками).
///
/// Коэффициенты — вещественные числа: дробные коэффициенты элементов и
/// множители групп не округляются.
bool parseGroup(const std::string& text, std::size_t& index,
                std::map<std::string, double>& counts, bool nested) {
    while (index < text.size()) {
        const char ch = text[index];
        if (ch == ' ' || ch == '\t') {
            ++index;
            continue;
        }
        if (ch == ')') {
            // закрывающая скобка: во вложенной группе — конец группы
            if (!nested) return false;
            return true;
        }
        if (ch == '(') {
            ++index;
            std::map<std::string, double> inner;
            if (!parseGroup(text, index, inner, true)) return false;
            if (index >= text.size() || text[index] != ')') return false;
            ++index;
            double multiplier = 1.0;
            index = readNumber(text, index, multiplier);
            for (const auto& item : inner) {
                counts[item.first] += item.second * multiplier;
            }
            continue;
        }
        if (std::isupper(static_cast<unsigned char>(ch))) {
            std::string symbol(1, ch);
            ++index;
            if (index < text.size() && std::islower(static_cast<unsigned char>(text[index]))) {
                symbol.push_back(text[index]);
                ++index;
            }
            // Коэффициент может отделяться от элемента пробелом:
            // «Fe 2 O 3» читается как Fe2O3.
            while (index < text.size() && std::isspace(static_cast<unsigned char>(text[index]))) {
                ++index;
            }
            double count = 1.0;
            index = readNumber(text, index, count);
            counts[symbol] += count;
            continue;
        }
        ++index;
    }
    return true;
}

}  // namespace

// --- разбор формулы ----------------------------------------------------------

bool parseFormula(const std::string& formula, std::map<std::string, double>& counts,
                  std::string& error) {
    counts.clear();
    const std::string text = normalizeSeparators(formula);
    for (const std::string& raw_part : splitFormulaParts(text)) {
        const std::string segment = trimCopy(raw_part);
        if (segment.empty()) continue;
        double multiplier = 1.0;
        std::size_t index = readNumber(segment, 0, multiplier);
        std::map<std::string, double> part;
        if (!parseGroup(segment, index, part)) {
            error = "не удалось разобрать формулу: " + formula;
            return false;
        }
        for (const auto& item : part) {
            counts[item.first] += item.second * multiplier;
        }
    }
    if (counts.empty()) {
        error = "не удалось разобрать формулу: " + formula;
        return false;
    }
    for (const auto& item : counts) {
        if (atomicMass(item.first) <= 0.0) {
            error = "неизвестные элементы в формуле: " + item.first;
            return false;
        }
        if (!std::isfinite(item.second) || item.second < 0.0) {
            error = "некорректный коэффициент элемента в формуле: " + item.first;
            return false;
        }
    }
    // Нулевые коэффициенты в состав не входят: «CaSO4.0H2O» — это CaSO4,
    // а не гидрат с нулём молекул воды.
    for (auto it = counts.begin(); it != counts.end();) {
        if (it->second == 0.0) {
            it = counts.erase(it);
        } else {
            ++it;
        }
    }
    if (counts.empty()) {
        error = "не удалось разобрать формулу: " + formula;
        return false;
    }
    return true;
}

double molarMass(const std::string& formula) {
    std::map<std::string, double> counts;
    std::string error;
    if (!parseFormula(formula, counts, error)) return 0.0;
    double total = 0.0;
    for (const auto& item : counts) total += atomicMass(item.first) * item.second;
    return total;
}

// --- состав ячейки -----------------------------------------------------------

namespace {

/// Число в тексте: до четырёх знаков после запятой, без хвостовых нулей.
std::string formatAmount(double value) {
    std::ostringstream text;
    text << std::fixed << std::setprecision(4) << value;
    std::string out = text.str();
    while (!out.empty() && out.back() == '0') out.pop_back();
    if (!out.empty() && out.back() == '.') out.pop_back();
    return out;
}

}  // namespace

std::map<std::string, double> cellComposition(const std::vector<AtomPosition>& positions) {
    std::map<std::string, double> composition;
    for (const AtomPosition& atom : positions) {
        composition[atom.element] += atom.occupancy;
    }
    return composition;
}

std::map<std::string, double> expectedCellComposition(const std::map<std::string, double>& counts,
                                                        double z) {
    std::map<std::string, double> expected;
    for (const auto& item : counts) expected[item.first] = item.second * z;
    return expected;
}

std::string compositionDiff(const std::map<std::string, double>& expected,
                            const std::map<std::string, double>& actual,
                            double absolute_tolerance,
                            double relative_tolerance) {
    std::set<std::string> elements;
    for (const auto& item : expected) elements.insert(item.first);
    for (const auto& item : actual) elements.insert(item.first);
    std::ostringstream text;
    bool first = true;
    for (const std::string& element : elements) {
        const auto it_expected = expected.find(element);
        const auto it_actual = actual.find(element);
        const double wanted = it_expected == expected.end() ? 0.0 : it_expected->second;
        const double got = it_actual == actual.end() ? 0.0 : it_actual->second;
        const double tolerance =
            std::max(absolute_tolerance, relative_tolerance * std::max(wanted, got));
        if (std::fabs(wanted - got) <= tolerance) continue;
        if (!first) text << "; ";
        first = false;
        text << element << ": ожидалось " << formatAmount(wanted) << ", получено "
             << formatAmount(got);
    }
    return text.str();
}

// --- позиции атомов ----------------------------------------------------------

std::vector<AtomPosition> expandPositions(const CifStructure& structure, double tolerance) {
    std::vector<AtomPosition> kept;
    for (const CifAtom& atom : structure.atoms) {
        const double base[3] = {atom.fx, atom.fy, atom.fz};
        for (const SymOp& operation : structure.symops) {
            double position[3] = {0.0, 0.0, 0.0};
            for (int row = 0; row < 3; ++row) {
                double sum = operation.trans[row];
                for (int col = 0; col < 3; ++col) {
                    sum += operation.rot[row * 3 + col] * base[col];
                }
                double value = std::fmod(sum, 1.0);
                if (value < 0.0) value += 1.0;
                position[row] = value;
            }
            bool duplicate = false;
            for (const AtomPosition& entry : kept) {
                if (entry.element != atom.element) continue;
                if (sameSite(entry, position[0], position[1], position[2], tolerance)) {
                    duplicate = true;
                    break;
                }
            }
            if (duplicate) continue;
            AtomPosition item;
            item.element = atom.element;
            item.x = position[0];
            item.y = position[1];
            item.z = position[2];
            item.occupancy = atom.occupancy;
            item.has_b_iso = atom.has_b_iso;
            item.b_iso = atom.b_iso;
            kept.push_back(item);
        }
    }
    return kept;
}

double structureFactorSquared(const Hkl& hkl, const std::vector<AtomPosition>& positions,
                              double s, bool has_global_b, double global_b) {
    const double h = static_cast<double>(hkl.h);
    const double k = static_cast<double>(hkl.k);
    const double l = static_cast<double>(hkl.l);
    double real = 0.0;
    double imag = 0.0;
    for (const AtomPosition& atom : positions) {
        double factor = scatteringFactor(atom.element, s);
        if (has_global_b) {
            factor *= temperatureFactor(true, global_b, s);
        } else if (atom.has_b_iso) {
            factor *= temperatureFactor(true, atom.b_iso, s);
        }
        const double phase = 2.0 * 3.14159265358979323846 * (h * atom.x + k * atom.y + l * atom.z);
        real += atom.occupancy * factor * std::cos(phase);
        imag += atom.occupancy * factor * std::sin(phase);
    }
    return real * real + imag * imag;
}

// --- линии -------------------------------------------------------------------

namespace {

/// Общий расчёт линий; sort_by_d — сортировка по убыванию d (как в
/// эталонном structure_lines), иначе — по убыванию интенсивности.
std::vector<PowderLine> computeLines(const CifStructure& structure, double wavelength,
                                      double d_min, int max_index, bool temperature_factor,
                                      bool sort_by_d) {
    std::vector<PowderLine> lines;
    if (!(structure.cell.a > 0.0)) return lines;
    std::vector<AtomPosition> positions = expandPositions(structure);
    if (positions.empty()) return lines;
    if (!temperature_factor) {
        // линии для базы эталонов считаются без температурного фактора
        for (AtomPosition& atom : positions) atom.has_b_iso = false;
    }

    double g[3][3];
    metricTensor(structure.geometry, structure.cell, g);
    double inv[3][3];
    if (!invertMetric(g, inv)) return lines;

    struct Group {
        Hkl hkl;
        double d = 0.0;
        int multiplicity = 1;
        double intensity = 0.0;
    };
    std::map<long long, Group> grouped;

    const int limit = max_index;
    for (int h = -limit; h <= limit; ++h) {
        for (int k = -limit; k <= limit; ++k) {
            for (int l = -limit; l <= limit; ++l) {
                if (h == 0 && k == 0 && l == 0) continue;
                Hkl hkl{h, k, l};
                const double hv = static_cast<double>(h);
                const double kv = static_cast<double>(k);
                const double lv = static_cast<double>(l);
                const double inv_d2 = hv * (inv[0][0] * hv + inv[0][1] * kv + inv[0][2] * lv) +
                                      kv * (inv[1][0] * hv + inv[1][1] * kv + inv[1][2] * lv) +
                                      lv * (inv[2][0] * hv + inv[2][1] * kv + inv[2][2] * lv);
                if (!(inv_d2 > 0.0)) continue;
                const double d = 1.0 / std::sqrt(inv_d2);
                if (d < d_min) continue;
                const double s = 1.0 / (2.0 * d);
                const double factor_sq =
                    structureFactorSquared(hkl, positions, s, false, 0.0);
                if (factor_sq < kFactorFloor) continue;
                const double sin_theta = wavelength / (2.0 * d);
                if (sin_theta >= 1.0) continue;
                const double theta = std::asin(sin_theta);
                const double lp = lorentzPolarization(theta);
                const double contribution = factor_sq * lp;
                const long long key = lineKey(d);
                const auto it = grouped.find(key);
                if (it == grouped.end()) {
                    Group group;
                    group.hkl = hkl;
                    group.d = d;
                    group.multiplicity = 1;
                    group.intensity = contribution;
                    grouped.emplace(key, group);
                } else {
                    it->second.multiplicity += 1;
                    it->second.intensity += contribution;
                }
            }
        }
    }
    if (grouped.empty()) return lines;

    double strongest = 0.0;
    for (const auto& item : grouped) strongest = std::max(strongest, item.second.intensity);
    for (const auto& item : grouped) {
        PowderLine line;
        line.hkl = canonicalHkl(item.second.hkl);
        line.d_A = item.second.d;
        line.multiplicity = item.second.multiplicity;
        line.intensity_abs = item.second.intensity;
        line.intensity = (strongest > 0.0) ? item.second.intensity / strongest * 100.0 : 0.0;
        line.two_theta_deg = twoTheta(line.d_A, wavelength);
        lines.push_back(line);
    }
    if (sort_by_d) {
        std::stable_sort(lines.begin(), lines.end(),
                         [](const PowderLine& a, const PowderLine& b) { return a.d_A > b.d_A; });
    } else {
        std::stable_sort(lines.begin(), lines.end(),
                         [](const PowderLine& a, const PowderLine& b) {
                             if (a.intensity != b.intensity) return a.intensity > b.intensity;
                             return a.d_A < b.d_A;
                         });
    }
    return lines;
}

}  // namespace

std::vector<PowderLine> powderLines(const CifStructure& structure, double wavelength,
                                     double d_min, int max_index, bool temperature_factor) {
    return computeLines(structure, wavelength, d_min, max_index, temperature_factor, false);
}

std::vector<PowderLine> scatteringLines(const CifStructure& structure, double wavelength,
                                         double d_min, int max_index) {
    return computeLines(structure, wavelength, d_min, max_index, true, true);
}

// --- рассеивающие характеристики ---------------------------------------------

PhaseScattering scatteringFromStructure(const CifStructure& structure, double wavelength,
                                         double d_min, int max_index) {
    PhaseScattering result;
    result.wavelength_A = wavelength;
    if (!(structure.cell.a > 0.0)) {
        result.notes.push_back("у структуры нет параметров ячейки");
        return result;
    }
    const std::vector<AtomPosition> positions = expandPositions(structure);
    if (positions.empty()) {
        result.notes.push_back("в структуре нет атомов");
        return result;
    }
    result.phase_id = structure.source;
    result.name = structure.name;
    result.formula = structure.formula;

    std::map<std::string, double> counts;
    std::string error;
    const bool has_counts = parseFormula(structure.formula, counts, error);
    double per_formula = 0.0;
    if (has_counts) {
        for (const auto& item : counts) per_formula += item.second;
    }
    // Фактический состав ячейки — сумма заселённостей: смешанная позиция
    // (Fe/Co) даёт две записи с суммой 1, а дробная заселённость — меньше
    // одного атома. Поэтому число позиций не равно числу атомов и сравнение
    // «число позиций против Z × число атомов в формуле» некорректно.
    const std::map<std::string, double> actual = cellComposition(positions);
    double actual_total = 0.0;
    for (const auto& item : actual) actual_total += item.second;
    const int atoms_per_cell = static_cast<int>(positions.size());
    double z_value = structure.has_z ? static_cast<double>(structure.z) : 0.0;
    if (structure.has_z && has_counts && per_formula > 0.0) {
        const std::map<std::string, double> expected =
            expectedCellComposition(counts, static_cast<double>(structure.z));
        const std::string diff = compositionDiff(expected, actual, kCompositionToleranceAbsolute,
                                                 kCompositionToleranceRelative);
        if (!diff.empty()) {
            double expected_total = 0.0;
            for (const auto& item : expected) expected_total += item.second;
            const bool incomplete = actual_total + kCompositionToleranceAbsolute < expected_total;
            result.notes.push_back(
                std::string(incomplete ? "структура неполна: "
                                       : "состав ячейки не соответствует формуле: ") +
                "формула «" + structure.formula + "» (Z = " + std::to_string(structure.z) +
                "), в ячейке " + std::to_string(atoms_per_cell) + " позиций; " + diff +
                "; интенсивности и коэффициент рассеяния для этой фазы недостоверны");
        }
    }
    if (!(z_value > 0.0) && per_formula > 0.0 && actual_total > 0.0) {
        z_value = actual_total / per_formula;
    }
    if (!(z_value > 0.0)) {
        result.notes.push_back("число формульных единиц Z не определено (нет разборной формулы)");
    }
    result.z = static_cast<int>(std::lround(z_value));

    const double volume = cellVolume(structure.geometry, structure.cell);
    const double mass = has_counts ? molarMass(structure.formula) : 0.0;
    result.volume_A3 = volume;
    result.molar_mass = mass;
    result.density = (z_value > 0.0 && mass > 0.0 && volume > 0.0)
                         ? z_value * mass / (kAvogadroCm3 * volume)
                         : 0.0;
    result.zmv = (z_value > 0.0 && mass > 0.0) ? z_value * mass * volume : 0.0;

    const std::vector<PowderLine> lines =
        scatteringLines(structure, wavelength, d_min, max_index);
    if (lines.empty()) {
        result.notes.push_back("не найдено ни одного отражения в заданном диапазоне d");
        return result;
    }
    const PowderLine* peak = &lines.front();
    for (const PowderLine& line : lines) {
        if (line.intensity_abs > peak->intensity_abs) peak = &line;
    }
    result.peak_intensity = peak->intensity_abs;
    result.peak_hkl = peak->hkl;
    result.peak_d_A = peak->d_A;
    result.peak_two_theta_deg = peak->two_theta_deg;
    result.peak_multiplicity = peak->multiplicity;
    result.scattering = (z_value > 0.0 && mass > 0.0) ? peak->intensity_abs / (z_value * mass)
                                                      : 0.0;
    return result;
}

PhaseScattering corundumReference(double wavelength, double d_min, int max_index) {
    CifStructure structure;
    structure.name = "Corundum (Al2O3), R-3c";
    structure.formula = "Al2 O3";
    structure.cell = kCorundumCell;
    structure.space_group_symbol = "R -3 c";
    structure.space_group_number = 167;
    structure.has_space_group_number = true;
    structure.system = "trigonal";
    structure.geometry = CrystalSystem::Hexagonal;
    structure.source = "встроенный эталон";
    CifAtom aluminium;
    aluminium.label = "Al";
    aluminium.element = "Al";
    aluminium.fx = 0.0;
    aluminium.fy = 0.0;
    aluminium.fz = 0.35216;
    structure.atoms.push_back(aluminium);
    CifAtom oxygen;
    oxygen.label = "O";
    oxygen.element = "O";
    oxygen.fx = 0.30624;
    oxygen.fy = 0.0;
    oxygen.fz = 0.25;
    structure.atoms.push_back(oxygen);
    structure.symops = operationsFor(167, 0);
    return scatteringFromStructure(structure, wavelength, d_min, max_index);
}

bool referencePhaseFromCif(const std::string& path, double wavelength,
                           double d_min, int max_index, ReferencePhase& out,
                           std::string& error) {
    error.clear();
    if (!(wavelength > 0.0)) {
        error = "длина волны должна быть больше нуля";
        return false;
    }
    CifBlock block;
    if (!readCif(path, block, error)) return false;
    const CifStructure structure = structureFromCif(block, path);
    if (!(structure.cell.a > 0.0)) {
        error = "в CIF нет параметров ячейки (нужны _cell_length_a, _cell_length_b, "
                "_cell_length_c)";
        return false;
    }
    const std::vector<PowderLine> lines =
        powderLines(structure, wavelength, d_min, max_index);
    if (lines.empty()) {
        error = "в диапазоне d ≥ " + std::to_string(d_min) +
                " Å не найдено ни одной линии";
        return false;
    }
    ReferencePhase phase;
    phase.phase_id = structure.source;
    phase.name = structure.name.empty() ? (structure.formula.empty()
                                               ? structure.source
                                               : structure.formula)
                                         : structure.name;
    phase.source = "cif:" + path;
    phase.system = structure.geometry;
    phase.cell = structure.cell;
    for (const PowderLine& line : lines) {
        phase.hkl.push_back(line.hkl);
        phase.reference_intensities.push_back(line.intensity);
    }
    const PhaseScattering scattering =
        scatteringFromStructure(structure, wavelength, d_min, max_index);
    const PhaseScattering reference = corundumReference(wavelength, d_min, max_index);
    if (scattering.scattering > 0.0 && reference.scattering > 0.0) {
        phase.rir = 100.0 * scattering.scattering / reference.scattering;
        phase.has_rir = true;
        phase.rir_source = "structure";
    } else {
        phase.rir_reason =
            "недоступно: не определены число формульных единиц Z или молярная "
            "масса фазы";
    }
    out = phase;
    return true;
}

ReferencePhase referencePhaseFromStructure(const CifStructure& structure,
                                            const std::vector<PowderLine>& lines,
                                            double wavelength) {
    ReferencePhase phase;
    phase.phase_id = structure.source;
    phase.name = structure.name;
    phase.source = structure.source;
    phase.system = structure.geometry;
    phase.cell = structure.cell;
    for (const PowderLine& line : lines) {
        phase.hkl.push_back(line.hkl);
        phase.reference_intensities.push_back(line.intensity);
    }
    const PhaseScattering scattering = scatteringFromStructure(structure, wavelength);
    if (scattering.scattering > 0.0) {
        phase.rir = scattering.rir_iic;
        phase.has_rir = scattering.has_rir;
    }
    return phase;
}

}  // namespace xrd
