/**
 * @file test_theory_and_doublet.cpp
 * @brief Проверки теоретического расчёта: формула + группа + ячейка,
 *        режим структуры (CIF) и дублет Cu Kα1/Kα2.
 *
 * Проверяются:
 *   * положения линий W-гексаферрита (002 при a = 5,44 Å, c = 20,7 Å:
 *     d = c/2 = 10,35 Å, λ = 1,54184 Å → 2θ ≈ 8,54°) — сверено вручную;
 *   * систематические погашения группы 194 (по операциям симметрии);
 *   * совпадение режима структуры с расчётом ядра (core/src/reference.cpp);
 *   * дублет: два положения одного отражения при общей площади.
 */

#include "test_main.hpp"

#include "xrd/cif.hpp"
#include "xrd/reference.hpp"
#include "xrd/space_groups.hpp"
#include "xrd/theory.hpp"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {

/// Параметры тестовой ячейки W-гексаферрита (задаются в задании).
constexpr double kCellA = 5.44;
constexpr double kCellC = 20.7;
constexpr double kWavelength = 1.54184;

/// 2θ для отражения (002): d = c/2, закон Брэгга (посчитано вручную).
double expectedTwoTheta002() {
    const double d = kCellC / 2.0;
    const double sin_theta = kWavelength / (2.0 * d);
    return 2.0 * std::asin(sin_theta) * 180.0 / 3.14159265358979323846;
}

/// Запрос «формула + группа + ячейка» для W-гексаферрита.
xrd::TheoryRequest hexaferriteRequest() {
    xrd::TheoryRequest request;
    request.formula = "SrCo2Fe16O27";
    request.space_group = "194";
    request.cell_a = kCellA;
    request.cell_c = kCellC;
    request.wavelength_A = kWavelength;
    request.two_theta_min_deg = 5.0;
    request.two_theta_max_deg = 95.0;
    request.step_deg = 0.02;
    request.fwhm_deg = 0.15;
    return request;
}

/// Ищет отражение с заданными индексами среди разрешённых.
const xrd::TheoryReflection* findReflection(const xrd::TheoryResult& result, int h, int k, int l) {
    for (const xrd::TheoryReflection& line : result.reflections) {
        if (line.h == h && line.k == k && line.l == l) return &line;
    }
    return nullptr;
}

/// Ищет отражение среди систематически погашенных.
const xrd::TheoryReflection* findAbsent(const xrd::TheoryResult& result, int h, int k, int l) {
    for (const xrd::TheoryReflection& line : result.absent_reflections) {
        if (line.h == h && line.k == k && line.l == l) return &line;
    }
    return nullptr;
}

/// Интегральная площадь профиля (сумма трапеций по сетке 2θ).
double profileArea(const xrd::TheoryResult& result) {
    double area = 0.0;
    for (std::size_t i = 1; i < result.profile.size(); ++i) {
        const double dx = result.two_theta_deg[i] - result.two_theta_deg[i - 1];
        area += 0.5 * (result.profile[i] + result.profile[i - 1]) * dx;
    }
    return area;
}

/// CIF с составом, отличным от запроса (для проверки сообщения о расхождении).
const char* kMismatchedCif = R"CIF(
data_test_mismatch
_chemical_name_mineral        'Halite'
_chemical_formula_sum         'Na Cl'
_cell_length_a                5.6402
_cell_length_b                5.6402
_cell_length_c                5.6402
_cell_angle_alpha             90
_cell_angle_beta              90
_cell_angle_gamma             90
_cell_formula_units_Z         4
_symmetry_Int_Tables_number   225
_symmetry_space_group_name_H-M 'F m -3 m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Na Na 0.0 0.0 0.0 1.0
Cl Cl 0.5 0.0 0.0 1.0
)CIF";

/// CIF каменной соли (совпадает с запросом по составу).
const char* kNaclCif = R"CIF(
data_test_nacl
_chemical_name_mineral        'Halite'
_chemical_formula_sum         'Na Cl'
_cell_length_a                5.6402
_cell_length_b                5.6402
_cell_length_c                5.6402
_cell_angle_alpha             90
_cell_angle_beta              90
_cell_angle_gamma             90
_cell_formula_units_Z         4
_symmetry_Int_Tables_number   225
_symmetry_space_group_name_H-M 'F m -3 m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Na Na 0.0 0.0 0.0 1.0
Cl Cl 0.5 0.0 0.0 1.0
)CIF";

/// Записывает CIF во временный файл и возвращает путь.
std::string writeTemporaryCif(const char* text, const char* name) {
    const std::filesystem::path path =
        std::filesystem::temp_directory_path() / ("xrdcore_theory_" + std::string(name) + ".cif");
    std::ofstream stream(path, std::ios::binary);
    stream << text;
    stream.close();
    return path.string();
}

}  // namespace

TEST(theory_formula_group_cell_w_hexaferrite) {
    const xrd::TheoryRequest request = hexaferriteRequest();
    const xrd::TheoryResult result = xrd::calculateTheory(request);
    CHECK(result.ok);
    CHECK_STR_EQ(result.error, "");
    CHECK_STR_EQ(result.mode, "formula_group_cell");
    CHECK_EQ(result.space_group_number, 194);
    CHECK_STR_EQ(result.crystal_system, "hexagonal");
    CHECK_NEAR(result.cell.a, kCellA, 1e-12);
    CHECK_NEAR(result.cell.c, kCellC, 1e-12);
    CHECK_NEAR(result.cell.gamma, 120.0, 1e-12);
    // молярная масса SrCo2Fe16O27
    CHECK_NEAR(result.molar_mass, 1530.9835888, 1e-3);

    // (002): d = c/2 = 10,35 Å, 2θ ≈ 8,54° (посчитано вручную)
    const xrd::TheoryReflection* line002 = findReflection(result, 0, 0, 2);
    CHECK(line002 != nullptr);
    if (line002 != nullptr) {
        CHECK_NEAR(line002->d_A, kCellC / 2.0, 1e-9);
        CHECK_NEAR(line002->two_theta_deg, expectedTwoTheta002(), 1e-9);
        CHECK_NEAR(line002->two_theta_deg, 8.5433, 1e-3);
        CHECK(line002->intensity > 0.0);
        CHECK_EQ(line002->multiplicity, 2);
    }
    // (100): d = a·√3/2
    const xrd::TheoryReflection* line100 = findReflection(result, 1, 0, 0);
    CHECK(line100 != nullptr);
    if (line100 != nullptr) {
        CHECK_NEAR(line100->d_A, kCellA * std::sqrt(3.0) / 2.0, 1e-9);
        CHECK_NEAR(line100->two_theta_deg, 18.8361, 1e-3);
    }
    // интенсивности нормированы на сильнейшую линию
    double strongest = 0.0;
    for (const xrd::TheoryReflection& line : result.reflections) {
        strongest = std::max(strongest, line.intensity);
    }
    CHECK_NEAR(strongest, 100.0, 1e-9);
    // профиль построен по заданной сетке
    CHECK(!result.profile.empty());
    CHECK_EQ(result.profile.size(), result.two_theta_deg.size());
    CHECK_NEAR(result.two_theta_deg.front(), 5.0, 1e-9);
    CHECK_NEAR(result.two_theta_deg.back(), 95.0, 1e-9);
    // модель оценки отмечена в допущениях
    bool has_assumption = false;
    for (const std::string& line : result.assumptions) {
        if (line.find("оценка") != std::string::npos) has_assumption = true;
    }
    CHECK(has_assumption);
}

TEST(theory_systematic_absences_group_194) {
    const xrd::TheoryRequest request = hexaferriteRequest();
    const xrd::TheoryResult result = xrd::calculateTheory(request);
    CHECK(result.ok);
    // 00l: разрешены только чётные l
    // (001) лежит вне диапазона 2θ (d = c = 20,7 Å → 2θ = 4,27°), поэтому
    // проверяем (003) — оно и должно быть погашено
    CHECK(findReflection(result, 0, 0, 3) == nullptr);
    CHECK(findReflection(result, 0, 0, 4) != nullptr);
    CHECK(findReflection(result, 0, 0, 5) == nullptr);
    CHECK(findReflection(result, 0, 0, 6) != nullptr);
    // hhl: l = 2n
    CHECK(findReflection(result, 1, 1, 1) == nullptr);
    CHECK(findReflection(result, 1, 1, 2) != nullptr);
    // h-k ≠ 0 разрешены (условие h-k = 0 в 194 не действует):
    // (100) и (010) — одно семейство, представитель записывается как (100)
    CHECK(findReflection(result, 1, 0, 0) != nullptr);
    // погашенные семейства перечислены отдельно и помечены
    const xrd::TheoryReflection* absent003 = findAbsent(result, 0, 0, 3);
    CHECK(absent003 != nullptr);
    if (absent003 != nullptr) {
        CHECK(absent003->systematic_absent);
        CHECK_NEAR(absent003->intensity, 0.0, 1e-12);
    }
    CHECK(findAbsent(result, 0, 0, 2) == nullptr);
    CHECK(findAbsent(result, 1, 1, 1) != nullptr);

    // при расширенном диапазоне в список погашенных попадает и (001)
    xrd::TheoryRequest wide = request;
    wide.two_theta_min_deg = 3.0;
    const xrd::TheoryResult wide_result = xrd::calculateTheory(wide);
    CHECK(wide_result.ok);
    CHECK(findAbsent(wide_result, 0, 0, 1) != nullptr);
    CHECK(findReflection(wide_result, 0, 0, 2) != nullptr);
}

TEST(theory_space_group_by_symbol_matches_number) {
    xrd::TheoryRequest request = hexaferriteRequest();
    request.space_group = "P6_3/mmc";
    const xrd::TheoryResult by_symbol = xrd::calculateTheory(request);
    CHECK(by_symbol.ok);
    CHECK_EQ(by_symbol.space_group_number, 194);
    request.space_group = "194";
    const xrd::TheoryResult by_number = xrd::calculateTheory(request);
    CHECK(by_number.ok);
    CHECK_EQ(by_symbol.reflections.size(), by_number.reflections.size());
    for (std::size_t i = 0; i < by_symbol.reflections.size() && i < by_number.reflections.size(); ++i) {
        CHECK_EQ(by_symbol.reflections[i].h, by_number.reflections[i].h);
        CHECK_EQ(by_symbol.reflections[i].k, by_number.reflections[i].k);
        CHECK_EQ(by_symbol.reflections[i].l, by_number.reflections[i].l);
        CHECK_NEAR(by_symbol.reflections[i].two_theta_deg,
                   by_number.reflections[i].two_theta_deg, 1e-9);
    }
    // неизвестная группа — понятная ошибка
    request.space_group = "не группа";
    const xrd::TheoryResult bad = xrd::calculateTheory(request);
    CHECK(!bad.ok);
    CHECK(bad.error.find("пространственной группы") != std::string::npos);
}

TEST(theory_structure_from_cif_matches_core) {
    const std::string path = writeTemporaryCif(kNaclCif, "nacl");
    xrd::TheoryRequest request;
    request.formula = "NaCl";
    request.space_group = "225";
    request.cif_path = path;
    request.wavelength_A = 1.5406;
    request.two_theta_min_deg = 10.0;
    request.two_theta_max_deg = 80.0;
    request.step_deg = 0.02;
    const xrd::TheoryResult result = xrd::calculateTheory(request);
    CHECK(result.ok);
    CHECK_STR_EQ(result.mode, "structure");
    CHECK(result.structure_provenance.find("CIF") != std::string::npos);

    // сравнение с расчётом ядра (core/src/reference.cpp)
    xrd::CifBlock block;
    std::string error;
    CHECK(xrd::readCif(path, block, error));
    const xrd::CifStructure structure = xrd::structureFromCif(block, path);
    const std::vector<xrd::PowderLine> all_core_lines =
        xrd::powderLines(structure, 1.5406, 1.0, 24, true);
    CHECK(!all_core_lines.empty());
    // линии ядра, попадающие в тот же диапазон 2θ, что и расчёт теории
    std::vector<xrd::PowderLine> core_lines;
    for (const xrd::PowderLine& core : all_core_lines) {
        if (core.two_theta_deg < request.two_theta_min_deg - 1e-9) continue;
        if (core.two_theta_deg > request.two_theta_max_deg + 1e-9) continue;
        core_lines.push_back(core);
    }
    CHECK(!core_lines.empty());
    CHECK_EQ(result.reflections.size(), core_lines.size());
    std::size_t matched = 0;
    for (const xrd::TheoryReflection& line : result.reflections) {
        for (const xrd::PowderLine& core : core_lines) {
            if (std::abs(core.d_A - line.d_A) < 1e-4) {
                CHECK_NEAR(core.two_theta_deg, line.two_theta_deg, 1e-6);
                CHECK_NEAR(core.intensity, line.intensity, 1e-6);
                CHECK_EQ(core.multiplicity, line.multiplicity);
                ++matched;
                break;
            }
        }
    }
    CHECK_EQ(matched, core_lines.size());
    std::remove(path.c_str());
}

TEST(theory_cif_composition_mismatch_is_reported) {
    const std::string path = writeTemporaryCif(kMismatchedCif, "mismatch");
    xrd::TheoryRequest request;
    request.formula = "SrCo2Fe16O27";
    request.space_group = "194";
    request.cif_path = path;
    request.wavelength_A = 1.54184;
    const xrd::TheoryResult result = xrd::calculateTheory(request);
    CHECK(result.ok);
    bool warned = false;
    for (const std::string& warning : result.warnings) {
        if (warning.find("не совпадает") != std::string::npos) warned = true;
    }
    CHECK(warned);
    std::remove(path.c_str());
}

TEST(theory_doublet_two_positions_one_area) {
    xrd::TheoryRequest request = hexaferriteRequest();
    request.doublet = true;
    request.doublet_ratio = 0.5;
    const xrd::TheoryResult doubled = xrd::calculateTheory(request);

    request.doublet = false;
    const xrd::TheoryResult single = xrd::calculateTheory(request);
    CHECK(doubled.ok);
    CHECK(single.ok);

    // одно отражение — два положения
    int components = 0;
    const xrd::TheoryReflection* first = nullptr;
    const xrd::TheoryReflection* second = nullptr;
    for (const xrd::TheoryReflection& line : doubled.reflections) {
        if (line.h == 0 && line.k == 0 && line.l == 2) {
            if (line.component == 0) {
                first = &line;
            } else {
                second = &line;
            }
            ++components;
        }
    }
    CHECK_EQ(components, 2);
    CHECK(first != nullptr);
    CHECK(second != nullptr);
    if (first != nullptr && second != nullptr) {
        // второе положение — под большим углом (Kα2 длиннее)
        CHECK(second->two_theta_deg > first->two_theta_deg);
        // расщепление считается из длин волн: λ2/λ1 = 1,54439/1,54184
        const double lambda2 = kWavelength * (1.54439 / 1.54184);
        const double d002 = kCellC / 2.0;
        const double expected_split =
            2.0 * (std::asin(lambda2 / (2.0 * d002)) - std::asin(kWavelength / (2.0 * d002))) *
            180.0 / 3.14159265358979323846;
        CHECK_NEAR(second->two_theta_deg - first->two_theta_deg, expected_split, 1e-9);
        // интенсивности поделены в отношении компонент, площадь общая
        CHECK_NEAR(first->intensity, 100.0 * 2.0 / 3.0, 1e-9);
        CHECK_NEAR(second->intensity, 100.0 / 3.0, 1e-9);
        CHECK_NEAR(first->area + second->area,
                   first->intensity + second->intensity, 1e-9);
    }

    // общая площадь паттерна не меняется: профиль построен по площадям
    const double area_single = profileArea(single);
    const double area_double = profileArea(doubled);
    CHECK(area_single > 0.0);
    CHECK_NEAR(area_double, area_single, 0.02 * area_single);
}

TEST(theory_template_w_hexaferrite_provenance) {
    xrd::TheoryRequest request;
    request.formula = "SrCo2Fe16O27";
    request.space_group = "194";
    request.structure_template = "w_hexaferrite";
    request.wavelength_A = 1.54184;
    request.two_theta_min_deg = 10.0;
    request.two_theta_max_deg = 60.0;
    request.step_deg = 0.02;
    const xrd::TheoryResult result = xrd::calculateTheory(request);
    CHECK(result.ok);
    CHECK_STR_EQ(result.mode, "structure");
    CHECK_EQ(result.space_group_number, 194);
    // происхождение структуры и внесённые изменения показаны явно
    CHECK(result.structure_provenance.find("шаблон") != std::string::npos);
    CHECK(result.structure_provenance.find("2b") != std::string::npos);
    CHECK(result.structure_provenance.find("заселённость") != std::string::npos);
    CHECK(result.structure_provenance.find("не задано") != std::string::npos);
    bool has_distribution = false;
    for (const std::string& line : result.assumptions) {
        if (line.find("6g") != std::string::npos) has_distribution = true;
    }
    CHECK(has_distribution);
    // линии структуры посчитаны по координатам атомов
    CHECK(!result.reflections.empty());
    double strongest = 0.0;
    for (const xrd::TheoryReflection& line : result.reflections) {
        strongest = std::max(strongest, line.intensity);
    }
    CHECK_NEAR(strongest, 100.0, 1e-9);

    // тот же шаблон, но с другими параметрами ячейки — линии сдвигаются
    xrd::TheoryRequest changed = request;
    changed.cell_a = kCellA;
    changed.cell_c = kCellC;
    const xrd::TheoryResult moved = xrd::calculateTheory(changed);
    CHECK(moved.ok);
    CHECK(moved.structure_provenance.find("ячейка заменена") != std::string::npos);
    CHECK(!moved.reflections.empty());
    const xrd::TheoryReflection* line002 = findReflection(moved, 0, 0, 2);
    CHECK(line002 != nullptr);
    if (line002 != nullptr) {
        CHECK_NEAR(line002->two_theta_deg, expectedTwoTheta002(), 1e-6);
    }

    // неизвестный шаблон — понятная ошибка
    xrd::TheoryRequest unknown = request;
    unknown.structure_template = "нет такого";
    const xrd::TheoryResult bad = xrd::calculateTheory(unknown);
    CHECK(!bad.ok);
    CHECK(bad.error.find("шаблон") != std::string::npos);
}

TEST(theory_input_validation) {
    xrd::TheoryRequest request = hexaferriteRequest();
    request.formula.clear();
    const xrd::TheoryResult no_formula = xrd::calculateTheory(request);
    CHECK(!no_formula.ok);
    CHECK(!no_formula.error.empty());

    request = hexaferriteRequest();
    request.two_theta_max_deg = 3.0;
    const xrd::TheoryResult bad_range = xrd::calculateTheory(request);
    CHECK(!bad_range.ok);

    request = hexaferriteRequest();
    request.space_group = "62";  // ортогональная система: параметров (a, c) недостаточно
    const xrd::TheoryResult orthorhombic = xrd::calculateTheory(request);
    CHECK(!orthorhombic.ok);
    CHECK(orthorhombic.error.find("CIF") != std::string::npos);
}
