/**
 * @file test_cif.cpp
 * @brief Проверки разбора CIF и расчёта эталона по структуре.
 *
 * Проверяются: разбор тегов и петель, многострочные значения, операции
 * симметрии, раскрытие асимметричной единицы, систематические погашения
 * (центрировка F), порошковые линии и коэффициент рассеяния I/Ic.
 */

#include "test_main.hpp"

#include "xrd/cif.hpp"
#include "xrd/crystal.hpp"
#include "xrd/reference.hpp"
#include "xrd/scattering.hpp"
#include "xrd/space_groups.hpp"

#include <cmath>
#include <map>
#include <string>
#include <vector>

namespace {

/// CIF каменной соли: Fm-3m, Na и Cl; операции симметрии не указаны —
/// они должны быть взяты из таблицы International Tables.
const char* kNaclCif = R"CIF(
# тестовый файл CIF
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

/// CIF корундума: R-3c в гексагональных осях (та же структура, что и встроенный
/// эталон ядра, — по ней проверяется сходимость коэффициента рассеяния).
const char* kCorundumCif = R"CIF(
data_test_corundum
_chemical_name_mineral        'Corundum'
_chemical_formula_sum         'Al2 O3'
_cell_length_a                4.7607
_cell_length_b                4.7607
_cell_length_c                12.9943
_cell_angle_alpha             90
_cell_angle_beta              90
_cell_angle_gamma             120
_cell_formula_units_Z         6
_symmetry_Int_Tables_number   167
_symmetry_space_group_name_H-M 'R -3 c'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na Al 0.0 0.0 0.35216
O  O  0.30624 0.0 0.25
)CIF";

/// CIF с многострочным значением и петлёй из двух столбцов.
const char* kLoopCif = R"CIF(
data_test_loop
_journal_name_full
;
Многострочный текст значения
второй строкой
;
_cell_length_a 4.0
loop_
_atom_site_label
_atom_site_fract_x
Fe1 0.125
Fe2 0.375
)CIF";

/// Ищет линию с заданным межплоскостным расстоянием среди рассчитанных.
const xrd::PowderLine* findBySpacing(const std::vector<xrd::PowderLine>& lines, double d) {
    for (const xrd::PowderLine& line : lines) {
        if (std::abs(line.d_A - d) < 1e-4) return &line;
    }
    return nullptr;
}

}  // namespace

TEST(cif_parse_tags_and_loops) {
    const xrd::CifBlock block = xrd::parseCif(kLoopCif);
    CHECK_STR_EQ(block.name, "test_loop");
    CHECK_STR_EQ(block.get({"_cell_length_a"}), "4.0");
    const std::vector<std::string> labels = block.column({"_atom_site_label"});
    const std::vector<std::string> fx = block.column({"_atom_site_fract_x"});
    CHECK_EQ(labels.size(), static_cast<std::size_t>(2));
    CHECK_EQ(fx.size(), static_cast<std::size_t>(2));
    if (labels.size() == 2 && fx.size() == 2) {
        CHECK_STR_EQ(labels[0], "Fe1");
        CHECK_STR_EQ(fx[1], "0.375");
    }
    // многострочное значение читается целиком
    const std::string text = block.get({"_journal_name_full"});
    CHECK(text.find("Многострочный текст") != std::string::npos);
    CHECK(text.find("второй строкой") != std::string::npos);
}

TEST(cif_symop_parsing) {
    xrd::SymOp op;
    CHECK(xrd::parseSymOp("-x+1/2, y, -z+1/4", op));
    CHECK_EQ(op.rot[0], -1);
    CHECK_EQ(op.rot[1], 0);
    CHECK_EQ(op.rot[2], 0);
    CHECK_EQ(op.rot[4], 1);
    CHECK_EQ(op.rot[8], -1);
    CHECK_NEAR(op.trans[0], 0.5, 1e-12);
    CHECK_NEAR(op.trans[1], 0.0, 1e-12);
    CHECK_NEAR(op.trans[2], 0.25, 1e-12);
}

TEST(cif_structure_fields) {
    const xrd::CifBlock block = xrd::parseCif(kNaclCif);
    const xrd::CifStructure structure = xrd::structureFromCif(block, "test_nacl.cif");
    CHECK_STR_EQ(structure.name, "Halite");
    CHECK_STR_EQ(structure.formula, "Na Cl");
    CHECK(structure.has_space_group_number);
    CHECK_EQ(structure.space_group_number, 225);
    CHECK(structure.has_z);
    CHECK_EQ(structure.z, 4);
    CHECK_NEAR(structure.cell.a, 5.6402, 1e-9);
    CHECK_STR_EQ(structure.system, "cubic");
    CHECK_EQ(structure.atoms.size(), static_cast<std::size_t>(2));
    CHECK_STR_EQ(structure.atoms[0].element, "Na");
    CHECK_STR_EQ(structure.atoms[1].element, "Cl");
    // операции симметрии взяты из таблицы: для Fm-3m их 192
    CHECK_EQ(structure.symops.size(), static_cast<std::size_t>(192));
}

TEST(cif_expand_positions_nacl) {
    const xrd::CifBlock block = xrd::parseCif(kNaclCif);
    const xrd::CifStructure structure = xrd::structureFromCif(block, "test_nacl.cif");
    const std::vector<xrd::AtomPosition> positions = xrd::expandPositions(structure);
    // F-центрировка: 4 Na и 4 Cl в ячейке
    CHECK_EQ(positions.size(), static_cast<std::size_t>(8));
    int sodium = 0;
    int chlorine = 0;
    for (const xrd::AtomPosition& atom : positions) {
        if (atom.element == "Na") ++sodium;
        if (atom.element == "Cl") ++chlorine;
    }
    CHECK_EQ(sodium, 4);
    CHECK_EQ(chlorine, 4);
}

TEST(cif_powder_lines_nacl) {
    const xrd::CifBlock block = xrd::parseCif(kNaclCif);
    const xrd::CifStructure structure = xrd::structureFromCif(block, "test_nacl.cif");
    const std::vector<xrd::PowderLine> lines = xrd::powderLines(structure, 1.5406, 1.0, 24);
    CHECK(!lines.empty());
    // Семейства (100) и (110) погашены центрировкой F: таких линий нет
    CHECK(findBySpacing(lines, 5.6402) == nullptr);
    CHECK(findBySpacing(lines, 5.6402 / std::sqrt(2.0)) == nullptr);
    // (111): d = a/√3
    const xrd::PowderLine* peak111 = findBySpacing(lines, 5.6402 / std::sqrt(3.0));
    CHECK(peak111 != nullptr);
    if (peak111 != nullptr) {
        CHECK_NEAR(peak111->d_A, 5.6402 / std::sqrt(3.0), 1e-6);
        CHECK_NEAR(peak111->two_theta_deg,
                   2.0 * std::asin(1.5406 / (2.0 * peak111->d_A)) * 180.0 /
                       3.14159265358979323846,
                   1e-6);
        CHECK(peak111->intensity > 0.0);
        CHECK(peak111->multiplicity >= 2);
    }
    // (200): d = a/2
    const xrd::PowderLine* peak200 = findBySpacing(lines, 2.8201);
    CHECK(peak200 != nullptr);
    if (peak200 != nullptr) {
        CHECK_NEAR(peak200->d_A, 2.8201, 1e-6);
    }
    // нормировка: сильнейшая линия равна 100
    double strongest = 0.0;
    for (const xrd::PowderLine& line : lines) strongest = std::max(strongest, line.intensity);
    CHECK_NEAR(strongest, 100.0, 1e-9);
}

TEST(cif_scattering_corundum_matches_reference) {
    const xrd::CifBlock block = xrd::parseCif(kCorundumCif);
    const xrd::CifStructure structure = xrd::structureFromCif(block, "test_corundum.cif");
    CHECK_STR_EQ(structure.system, "trigonal");
    const xrd::PhaseScattering phase = xrd::scatteringFromStructure(structure, 1.5406, 0.8, 14);
    const xrd::PhaseScattering reference = xrd::corundumReference(1.5406, 0.8, 14);
    CHECK(phase.scattering > 0.0);
    CHECK(reference.scattering > 0.0);
    // структура из файла совпадает со встроенным эталоном → I/Ic = 100
    CHECK_NEAR(100.0 * phase.scattering / reference.scattering, 100.0, 1e-6);
    CHECK_NEAR(phase.volume_A3, reference.volume_A3, 1e-9);
    CHECK_NEAR(phase.molar_mass, reference.molar_mass, 1e-9);
    CHECK_EQ(phase.z, 6);
    CHECK_NEAR(phase.density, reference.density, 1e-9);
}

TEST(space_groups_lookup) {
    CHECK(!xrd::settingsFor(230).empty());
    CHECK_EQ(xrd::settingsFor(230).size(), static_cast<std::size_t>(1));
    // у группы P 1 в таблице несколько установок (выбор начала координат)
    CHECK(xrd::settingsFor(1).size() >= static_cast<std::size_t>(1));
    CHECK_STR_EQ(xrd::centeringOf(225), "F");
    CHECK_STR_EQ(xrd::centeringOf(167, 0), "R");
    CHECK_STR_EQ(xrd::centeringOf(1), "P");
    CHECK_EQ(xrd::operationsFor(167, 0).size(), static_cast<std::size_t>(36));
    int number = 0;
    int setting = 0;
    CHECK(xrd::spaceGroupNumberFromSymbol("F m -3 m", number, setting));
    CHECK_EQ(number, 225);
    CHECK(xrd::spaceGroupNumberFromSymbol("P 1 21/c 1", number, setting));
    CHECK_EQ(number, 14);
    CHECK(xrd::spaceGroupNumberFromSymbol("R -3 c", number, setting));
    CHECK_EQ(number, 167);
    CHECK(!xrd::spaceGroupNumberFromSymbol("не группа", number, setting));
}

TEST(element_scattering_values) {
    // f₀(0) для кремния: сумма коэффициентов Кромера–Манна
    CHECK_NEAR(xrd::scatteringFactor("Si", 0.0), 13.9976, 1e-6);
    CHECK_EQ(xrd::atomicNumber("Fe"), 26);
    CHECK_NEAR(xrd::atomicMass("O"), 15.999, 1e-9);
    CHECK_NEAR(xrd::scatteringFactor("Si", 0.0) > 0.0, 1.0, 1e-12);
}

TEST(formula_parsing) {
    std::map<std::string, int> counts;
    std::string error;
    CHECK(xrd::parseFormula("Al2 O3", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(2));
    if (counts.size() == 2) {
        CHECK_EQ(counts["Al"], 2);
        CHECK_EQ(counts["O"], 3);
    }
    CHECK(xrd::parseFormula("Ca(SO4)2", counts, error));
    CHECK_EQ(counts["Ca"], 1);
    CHECK_EQ(counts["S"], 2);
    CHECK_EQ(counts["O"], 8);
    CHECK(xrd::parseFormula("CaSO4.2H2O", counts, error));
    CHECK_EQ(counts["Ca"], 1);
    CHECK_EQ(counts["S"], 1);
    CHECK_EQ(counts["O"], 6);
    CHECK_EQ(counts["H"], 4);
    CHECK_NEAR(xrd::molarMass("Al2 O3"), 101.96007714, 1e-6);
    CHECK_NEAR(xrd::molarMass("NaCl"), 58.439769282, 1e-6);
    CHECK(!xrd::parseFormula("Xx2", counts, error));
}

TEST(crystal_system_by_cell) {
    xrd::Cell trigonal;
    trigonal.a = 4.7607;
    trigonal.b = 4.7607;
    trigonal.c = 12.9943;
    trigonal.alpha = 90.0;
    trigonal.beta = 90.0;
    trigonal.gamma = 120.0;
    // тригональная группа в гексагональных осях → гексагональная метрика
    CHECK(xrd::crystalSystemFor("trigonal", trigonal) == xrd::CrystalSystem::Hexagonal);
    xrd::Cell rhombohedral;
    rhombohedral.a = 5.3789;
    rhombohedral.b = 5.3789;
    rhombohedral.c = 5.3789;
    rhombohedral.alpha = 60.0;
    rhombohedral.beta = 60.0;
    rhombohedral.gamma = 60.0;
    CHECK(xrd::crystalSystemFor("trigonal", rhombohedral) == xrd::CrystalSystem::Rhombohedral);
    CHECK(xrd::crystalSystemFor(167, trigonal) == xrd::CrystalSystem::Hexagonal);
    CHECK(xrd::crystalSystemFor(167, rhombohedral) == xrd::CrystalSystem::Rhombohedral);
    CHECK_STR_EQ(xrd::crystalSystemNameByNumber(167), "trigonal");
    CHECK_STR_EQ(xrd::crystalSystemNameByNumber(168), "hexagonal");
    CHECK_STR_EQ(xrd::crystalSystemNameByNumber(225), "cubic");
}
