/**
 * @file test_cif.cpp
 * @brief Проверки разбора CIF и расчёта эталона по структуре.
 *
 * Проверяются: разбор тегов и петель, многострочные значения, операции
 * симметрии, раскрытие асимметричной единицы, систематические погашения
 * (центрировка F), порошковые линии и коэффициент рассеяния I/Ic.
 */

#include "test_main.hpp"
#include "test_paths.hpp"

#include "xrd/cif.hpp"
#include "xrd/crystal.hpp"
#include "xrd/reference.hpp"
#include "xrd/scattering.hpp"
#include "xrd/space_groups.hpp"

#include <algorithm>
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
    std::map<std::string, double> counts;
    std::string error;
    CHECK(xrd::parseFormula("Al2 O3", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(2));
    if (counts.size() == 2) {
        CHECK_NEAR(counts["Al"], 2.0, 1e-12);
        CHECK_NEAR(counts["O"], 3.0, 1e-12);
    }
    CHECK(xrd::parseFormula("Ca(SO4)2", counts, error));
    CHECK_NEAR(counts["Ca"], 1.0, 1e-12);
    CHECK_NEAR(counts["S"], 2.0, 1e-12);
    CHECK_NEAR(counts["O"], 8.0, 1e-12);
    CHECK(xrd::parseFormula("CaSO4.2H2O", counts, error));
    CHECK_NEAR(counts["Ca"], 1.0, 1e-12);
    CHECK_NEAR(counts["S"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 6.0, 1e-12);
    CHECK_NEAR(counts["H"], 4.0, 1e-12);
    CHECK_NEAR(xrd::molarMass("Al2 O3"), 101.96007714, 1e-6);
    CHECK_NEAR(xrd::molarMass("NaCl"), 58.439769282, 1e-6);
    CHECK(!xrd::parseFormula("Xx2", counts, error));
}

TEST(formula_fractional_coefficients_are_preserved) {
    // Состав W-гексаферрита из реального CIF: дробные коэффициенты должны
    // дойти до молярной массы без округления.
    std::map<std::string, double> counts;
    std::string error;
    REQUIRE(xrd::parseFormula("Co2.165 Fe15.835 O27 Sr", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(4));
    CHECK_NEAR(counts["Co"], 2.165, 1e-12);
    CHECK_NEAR(counts["Fe"], 15.835, 1e-12);
    CHECK_NEAR(counts["O"], 27.0, 1e-12);
    CHECK_NEAR(counts["Sr"], 1.0, 1e-12);
    // Молярная масса по таблице атомных масс ядра: 1531,4931 г/моль.
    // Допуск учитывает округление таблицы (ожидаемое значение 1531,49).
    CHECK_NEAR(xrd::molarMass("Co2.165 Fe15.835 O27 Sr"), 1531.493107876, 0.05);
    // Формула без дробных коэффициентов считается по-старому: у неё
    // своё соотношение Fe/Co, поэтому и своя молярная масса.
    CHECK_NEAR(xrd::molarMass("SrCo2Fe16O27"), 1530.9835888, 0.05);
}

TEST(formula_ascii_dot_rule) {
    // Зафиксированное правило чтения ASCII-точки:
    //   * точка внутри скобок всегда десятичная — структура группы важнее;
    //   * точка, после которой нет цифр, разделяет части формулы;
    //   * точка перед целым числом, за которым идёт вода (H2O), разделяет
    //     части: это legacy-запись гидрата;
    //   * во всех остальных случаях точка десятичная, число относится к
    //     тому же элементу.
    std::map<std::string, double> counts;
    std::string error;

    // Неоднозначная запись: «5» читается как множитель следующей части,
    // поэтому получается гидрат CuSO4·5H2O (O9, H10), а не дробный O4,5.
    REQUIRE(xrd::parseFormula("CuSO4.5H2O", counts, error));
    CHECK_NEAR(counts["Cu"], 1.0, 1e-12);
    CHECK_NEAR(counts["S"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 9.0, 1e-12);
    CHECK_NEAR(counts["H"], 10.0, 1e-12);

    // Однозначная запись гидрата (средняя точка) читается так же.
    counts.clear();
    REQUIRE(xrd::parseFormula("CuSO4\xc2\xb7" "5H2O", counts, error));
    CHECK_NEAR(counts["Cu"], 1.0, 1e-12);
    CHECK_NEAR(counts["S"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 9.0, 1e-12);
    CHECK_NEAR(counts["H"], 10.0, 1e-12);

    // Реальная дробная формула из CIF: точка десятичная.
    counts.clear();
    REQUIRE(xrd::parseFormula("Co2.165 Fe15.835 O27 Sr", counts, error));
    CHECK_NEAR(counts["Co"], 2.165, 1e-12);
    CHECK_NEAR(counts["Fe"], 15.835, 1e-12);

    // Дробная запись без пробела: целая часть 1, дробная 95 (> 20) —
    // точка десятичная.
    counts.clear();
    REQUIRE(xrd::parseFormula("Fe1.95Mn0.05", counts, error));
    CHECK_NEAR(counts["Fe"], 1.95, 1e-12);
    CHECK_NEAR(counts["Mn"], 0.05, 1e-12);

    // Дробная запись с нулевой целой частью — тоже десятичная.
    counts.clear();
    REQUIRE(xrd::parseFormula("Zn0.57 Fe0.43", counts, error));
    CHECK_NEAR(counts["Zn"], 0.57, 1e-12);
    CHECK_NEAR(counts["Fe"], 0.43, 1e-12);

    // Дробные коэффициенты внутри скобок.
    counts.clear();
    REQUIRE(xrd::parseFormula("(Zn0.57 Fe0.43) (Zn0.43 Fe1.57) O4", counts, error));
    CHECK_NEAR(counts["Zn"], 1.0, 1e-12);
    CHECK_NEAR(counts["Fe"], 2.0, 1e-12);
    CHECK_NEAR(counts["O"], 4.0, 1e-12);
}

TEST(formula_ascii_dot_is_space_independent) {
    // Один и тот же состав, записанный по-разному, читается одинаково:
    // ни пробелы, ни хвостовые нули на разбор ASCII-точки не влияют.
    const char* const formulas[] = {"Co1.5 Fe16.5 O27 Sr", "Co1.50Fe16.50O27Sr",
                                    "Co1.5Fe16.5O27Sr"};
    for (const char* formula : formulas) {
        std::map<std::string, double> counts;
        std::string error;
        REQUIRE(xrd::parseFormula(formula, counts, error));
        CHECK_EQ(counts.size(), static_cast<std::size_t>(4));
        CHECK_NEAR(counts["Co"], 1.5, 1e-12);
        CHECK_NEAR(counts["Fe"], 16.5, 1e-12);
        CHECK_NEAR(counts["O"], 27.0, 1e-12);
        CHECK_NEAR(counts["Sr"], 1.0, 1e-12);
        // Молярная масса одинакова для всех трёх записей: 1529,4396 г/моль.
        CHECK_NEAR(xrd::molarMass(formula), 1529.4395916, 1e-4);
    }
}

TEST(formula_hydrate_dot_multiplier) {
    // Legacy-запись гидрата: точка перед целым множителем, за которым идёт
    // вода. Числового порога («дробная часть больше 20») больше нет.
    std::map<std::string, double> counts;
    std::string error;
    REQUIRE(xrd::parseFormula("CaSO4.1H2O", counts, error));
    CHECK_NEAR(counts["Ca"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 5.0, 1e-12);
    CHECK_NEAR(counts["H"], 2.0, 1e-12);

    counts.clear();
    REQUIRE(xrd::parseFormula("CaSO4.2H2O", counts, error));
    CHECK_NEAR(counts["O"], 6.0, 1e-12);
    CHECK_NEAR(counts["H"], 4.0, 1e-12);

    counts.clear();
    REQUIRE(xrd::parseFormula("CaSO4.10H2O", counts, error));
    CHECK_NEAR(counts["O"], 14.0, 1e-12);
    CHECK_NEAR(counts["H"], 20.0, 1e-12);

    counts.clear();
    REQUIRE(xrd::parseFormula("CaSO4.21H2O", counts, error));
    CHECK_NEAR(counts["O"], 25.0, 1e-12);
    CHECK_NEAR(counts["H"], 42.0, 1e-12);

    counts.clear();
    REQUIRE(xrd::parseFormula("CuSO4.5H2O", counts, error));
    CHECK_NEAR(counts["Cu"], 1.0, 1e-12);
    CHECK_NEAR(counts["S"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 9.0, 1e-12);
    CHECK_NEAR(counts["H"], 10.0, 1e-12);

    // Однозначная запись гидрата (средняя точка) читается так же.
    counts.clear();
    REQUIRE(xrd::parseFormula("CuSO4\xc2\xb7" "5H2O", counts, error));
    CHECK_NEAR(counts["Cu"], 1.0, 1e-12);
    CHECK_NEAR(counts["S"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 9.0, 1e-12);
    CHECK_NEAR(counts["H"], 10.0, 1e-12);

    // Точка-разделитель в середине формулы: части читаются как при «·».
    counts.clear();
    REQUIRE(xrd::parseFormula("K2SO4.Al2(SO4)3.24H2O", counts, error));
    CHECK_NEAR(counts["K"], 2.0, 1e-12);
    CHECK_NEAR(counts["S"], 4.0, 1e-12);
    CHECK_NEAR(counts["O"], 40.0, 1e-12);
    CHECK_NEAR(counts["Al"], 2.0, 1e-12);
    CHECK_NEAR(counts["H"], 48.0, 1e-12);
}

TEST(formula_compact_decimal_and_group_multiplier) {
    // Компактная запись без пробелов: точка десятичная, если после неё не
    // начинается целый множитель с водой.
    std::map<std::string, double> counts;
    std::string error;
    REQUIRE(xrd::parseFormula("Co1.5Fe2O3", counts, error));
    CHECK_NEAR(counts["Co"], 1.5, 1e-12);
    CHECK_NEAR(counts["Fe"], 2.0, 1e-12);
    CHECK_NEAR(counts["O"], 3.0, 1e-12);

    // Дробный множитель группы.
    counts.clear();
    REQUIRE(xrd::parseFormula("(SO4)0.5", counts, error));
    CHECK_NEAR(counts["S"], 0.5, 1e-12);
    CHECK_NEAR(counts["O"], 2.0, 1e-12);

    counts.clear();
    REQUIRE(xrd::parseFormula("(NH4)2.5", counts, error));
    CHECK_NEAR(counts["N"], 2.5, 1e-12);
    CHECK_NEAR(counts["H"], 10.0, 1e-12);

    // Целый множитель группы не путается с десятичной точкой.
    counts.clear();
    REQUIRE(xrd::parseFormula("Pb O (Fe2 O3)6", counts, error));
    CHECK_NEAR(counts["Pb"], 1.0, 1e-12);
    CHECK_NEAR(counts["Fe"], 12.0, 1e-12);
    CHECK_NEAR(counts["O"], 19.0, 1e-12);

    counts.clear();
    REQUIRE(xrd::parseFormula("H2.5O", counts, error));
    CHECK_NEAR(counts["H"], 2.5, 1e-12);
    CHECK_NEAR(counts["O"], 1.0, 1e-12);
}

TEST(formula_legacy_hydrate_needs_two_elements) {
    // Точка перед водой — разделитель частей только тогда, когда перед точкой
    // стоит формула из двух и более элементов. Иначе («Co1.5H2O») точка
    // десятичная: дробный коэффициент элемента не обнуляется, а запись
    // читается так же, как запись через среднюю точку.
    std::map<std::string, double> counts;
    std::string error;

    REQUIRE(xrd::parseFormula("Co1.5H2O", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(3));
    CHECK_NEAR(counts["Co"], 1.5, 1e-12);
    CHECK_NEAR(counts["H"], 2.0, 1e-12);
    CHECK_NEAR(counts["O"], 1.0, 1e-12);

    // Та же стехиометрия через среднюю точку — тот же состав.
    counts.clear();
    REQUIRE(xrd::parseFormula("Co1.5\xc2\xb7" "H2O", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(3));
    CHECK_NEAR(counts["Co"], 1.5, 1e-12);
    CHECK_NEAR(counts["H"], 2.0, 1e-12);
    CHECK_NEAR(counts["O"], 1.0, 1e-12);

    // Дробный коэффициент элемента не обнуляется.
    counts.clear();
    REQUIRE(xrd::parseFormula("Fe0.5H2O", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(3));
    CHECK_NEAR(counts["Fe"], 0.5, 1e-12);
    CHECK_NEAR(counts["H"], 2.0, 1e-12);
    CHECK_NEAR(counts["O"], 1.0, 1e-12);

    counts.clear();
    REQUIRE(xrd::parseFormula("Na0.5H2O", counts, error));
    CHECK_NEAR(counts["Na"], 0.5, 1e-12);
    CHECK_NEAR(counts["H"], 2.0, 1e-12);
    CHECK_NEAR(counts["O"], 1.0, 1e-12);

    counts.clear();
    REQUIRE(xrd::parseFormula("C0.5H2O", counts, error));
    CHECK_NEAR(counts["C"], 0.5, 1e-12);
    CHECK_NEAR(counts["H"], 2.0, 1e-12);
    CHECK_NEAR(counts["O"], 1.0, 1e-12);

    // Перед точкой один элемент: «O2.5H2O» — дробный коэффициент кислорода
    // (O = 2,5 + 1 из воды, H = 2), а не гидрат.
    counts.clear();
    REQUIRE(xrd::parseFormula("O2.5H2O", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(2));
    CHECK_NEAR(counts["O"], 3.5, 1e-12);
    CHECK_NEAR(counts["H"], 2.0, 1e-12);

    // Точка в начале записи: перед точкой нет элементов, поэтому точка
    // десятичная, а ведущее число ни к чему не относится («·H2O»).
    counts.clear();
    REQUIRE(xrd::parseFormula(".5H2O", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(2));
    CHECK_NEAR(counts["H"], 2.0, 1e-12);
    CHECK_NEAR(counts["O"], 1.0, 1e-12);

    // С двумя элементами перед точкой legacy-запись гидрата работает.
    counts.clear();
    REQUIRE(xrd::parseFormula("CaSO4.2H2O", counts, error));
    CHECK_NEAR(counts["Ca"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 6.0, 1e-12);
    CHECK_NEAR(counts["H"], 4.0, 1e-12);
}

TEST(formula_hydrate_dot_subrules) {
    // Подправила legacy-записи гидрата: «вода» — это ровно H2O, без
    // посторонних элементов и с отношением H:O = 2:1.
    std::map<std::string, double> counts;
    std::string error;

    // H2O2 — не вода: отношение H:O = 1:1, точка десятичная.
    REQUIRE(xrd::parseFormula("CaSO4.2H2O2", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(4));
    CHECK_NEAR(counts["Ca"], 1.0, 1e-12);
    CHECK_NEAR(counts["S"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 6.2, 1e-12);
    CHECK_NEAR(counts["H"], 2.0, 1e-12);

    // В «воде» есть посторонний элемент (Fe) — точка десятичная.
    counts.clear();
    REQUIRE(xrd::parseFormula("CaSO4.2H2O Fe", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(5));
    CHECK_NEAR(counts["Ca"], 1.0, 1e-12);
    CHECK_NEAR(counts["S"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 5.2, 1e-12);
    CHECK_NEAR(counts["H"], 2.0, 1e-12);
    CHECK_NEAR(counts["Fe"], 1.0, 1e-12);

    // За цифрами идёт вторая точка — число дробное, точка десятичная.
    counts.clear();
    REQUIRE(xrd::parseFormula("Co1.5.2H2O", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(3));
    CHECK_NEAR(counts["Co"], 1.5, 1e-12);
    CHECK_NEAR(counts["H"], 2.0, 1e-12);
    CHECK_NEAR(counts["O"], 1.0, 1e-12);

    // То же правило, но перед точкой два элемента: без него первая точка была
    // бы разделителем (legacy-запись гидрата). Состав: «CaSO4.2» и «5H2O».
    counts.clear();
    REQUIRE(xrd::parseFormula("CaSO4.2.5H2O", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(4));
    CHECK_NEAR(counts["Ca"], 1.0, 1e-12);
    CHECK_NEAR(counts["S"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 9.2, 1e-12);
    CHECK_NEAR(counts["H"], 10.0, 1e-12);
}

TEST(formula_leading_zero_multiplier_is_decimal) {
    // Множитель с ведущим нулём («.05») — не целое число: точка десятичная,
    // ведущий ноль множителя не теряется.
    std::map<std::string, double> counts;
    std::string error;

    REQUIRE(xrd::parseFormula("CuSO4.05H2O", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(4));
    CHECK_NEAR(counts["Cu"], 1.0, 1e-12);
    CHECK_NEAR(counts["S"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 5.05, 1e-12);
    CHECK_NEAR(counts["H"], 2.0, 1e-12);

    counts.clear();
    REQUIRE(xrd::parseFormula("CaSO4.007H2O", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(4));
    CHECK_NEAR(counts["Ca"], 1.0, 1e-12);
    CHECK_NEAR(counts["S"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 5.007, 1e-12);
    CHECK_NEAR(counts["H"], 2.0, 1e-12);
}

TEST(formula_zero_coefficients_are_dropped) {
    // Нулевой коэффициент в состав не входит: «CaSO4.0H2O» — это CaSO4.
    std::map<std::string, double> counts;
    std::string error;
    REQUIRE(xrd::parseFormula("CaSO4.0H2O", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(3));
    CHECK_NEAR(counts["Ca"], 1.0, 1e-12);
    CHECK_NEAR(counts["S"], 1.0, 1e-12);
    CHECK_NEAR(counts["O"], 4.0, 1e-12);
    CHECK(counts.find("H") == counts.end());

    // Если после отбрасывания нулей состав пуст — формула не разбирается.
    CHECK(!xrd::parseFormula("Fe0", counts, error));
    CHECK(!xrd::parseFormula("H0", counts, error));
}

TEST(formula_coefficient_may_be_separated_by_space) {
    // Коэффициент может отделяться от элемента пробелом.
    std::map<std::string, double> counts;
    std::string error;

    REQUIRE(xrd::parseFormula("Fe 2 O 3", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(2));
    CHECK_NEAR(counts["Fe"], 2.0, 1e-12);
    CHECK_NEAR(counts["O"], 3.0, 1e-12);

    counts.clear();
    REQUIRE(xrd::parseFormula("Co 1.5 Fe 16.5 O 27 Sr 1", counts, error));
    CHECK_EQ(counts.size(), static_cast<std::size_t>(4));
    CHECK_NEAR(counts["Co"], 1.5, 1e-12);
    CHECK_NEAR(counts["Fe"], 16.5, 1e-12);
    CHECK_NEAR(counts["O"], 27.0, 1e-12);
    CHECK_NEAR(counts["Sr"], 1.0, 1e-12);
    CHECK_NEAR(xrd::molarMass("Co 1.5 Fe 16.5 O 27 Sr 1"), 1529.4395916, 1e-4);

    // Пробелы на состав не влияют: та же запись без них даёт то же самое.
    counts.clear();
    REQUIRE(xrd::parseFormula("Co1.5Fe16.5O27Sr1", counts, error));
    CHECK_NEAR(counts["Co"], 1.5, 1e-12);
    CHECK_NEAR(counts["Fe"], 16.5, 1e-12);
    CHECK_NEAR(counts["O"], 27.0, 1e-12);
    CHECK_NEAR(counts["Sr"], 1.0, 1e-12);
}

TEST(cif_fractional_composition_matches_structure) {
    // Реальный CIF W-гексаферрита: состав формулы и состав структуры
    // (с учётом смешанных позиций Fe/Co и дробных заселённостей) должны
    // совпадать — предупреждения о неполноте структуры быть не должно.
    const std::string path = xrdtest::testDataFile("data/cif/57_SrWCo2_Match.cif").string();
    xrd::CifBlock block;
    std::string error;
    REQUIRE(xrd::readCif(path, block, error));
    const xrd::CifStructure structure = xrd::structureFromCif(block, path);
    CHECK_STR_EQ(structure.formula, "Co2.165 Fe15.835 O27 Sr");
    CHECK_EQ(structure.z, 2);

    const std::vector<xrd::AtomPosition> positions = xrd::expandPositions(structure);
    const std::map<std::string, double> actual = xrd::cellComposition(positions);
    // Смешанная позиция Fe/Co учитывается по заселённости: Fe 31,67 и
    // Co 4,33 атома на ячейку (15,835 и 2,165 на формульную единицу).
    CHECK_NEAR(actual.at("Fe"), 31.67, 0.01);
    CHECK_NEAR(actual.at("Co"), 4.33, 0.01);
    CHECK_NEAR(actual.at("O"), 54.0, 0.01);
    CHECK_NEAR(actual.at("Sr"), 2.0, 0.01);

    std::map<std::string, double> counts;
    REQUIRE(xrd::parseFormula(structure.formula, counts, error));
    const std::map<std::string, double> expected =
        xrd::expectedCellComposition(counts, static_cast<double>(structure.z));
    CHECK(xrd::compositionDiff(expected, actual, 0.1, 0.01).empty());

    const xrd::PhaseScattering phase = xrd::scatteringFromStructure(structure, 1.5406, 1.0, 24);
    CHECK(phase.notes.empty());
    CHECK_EQ(phase.z, 2);
    CHECK_NEAR(phase.molar_mass, 1531.493107876, 0.05);
    // Плотность: Z·M/(N_A·V) при V = 985,23 Å³.
    CHECK_NEAR(phase.density, 5.1625, 0.01);
}

TEST(cif_incomplete_structure_is_reported) {
    // Та же структура, но без одного сайта кислорода: предупреждение о
    // неполноте структуры должно остаться.
    const std::string path = xrdtest::testDataFile("data/cif/57_SrWCo2_Match.cif").string();
    xrd::CifBlock block;
    std::string error;
    REQUIRE(xrd::readCif(path, block, error));
    xrd::CifStructure structure = xrd::structureFromCif(block, path);
    structure.atoms.erase(
        std::remove_if(structure.atoms.begin(), structure.atoms.end(),
                       [](const xrd::CifAtom& atom) { return atom.label == "O7"; }),
        structure.atoms.end());
    const xrd::PhaseScattering phase = xrd::scatteringFromStructure(structure, 1.5406, 1.0, 24);
    bool warned = false;
    for (const std::string& note : phase.notes) {
        if (note.find("неполна") != std::string::npos && note.find("O") != std::string::npos) {
            warned = true;
        }
    }
    CHECK(warned);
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
