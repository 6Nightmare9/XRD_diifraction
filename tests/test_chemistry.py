"""Тесты разбора химической формулы в Python-зеркале ядра.

Правила разбора — те же, что в ядре C++ (core/src/reference.cpp,
``classifyDot`` и ``parseFormula``):

* разделители частей формулы — только «·», «*», «–», «—»;
* ASCII-точка внутри скобок всегда десятичная;
* ASCII-точка, после которой нет цифр, разделяет части;
* ASCII-точка перед ЦЕЛЫМ числом без ведущих нулей, за которым идёт вода
  (состав ровно H2O), разделяет части — при условии, что перед точкой стоит
  формула из двух и более элементов (legacy-запись гидрата «CaSO4.2H2O»);
* во всех остальных случаях ASCII-точка десятичная;
* коэффициент элемента может отделяться от элемента пробелом;
* нулевые коэффициенты в состав не входят.

Набор входов — тот же, что в core/tests/test_cif.cpp, чтобы расхождения
ядра и Python-зеркала ловились одинаково.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from xrdtoolkit import absorption  # noqa: E402
from xrdtoolkit.chemistry import (  # noqa: E402
    FormulaError,
    cod_formula,
    molar_mass,
    parse_formula,
)


# --- три записи одного состава ------------------------------------------------


@pytest.mark.parametrize("formula", [
    "Co1.5 Fe16.5 O27 Sr",
    "Co1.50Fe16.50O27Sr",
    "Co1.5Fe16.5O27Sr",
])
def test_three_records_give_one_composition(formula):
    counts = parse_formula(formula)
    assert counts == {"Co": 1.5, "Fe": 16.5, "O": 27.0, "Sr": 1.0}
    assert molar_mass(formula) == pytest.approx(1529.4395916, rel=1e-9)


# --- гидраты -------------------------------------------------------------------


@pytest.mark.parametrize("formula", [
    "CaSO4.2H2O",
    "CaSO4*2H2O",
    "CaSO4\u00b72H2O",
    "CaSO4\u20132H2O",
    "CaSO4\u20142H2O",
])
def test_hydrate_records(formula):
    assert parse_formula(formula) == {"Ca": 1.0, "S": 1.0, "O": 6.0, "H": 4.0}
    assert molar_mass(formula) == pytest.approx(172.1644, rel=1e-9)


@pytest.mark.parametrize("formula,expected", [
    ("CaSO4.10H2O", {"Ca": 1.0, "S": 1.0, "O": 14.0, "H": 20.0}),
    ("CaSO4.21H2O", {"Ca": 1.0, "S": 1.0, "O": 25.0, "H": 42.0}),
    ("CuSO4.5H2O", {"Cu": 1.0, "S": 1.0, "O": 9.0, "H": 10.0}),
    ("Al2(SO4)3.18H2O", {"Al": 2.0, "S": 3.0, "O": 30.0, "H": 36.0}),
    ("Na2CO3.10H2O", {"Na": 2.0, "C": 1.0, "O": 13.0, "H": 20.0}),
    ("K2SO4\u00b7Al2(SO4)3\u00b724H2O",
     {"K": 2.0, "Al": 2.0, "S": 4.0, "O": 40.0, "H": 48.0}),
    ("K2SO4.Al2(SO4)3.24H2O",
     {"K": 2.0, "Al": 2.0, "S": 4.0, "O": 40.0, "H": 48.0}),
])
def test_hydrate_multipliers(formula, expected):
    assert parse_formula(formula) == expected


# --- компактная дробная запись и группы ----------------------------------------


@pytest.mark.parametrize("formula,expected", [
    ("Co1.5Fe2O3", {"Co": 1.5, "Fe": 2.0, "O": 3.0}),
    ("H2.5O", {"H": 2.5, "O": 1.0}),
    ("(SO4)0.5", {"S": 0.5, "O": 2.0}),
    ("(NH4)2.5", {"N": 2.5, "H": 10.0}),
    ("Pb O (Fe2 O3)6", {"Pb": 1.0, "Fe": 12.0, "O": 19.0}),
    ("Fe1.95Mn0.05", {"Fe": 1.95, "Mn": 0.05}),
    ("Zn0.57 Fe0.43", {"Zn": 0.57, "Fe": 0.43}),
])
def test_compact_fractional_and_groups(formula, expected):
    assert parse_formula(formula) == expected


# --- дробный коэффициент перед «водой» -----------------------------------------


@pytest.mark.parametrize("formula,expected", [
    ("Co1.5H2O", {"Co": 1.5, "H": 2.0, "O": 1.0}),
    ("Co1.5\u00b7H2O", {"Co": 1.5, "H": 2.0, "O": 1.0}),
    ("Fe0.5H2O", {"Fe": 0.5, "H": 2.0, "O": 1.0}),
    ("Na0.5H2O", {"Na": 0.5, "H": 2.0, "O": 1.0}),
    ("C0.5H2O", {"C": 0.5, "H": 2.0, "O": 1.0}),
    ("O2.5H2O", {"O": 3.5, "H": 2.0}),
    (".5H2O", {"H": 2.0, "O": 1.0}),
])
def test_fractional_coefficient_before_water(formula, expected):
    """Перед точкой один элемент — точка десятичная, элемент не обнуляется."""
    assert parse_formula(formula) == expected


def test_dot_record_equals_middle_dot_record():
    """Одна и та же стехиометрия читается одинаково — с точкой и с «·»."""
    assert parse_formula("Co1.5H2O") == parse_formula("Co1.5\u00b7H2O")
    assert parse_formula("Fe0.5H2O") == parse_formula("Fe0.5\u00b7H2O")


# --- подправила legacy-записи гидрата -------------------------------------------


@pytest.mark.parametrize("formula,expected", [
    # H2O2 — не вода (H:O = 1:1): точка десятичная.
    ("CaSO4.2H2O2", {"Ca": 1.0, "S": 1.0, "O": 6.2, "H": 2.0}),
    # В «воде» есть посторонний элемент: точка десятичная.
    ("CaSO4.2H2O Fe", {"Ca": 1.0, "S": 1.0, "O": 5.2, "H": 2.0, "Fe": 1.0}),
    # За цифрами идёт вторая точка — число дробное.
    ("Co1.5.2H2O", {"Co": 1.5, "H": 2.0, "O": 1.0}),
    # То же правило, но перед точкой два элемента: без него первая точка была
    # бы разделителем (legacy-запись гидрата).
    ("CaSO4.2.5H2O", {"Ca": 1.0, "S": 1.0, "O": 9.2, "H": 10.0}),
])
def test_hydrate_dot_subrules(formula, expected):
    assert parse_formula(formula) == expected


# --- ведущие нули и нулевые коэффициенты ----------------------------------------


def test_leading_zero_multiplier_is_decimal():
    """«.05» — не целое число: точка десятичная, ведущий ноль не теряется."""
    assert parse_formula("CuSO4.05H2O") == {
        "Cu": 1.0, "S": 1.0, "O": 5.05, "H": 2.0}
    assert parse_formula("CaSO4.007H2O") == {
        "Ca": 1.0, "S": 1.0, "O": 5.007, "H": 2.0}


def test_zero_coefficients_are_dropped():
    """Нулевой коэффициент в состав не входит: «CaSO4.0H2O» — это CaSO4."""
    counts = parse_formula("CaSO4.0H2O")
    assert counts == {"Ca": 1.0, "S": 1.0, "O": 4.0}
    assert "H" not in counts
    assert cod_formula("CaSO4.0H2O") == "Ca O4 S"
    # Если после отбрасывания нулей состав пуст — формула не разбирается.
    with pytest.raises(FormulaError):
        parse_formula("Fe0")
    with pytest.raises(FormulaError):
        parse_formula("H0")


# --- пробел перед коэффициентом --------------------------------------------------


def test_coefficient_may_be_separated_by_space():
    """Коэффициент может отделяться от элемента пробелом."""
    assert parse_formula("Fe 2 O 3") == {"Fe": 2.0, "O": 3.0}
    counts = parse_formula("Co 1.5 Fe 16.5 O 27 Sr 1")
    assert counts == {"Co": 1.5, "Fe": 16.5, "O": 27.0, "Sr": 1.0}
    assert molar_mass("Co 1.5 Fe 16.5 O 27 Sr 1") == pytest.approx(
        1529.4395916, rel=1e-9)
    # Пробелы на состав не влияют.
    assert counts == parse_formula("Co1.5Fe16.5O27Sr1")


# --- ошибки разбора ---------------------------------------------------------------


def test_unbalanced_paren_is_an_error():
    """Лишняя закрывающая скобка — ошибка (как в ядре C++)."""
    with pytest.raises(FormulaError):
        parse_formula("Ca)SO4")
    with pytest.raises(FormulaError):
        parse_formula("Xx2")


# --- соглашение COD ----------------------------------------------------------------


def test_cod_formula_contracts():
    assert cod_formula("CaSO4.2H2O") == "Ca H4 O6 S"
    assert cod_formula("K2SO4\u00b7Al2(SO4)3\u00b724H2O") == "Al2 H48 K2 O40 S4"
    assert cod_formula("Co1.5Fe16.5O27Sr") == "Co1.5 Fe16.5 O27 Sr"


# --- μ/ρ: совпадение с ядром C++ ---------------------------------------------------


#: μ/ρ из ядра C++ (core/src/absorption.cpp, phaseMuOverRho) при λ = 1,5406 Å.
CORE_MU_OVER_RHO = {
    "Zn0.57 Fe0.43": 153.05245845204158,
    "Co2.165 Fe15.835 O27 Sr": 210.08282324105733,
    "Co1.5 Fe16.5 O27 Sr": 209.47319232677393,
    "Fe1.95Mn0.05": 300.10063349816608,
    "CaSO4.2H2O": 63.234502397835847,
    "CaSO4.0H2O": 77.27370838943564,
    "Fe 2 O 3": 213.88007485035183,
    "Al2 O3": 31.555925916274816,
}


@pytest.mark.parametrize("formula,expected", sorted(CORE_MU_OVER_RHO.items()))
def test_mu_over_rho_matches_core(formula, expected):
    """Python-зеркало считает μ/ρ по дробным коэффициентам — как ядро."""
    value = absorption.phase_mu_over_rho(formula, wavelength_A=1.5406)
    assert value == pytest.approx(expected, rel=1e-12)


def test_mu_over_rho_keeps_fractional_elements():
    """Дробный состав не округляется до целых (Fe в «Fe1.95Mn0.05» не теряется)."""
    value = absorption.phase_mu_over_rho("Fe1.95Mn0.05", wavelength_A=1.5406)
    assert value == pytest.approx(300.10063349816608, rel=1e-12)
    # Массовая доля Mn — по дробному коэффициенту, а не по нулю.
    total = absorption.mu_over_rho("Mn", 8.0478) * 0.05
    assert total > 0.0
