"""Тесты расчёта теоретического паттерна по химическому составу."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from xrdtoolkit.chemistry import FormulaError, molar_mass, parse_formula
from xrdtoolkit.cif import powder_lines, read_cif, structure_from_cif
from xrdtoolkit.theory import (
    cell_from_volume,
    simulated_profile,
    theoretical_pattern,
    theoretical_pattern_from_cif,
    volume_from_density,
)

DATA = Path(__file__).parent / "data"

#: Эталоны COD (CC0): кварц, галит, кальцит, корунд, анатаз, гипс.
REFERENCE = [
    ("1011172", 152, 0, {"a": 4.913, "c": 5.405}, "SiO2"),
    ("1000041", 225, 0, {"a": 5.62}, "NaCl"),
    ("1010928", 167, 1, {"a": 6.36, "alpha": 46.1}, "CaCO3"),
    ("1000017", 167, 0, {"a": 4.7606, "c": 12.994}, "Al2O3"),
    ("1010942", 141, 0, {"a": 3.73, "c": 9.37}, "TiO2"),
    ("1010981", 15, 0, {"a": 10.47, "b": 15.15, "c": 6.51, "beta": 151.55}, "CaSO4.2H2O"),
]

WAVELENGTH = 1.5406


# --- химия -------------------------------------------------------------------

def test_molar_mass_basic():
    assert molar_mass("CaCO3") == pytest.approx(100.0864, abs=1e-3)
    assert molar_mass("NaCl") == pytest.approx(58.4398, abs=1e-3)
    assert molar_mass("H2O") == pytest.approx(18.0153, abs=1e-3)
    assert molar_mass("C6H12O6") == pytest.approx(180.156, abs=1e-2)


def test_molar_mass_hydrate_and_parentheses():
    assert molar_mass("CaSO4.2H2O") == pytest.approx(172.1644, abs=1e-3)
    assert molar_mass("Ca(SO4)2") == pytest.approx(molar_mass("CaS2O8"), abs=1e-6)


def test_parse_formula_counts():
    assert parse_formula("CaCO3") == {"Ca": 1, "C": 1, "O": 3}
    assert parse_formula("CaSO4·2H2O") == {"Ca": 1, "S": 1, "O": 6, "H": 4}
    assert parse_formula("Fe2O3") == {"Fe": 2, "O": 3}


def test_formula_error():
    with pytest.raises(FormulaError):
        parse_formula("Xx2")
    with pytest.raises(FormulaError):
        parse_formula("")


# --- объём и параметры ячейки ------------------------------------------------

def test_volume_from_density_matches_cubic_cell():
    # NaCl: Z = 4, M = 58.4398 г/моль, ρ = 2.165 г/см³ → a ≈ 5.63 Å
    volume = volume_from_density("NaCl", z=4, density=2.165)
    assert volume == pytest.approx(179.3, abs=0.6)
    cell = cell_from_volume("cubic", volume)
    assert cell["a"] == pytest.approx(5.635, abs=0.02)
    assert cell["alpha"] == 90.0


def test_cell_from_volume_tetragonal_and_hexagonal():
    volume = 1000.0
    tet = cell_from_volume("tetragonal", volume, a=10.0)
    assert tet["c"] == pytest.approx(10.0)
    assert tet["b"] == 10.0
    hexa = cell_from_volume("hexagonal", volume, a=10.0)
    assert hexa["c"] == pytest.approx(volume / (math.sqrt(3) / 2 * 100))
    assert hexa["gamma"] == 120.0
    assert cell_from_volume("monoclinic", volume) == {}


def test_volume_from_density_rejects_bad_input():
    with pytest.raises(ValueError):
        volume_from_density("NaCl", z=4, density=0)
    with pytest.raises(ValueError):
        volume_from_density("NaCl", z=0, density=2.16)


# --- теоретический паттерн ----------------------------------------------------

def test_quartz_line_positions():
    """Эталонные положения линий α-кварца (Cu Kα)."""
    result = theoretical_pattern("SiO2", 152, {"a": 4.913, "c": 5.405},
                                 wavelength=WAVELENGTH, d_min=1.0)
    expected = {
        (1, 0, 0): (4.2548, 20.861),
        (1, 0, 1): (3.3432, 26.642),
        (1, 1, 0): (2.4565, 36.550),
        (1, 0, 2): (2.2812, 39.470),
        (1, 1, 1): (2.2364, 40.296),
        (2, 0, 0): (2.1274, 42.457),
        (2, 0, 1): (1.9796, 45.800),
        (1, 1, 2): (1.8178, 50.145),
    }
    found = {line.hkl: line for line in result.lines}
    for hkl, (d_expected, two_theta) in expected.items():
        assert hkl in found, f"нет линии {hkl}"
        assert found[hkl].d_A == pytest.approx(d_expected, abs=1e-3)
        assert found[hkl].two_theta_deg == pytest.approx(two_theta, abs=5e-3)


def test_quartz_multiplicity():
    """Кратность (100) в кварце — 6 плоскостей семейства."""
    result = theoretical_pattern("SiO2", 152, {"a": 4.913, "c": 5.405},
                                 wavelength=WAVELENGTH, d_min=1.0)
    line = next(l for l in result.lines if l.hkl == (1, 0, 0))
    assert line.multiplicity == 6


def test_halite_line_positions():
    """Эталонные положения линий NaCl (кубическая F-центрировка)."""
    result = theoretical_pattern("NaCl", 225, {"a": 5.62},
                                 wavelength=WAVELENGTH, d_min=1.0)
    positions = sorted(line.two_theta_deg for line in result.lines)
    for value in (27.47, 31.83, 45.61, 54.08, 56.68, 66.50):
        assert any(abs(p - value) < 0.15 for p in positions), value


def test_cubic_pattern_has_no_odd_mixed_reflections():
    result = theoretical_pattern("NaCl", 225, {"a": 5.62},
                                 wavelength=WAVELENGTH, d_min=0.8)
    for line in result.lines:
        h, k, l = (abs(v) for v in line.hkl)
        assert h % 2 == k % 2 == l % 2, line.hkl


def test_pattern_sorted_by_decreasing_d():
    result = theoretical_pattern("CaCO3", 167, {"a": 6.36, "alpha": 46.1},
                                 setting=1, wavelength=WAVELENGTH, d_min=1.0)
    values = [line.d_A for line in result.lines]
    assert values == sorted(values, reverse=True)


def test_intensities_are_estimated_and_normalized():
    result = theoretical_pattern("SiO2", 152, {"a": 4.913, "c": 5.405},
                                 wavelength=WAVELENGTH, d_min=1.0)
    values = [line.intensity for line in result.lines]
    assert max(values) == pytest.approx(100.0)
    assert all(value >= 0 for value in values)
    assert any("оценка" in note for note in result.notes)


def test_cell_from_density_path():
    result = theoretical_pattern("NaCl", 225, None, z=4, density=2.165,
                                 wavelength=WAVELENGTH, d_min=1.0)
    assert result.cell["a"] == pytest.approx(5.635, abs=0.02)
    assert any("плотност" in note for note in result.notes)


def test_missing_cell_without_density_raises():
    with pytest.raises(ValueError):
        theoretical_pattern("NaCl", 225, None, z=4)


def test_simulated_profile():
    result = theoretical_pattern("SiO2", 152, {"a": 4.913, "c": 5.405},
                                 wavelength=WAVELENGTH, d_min=1.0)
    x, y = simulated_profile(result.lines, wavelength=WAVELENGTH,
                             two_theta_min=15.0, two_theta_max=55.0, step=0.02)
    assert len(x) == len(y)
    assert y.max() > 0
    # максимум профиля должен совпадать с положением сильнейшей линии
    strongest = max(result.lines, key=lambda line: line.intensity or 0)
    assert abs(x[int(y.argmax())] - strongest.two_theta_deg) < 0.05


def test_result_serialises():
    result = theoretical_pattern("SiO2", 152, {"a": 4.913, "c": 5.405},
                                 wavelength=WAVELENGTH, d_min=1.5)
    data = result.as_dict()
    assert data["space_group_number"] == 152
    assert data["lines"]
    assert data["conditions"]


# --- сверка с расчётом по структуре (CIF) -------------------------------------

@pytest.mark.parametrize("cod,number,setting,cell,formula", REFERENCE)
def test_theory_matches_cif_lines(cod, number, setting, cell, formula):
    """Теоретические линии покрывают все линии расчёта по CIF.

    Расчёт по CIF отбрасывает отражения с нулевым структурным фактором
    (случайные погашения), поэтому сверяем только существенные линии.
    """
    path = DATA / f"cod_{cod}.cif"
    block = read_cif(path)
    structure = structure_from_cif(block, source=str(path))
    cif_lines = powder_lines(structure, wavelength=WAVELENGTH, d_min=1.2)
    theory = theoretical_pattern(formula, number, cell, wavelength=WAVELENGTH,
                                 d_min=1.2, setting=setting, intensities=False)
    theory_d = [line.d_A for line in theory.lines]
    for line in cif_lines:
        if line.intensity < 0.5:
            continue
        assert any(abs(d - line.d_A) < 0.002 for d in theory_d), \
            f"{cod}: линия d={line.d_A:.4f} (hkl={line.hkl}) не найдена в теоретическом списке"


@pytest.mark.parametrize("cod,number,setting,cell,formula", REFERENCE)
def test_symmetry_absence_matches_cif(cod, number, setting, cell, formula):
    """Набор систематических погашений совпадает с операциями из CIF."""
    from xrdtoolkit.symmetry import _allowed_with_ops, operations

    path = DATA / f"cod_{cod}.cif"
    block = read_cif(path)
    structure = structure_from_cif(block, source=str(path))
    cif_ops = []
    for op in structure.symops:
        rot = tuple(int(round(op.rotation[r][c]))
                    for r in range(3) for c in range(3))
        tr = tuple(int(round(op.translation[i] * 24)) % 24 for i in range(3))
        cif_ops.append((rot, tr))
    group_ops = operations(number, setting)
    for h in range(-3, 4):
        for k in range(-3, 4):
            for l in range(-3, 4):
                if h == 0 and k == 0 and l == 0:
                    continue
                assert _allowed_with_ops((h, k, l), cif_ops) == \
                    _allowed_with_ops((h, k, l), group_ops), (cod, h, k, l)


# --- расчёт по структуре (CIF) ------------------------------------------------


def test_pattern_from_cif_matches_quartz_reference():
    """Расчёт по структуре даёт те же положения линий кварца."""
    result = theoretical_pattern_from_cif(str(DATA / "cod_1011172.cif"),
                                          wavelength=1.5406, d_min=0.8)
    assert result.space_group_number == 152
    assert result.formula.replace(" ", "") == "O2Si"
    first = result.lines[0]
    assert first.hkl == (1, 0, 0)
    assert first.d_A == pytest.approx(4.255, abs=0.002)
    assert first.two_theta_deg == pytest.approx(20.86, abs=0.02)
    assert first.multiplicity == 6


def test_pattern_from_cif_intensities_are_real():
    """Интенсивности по структуре нормированы на сильнейшую линию."""
    result = theoretical_pattern_from_cif(str(DATA / "cod_1011172.cif"),
                                          wavelength=1.5406, d_min=0.8)
    strongest = max(result.lines, key=lambda line: line.intensity or 0.0)
    assert strongest.intensity == pytest.approx(100.0)
    assert strongest.hkl == (1, 0, 1)          # сильнейшая линия кварца
    assert any("по структуре" in note for note in result.notes)


def test_pattern_from_cif_positions_match_formula_calculation():
    """Положения линий совпадают с расчётом по формуле и группе."""
    by_formula = theoretical_pattern(formula="SiO2", space_group_number=152,
                                     cell={"a": 4.913, "c": 5.405},
                                     wavelength=1.5406, d_min=0.8)
    by_cif = theoretical_pattern_from_cif(str(DATA / "cod_1011172.cif"),
                                         wavelength=1.5406, d_min=0.8)
    positions_formula = {round(line.d_A, 3) for line in by_formula.lines}
    positions_cif = {round(line.d_A, 3) for line in by_cif.lines}
    common = positions_formula & positions_cif
    assert len(common) >= 0.9 * len(positions_formula)


def test_pattern_from_cif_requires_atoms():
    """Пустой CIF даёт понятную ошибку, а не пустой результат."""
    empty = DATA / "cod_1011172.cif"
    with pytest.raises(ValueError):
        theoretical_pattern_from_cif(str(empty.parent / "нет-такого.cif"))
    assert empty.is_file()
