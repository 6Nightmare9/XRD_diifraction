"""Тесты массовых коэффициентов поглощения (NIST XCOM, встроенная таблица).

Данные лежат внутри пакета (``xrdtoolkit/data/attenuation.json``), поэтому
проверки не требуют интернета. Ожидаемые значения — из самой таблицы NIST
(раздел Table 3, элементарные среды).
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from xrdtoolkit import absorption  # noqa: E402


# --- значения из таблицы NIST ------------------------------------------------


@pytest.mark.parametrize("symbol,energy_keV,expected", [
    ("Si", 1.0, 1570.0),      # узлы таблицы NIST: 1.00000E-03 МэВ
    ("Si", 1.5, 535.5),
    ("Si", 8.0, 64.68),
    ("Si", 20.0, 4.464),
    ("O", 8.0, 11.63),
    ("Al", 8.0, 50.33),
    ("Cu", 8.0, 52.55),
])
def test_element_values_match_nist(symbol, energy_keV, expected):
    value = absorption.mu_over_rho(symbol, energy_keV)
    assert value == pytest.approx(expected, rel=0.02)


def test_table_is_embedded_and_complete():
    assert absorption.DATA_PATH.is_file()
    symbols = absorption.element_symbols()
    # базовые элементы минералов должны быть на месте
    for symbol in ("H", "C", "O", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
                   "K", "Ca", "Ti", "Fe", "Cu", "Zn", "Ba", "Pb"):
        assert symbol in symbols
    assert len(symbols) >= 90


def test_unknown_element_raises():
    with pytest.raises(KeyError):
        absorption.mu_over_rho("Xx", 8.0)


# --- интерполяция и абсорбционные края ---------------------------------------


def test_interpolation_between_table_nodes():
    low = absorption.mu_over_rho("Si", 8.0)       # 64.68
    high = absorption.mu_over_rho("Si", 10.0)     # 33.89
    middle = absorption.mu_over_rho("Si", 9.0)
    assert low > middle > high
    # интерполяция логарифмическая: в геометрическом среднем энергий
    # получается геометрическое среднее значений
    energy = math.sqrt(8.0 * 10.0)
    value = absorption.mu_over_rho("Si", energy)
    assert value == pytest.approx(math.sqrt(low * high), rel=0.01)


def test_absorption_edge_jump():
    """За краем поглощение резко растёт (K-край железа — 7.112 кэВ)."""
    below = absorption.mu_over_rho("Fe", 7.10)
    above = absorption.mu_over_rho("Fe", 7.20)
    assert above > below * 3


def test_energy_from_wavelength():
    assert absorption.energy_from_wavelength(1.5406) == pytest.approx(8.0478, abs=1e-3)
    assert absorption.energy_from_wavelength(0.71073) == pytest.approx(17.44, abs=0.01)


def test_mu_over_rho_from_wavelength_matches_energy():
    by_energy = absorption.mu_over_rho("Si", absorption.energy_from_wavelength(1.5406))
    by_wavelength = absorption.mu_over_rho_from_wavelength("Si", 1.5406)
    assert by_energy == pytest.approx(by_wavelength)


# --- коэффициенты для веществ ------------------------------------------------


@pytest.mark.parametrize("formula,expected", [
    ("SiO2", 35.9),
    ("Al2O3", 31.6),
    ("NaCl", 74.8),
])
def test_phase_values_match_literature(formula, expected):
    value = absorption.phase_mu_over_rho(formula, wavelength_A=1.5406)
    assert value == pytest.approx(expected, rel=0.03)


def test_phase_value_is_mass_weighted():
    """μ/ρ вещества — средневзвешенное по массовым долям элементов."""
    quartz = absorption.phase_mu_over_rho("SiO2", energy_keV=8.04)
    si = absorption.mu_over_rho("Si", 8.04)
    o = absorption.mu_over_rho("O", 8.04)
    share_si = 28.0855 / 60.0833
    share_o = 31.998 / 60.0833
    assert quartz == pytest.approx(share_si * si + share_o * o, rel=1e-4)


def test_absorption_correction_factor():
    value = absorption.absorption_correction(10.0)
    assert value == pytest.approx(1.0 / 11.0)
    assert 0.0 < value < 1.0


def test_formula_required():
    with pytest.raises(ValueError):
        absorption.phase_mu_over_rho(None, energy_keV=8.0)
