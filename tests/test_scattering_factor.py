"""Тесты расчёта коэффициента рассеяния фазы по структуре CIF.

Проверяются величины, которые можно сверить с независимыми данными:
плотность фазы (известна из справочников), условие самосогласования
«корунд = 100» и положение сильнейшей линии кварца.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from xrdtoolkit import scattering_factor  # noqa: E402

DATA = ROOT / "tests" / "data"


def _phase(name: str):
    return scattering_factor.scattering_from_cif(DATA / name)


# --- эталон корундума --------------------------------------------------------


def test_corundum_reference_is_self_consistent():
    """Опорный корунд по определению даёт I/Ic = 100."""
    reference = scattering_factor.corundum_reference()
    assert reference.z == 6
    assert reference.formula.replace(" ", "") == "Al2O3"
    assert reference.density == pytest.approx(3.98, rel=0.01)
    assert scattering_factor.rir_iic(reference) == pytest.approx(100.0, rel=1e-6)


def test_cod_corundum_matches_built_in_reference():
    """Структура корундума из COD и встроенный эталон дают один результат."""
    from_cod = _phase("cod_1000017.cif")
    assert scattering_factor.rir_iic(from_cod) == pytest.approx(100.0, rel=0.01)


# --- фазы из COD -------------------------------------------------------------


@pytest.mark.parametrize("filename,density,name", [
    ("cod_1011172.cif", 2.65, "кварц"),
    ("cod_1000041.cif", 2.17, "галит"),
    ("cod_1010928.cif", 2.71, "кальцит"),
])
def test_density_matches_reference_values(filename, density, name):
    phase = _phase(filename)
    assert phase.density == pytest.approx(density, rel=0.03), name


def test_quartz_strongest_line():
    """Сильнейшая линия кварца — (101), d = 3.343 Å, 2θ = 26.64°."""
    phase = _phase("cod_1011172.cif")
    assert phase.peak_d_A == pytest.approx(3.343, rel=1e-3)
    assert phase.peak_two_theta_deg == pytest.approx(26.64, abs=0.02)
    assert phase.peak_multiplicity == 12


def test_scattering_factors_are_positive_and_ordered():
    """Интенсивная фаза даёт больший коэффициент рассеяния."""
    quartz = scattering_factor.rir_iic(_phase("cod_1011172.cif"))
    halite = scattering_factor.rir_iic(_phase("cod_1000041.cif"))
    assert quartz > 0 and halite > 0
    # у галита сильнейшая линия ниже по углу и структура плотнее —
    # коэффициент рассеяния на единицу массы больше
    assert halite > quartz


def test_zmv_constant():
    """Z·M·V — константа интенсивности узора (Хилл, 1990)."""
    phase = _phase("cod_1011172.cif")
    assert phase.z == 3
    assert phase.zmv == pytest.approx(
        3 * phase.molar_mass * phase.volume_A3, rel=1e-6)


def test_incomplete_structure_is_reported():
    """У гипса в CIF не хватает молекул воды — об этом сказано в примечании."""
    phase = _phase("cod_1010981.cif")
    assert any("структура неполна" in note for note in phase.notes)


def test_mu_over_rho_is_attached():
    phase = _phase("cod_1011172.cif")
    assert phase.mu_over_rho == pytest.approx(35.8, rel=0.02)


def test_as_dict_is_serialisable():
    phase = _phase("cod_1011172.cif")
    data = phase.as_dict()
    assert data["formula"].replace(" ", "") == "O2Si"
    assert data["z"] == 3
    assert isinstance(data["peak_hkl"], list)


def test_reference_without_formula_is_reported():
    """Без разборной формулы Z не определить — это отмечается."""
    from xrdtoolkit.cif import CifStructure

    structure = CifStructure(name="пусто", formula="", cell=dict(
        scattering_factor.CORUNDUM_CELL), system="trigonal")
    with pytest.raises(ValueError):
        scattering_factor.scattering_from_structure(structure)
