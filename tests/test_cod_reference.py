"""Тесты офлайн-конвертера COD → база эталонов.

Проверяются:
* нормализация химических формул к соглашению COD;
* разбор CIF: ячейка, пространственная группа, кристаллическая система,
  определение ромбоэдрической установки;
* метрика триклинальной и моноклинной ячеек;
* сборка CSV базы эталонов из локального CIF (полностью офлайн);
* сквозная идентификация: профиль, построенный по эталону COD, должен
  находиться в базе ``data/reference_db_cod_sample.csv``.
"""

from __future__ import annotations

import csv
import importlib.util
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from xrdtoolkit.analyze import score_phase, select_phases  # noqa: E402
from xrdtoolkit.cif import (  # noqa: E402
    crystal_system_of,
    parse_cif,
    powder_lines,
    structure_from_cif,
    trigonal_setting,
)
from xrdtoolkit.crystal import d_spacing, metric_tensor  # noqa: E402
from xrdtoolkit.database import load_reference_db  # noqa: E402
from xrdtoolkit.signal import detect_peaks  # noqa: E402

DB_COD = ROOT / "data" / "reference_db_cod_sample.csv"

# --- загрузка конвертера как модуля (он лежит в tools/, а не в пакете) ------

_TOOL = ROOT / "tools" / "build_reference_db_from_cod.py"


def _load_tool():
    spec = importlib.util.spec_from_file_location("build_reference_db_from_cod", _TOOL)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module      # нужен для @dataclass
    spec.loader.exec_module(module)
    return module


tool = _load_tool()


# --- эталонный CIF: тригональная группа в гексагональных осях ---------------

QUARTZ_CIF = """data_test_quartz
_chemical_name_mineral           'Quartz test'
_chemical_name_systematic        'Silicon dioxide'
_chemical_formula_sum            'O2 Si'
_symmetry_Int_Tables_number      152
_symmetry_space_group_name_H-M   'P 31 2 1'
_cell_length_a                   4.9134
_cell_length_b                   4.9134
_cell_length_c                   5.4052
_cell_angle_alpha                90
_cell_angle_beta                 90
_cell_angle_gamma                120
loop_
_symmetry_equiv_pos_as_xyz
'x,y,z'
'-y,x-y,z+1/3'
'-x+y,-x,z+2/3'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Si1 Si 0.4697 0.0000 0.0000 1.0
O1 O 0.4135 0.2669 0.1191 1.0
"""

CALCITE_CIF = """data_test_calcite
_chemical_name_mineral           'Calcite test'
_chemical_formula_sum            'C Ca O3'
_space_group_IT_number           167
_symmetry_space_group_name_H-M   'R -3 c :H'
_cell_length_a                   6.3614
_cell_length_b                   6.3614
_cell_length_c                   6.3614
_cell_angle_alpha                46.10
_cell_angle_beta                 46.10
_cell_angle_gamma                46.10
loop_
_symmetry_equiv_pos_as_xyz
'x,y,z'
'-y,x-y,z+1/3'
'-x+y,-x,z+2/3'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Ca1 Ca 0.0000 0.0000 0.0000 1.0
C1 C 0.2500 0.2500 0.2500 1.0
O1 O 0.2500 0.2500 0.7500 1.0
"""


# --- формулы -----------------------------------------------------------------

@pytest.mark.parametrize("formula,expected", [
    ("NaCl", "Cl Na"),
    ("Al2O3", "Al2 O3"),
    ("CaCO3", "C Ca O3"),
    ("SiO2", "O2 Si"),
    ("H2SO4", "H2 O4 S"),
    ("CaSO4·2H2O", "Ca H4 O6 S"),
    ("CaSO4.2H2O", "Ca H4 O6 S"),
    ("Ca(SO4)2", "Ca O8 S2"),
    ("K2SO4·Al2(SO4)3·24H2O", "Al2 H48 K2 O40 S4"),
    ("Fe2O3", "Fe2 O3"),
])
def test_cod_formula_normalization(formula, expected):
    assert tool.cod_formula(formula) == expected


def test_cod_formula_empty():
    assert tool.cod_formula("") == ""
    assert tool.cod_formula("нет формулы") == ""


# --- разбор CIF --------------------------------------------------------------

def test_cif_structure_fields():
    block = parse_cif(QUARTZ_CIF)
    structure = structure_from_cif(block)
    assert structure.name == "Quartz test"
    assert structure.formula == "O2 Si"
    assert structure.space_group_number == 152
    assert structure.space_group.strip() == "P 31 2 1"
    assert structure.crystal_system == "trigonal"
    assert structure.centering == "P"
    assert len(structure.atoms) == 2
    assert {a.element for a in structure.atoms} == {"Si", "O"}
    assert structure.cell["a"] == pytest.approx(4.9134, abs=1e-6)
    assert structure.cell["gamma"] == pytest.approx(120.0, abs=1e-6)


def test_rhombohedral_setting_detected():
    """У кальцита ячейка ромбоэдрическая — метрика должна быть другой."""
    block = parse_cif(CALCITE_CIF)
    structure = structure_from_cif(block)
    assert structure.crystal_system == "rhombohedral"
    assert trigonal_setting(structure.cell) == "rhombohedral"
    assert trigonal_setting({"alpha": 90.0, "beta": 90.0, "gamma": 120.0}) == "trigonal"


def test_space_group_number_from_alternative_tag():
    """Номер группы может лежать в ``_space_group_IT_number``."""
    block = parse_cif(CALCITE_CIF)
    assert block.get("_symmetry_Int_Tables_number") is None
    structure = structure_from_cif(block)
    assert structure.space_group_number == 167


@pytest.mark.parametrize("number,symbol,expected", [
    (167, "R -3 c :H", "trigonal"),
    (141, "I 41/a m d :1", "tetragonal"),
    (225, "F m -3 m", "cubic"),
    (15, "C 1 2/c 1", "monoclinic"),
    (62, "P n m a", "orthorhombic"),
    (1, "P 1", "triclinic"),
])
def test_crystal_system_by_number(number, symbol, expected):
    assert crystal_system_of(number, symbol) == expected


@pytest.mark.parametrize("symbol,expected", [
    ("R -3 c :H", "trigonal"),
    ("I 41/a m d :1", "tetragonal"),
    ("F m -3 m", "cubic"),
    ("P 21/c", "monoclinic"),
    ("P 21 21 21", "orthorhombic"),
    ("P m", "monoclinic"),
    ("P m m m", "orthorhombic"),
    ("P 63/m m c", "hexagonal"),
    ("F d -3 m", "cubic"),
    ("C 1 2/c 1", "monoclinic"),
])
def test_crystal_system_by_symbol_fallback(symbol, expected):
    assert crystal_system_of(None, symbol) == expected


# --- метрика -----------------------------------------------------------------

def _reference_metric(a, b, c, alpha, beta, gamma):
    """Метрический тензор из независимой формулы (через матрицу базисов)."""
    ca, cb, cg = (math.cos(math.radians(v)) for v in (alpha, beta, gamma))
    sg = math.sin(math.radians(gamma))
    volume = a * b * c * math.sqrt(1 + 2 * ca * cb * cg - ca ** 2 - cb ** 2 - cg ** 2)
    basis = np.array([
        [a, b * cg, c * cb],
        [0.0, b * sg, c * (ca - cb * cg) / sg],
        [0.0, 0.0, volume / (a * b * sg)],
    ])
    return basis.T @ basis


@pytest.mark.parametrize("cell,system", [
    ({"a": 7.1, "b": 8.2, "c": 9.3, "alpha": 78.0, "beta": 85.0, "gamma": 97.0}, "triclinic"),
    ({"a": 5.0, "b": 6.0, "c": 7.0, "beta": 100.0}, "monoclinic"),
])
def test_metric_matches_reference(cell, system):
    reference = _reference_metric(
        cell["a"], cell["b"], cell["c"],
        cell.get("alpha", 90.0), cell.get("beta", 90.0), cell.get("gamma", 90.0),
    )
    assert np.allclose(metric_tensor(system, cell), reference, atol=1e-10)
    inverse = np.linalg.inv(reference)
    for hkl in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (1, 1, 1)]:
        vector = np.array(hkl, dtype=float)
        expected = 1.0 / math.sqrt(float(vector @ inverse @ vector))
        assert d_spacing(system, cell, hkl) == pytest.approx(expected, abs=1e-10)


def test_monoclinic_angle_between_a_and_c():
    """В моноклинной ячейке (ось b) угол β — между осями a и c."""
    cell = {"a": 5.0, "b": 6.0, "c": 7.0, "beta": 100.0}
    metric = metric_tensor("monoclinic", cell)
    assert metric[0, 2] == pytest.approx(5.0 * 7.0 * math.cos(math.radians(100.0)))
    assert metric[1, 1] == pytest.approx(36.0)
    assert metric[0, 1] == pytest.approx(0.0)


# --- сборка базы из локального CIF ------------------------------------------

def test_build_phase_rows_from_cif(tmp_path):
    cif_path = tmp_path / "123456.cif"
    cif_path.write_text(QUARTZ_CIF, encoding="utf-8")
    out = tmp_path / "db.csv"
    code = tool.main([
        "--cif", str(cif_path),
        "--out", str(out),
        "--cache-dir", "",
        "--offline",
    ])
    assert code == 0
    assert out.is_file()
    rows = list(csv.DictReader(out.open(encoding="utf-8")))
    assert rows, "база не должна быть пустой"
    header = set(rows[0]) == set(tool.COLUMNS)
    assert header
    phase = rows[0]
    assert phase["phase_id"] == "COD-123456"
    assert phase["crystal_system"] == "trigonal"
    assert phase["space_group"] == "P 31 2 1"
    assert phase["rir"] != "", "коэффициент рассеяния должен считаться по структуре"
    assert phase["rir_source"] == "structure"
    assert "коэффициент рассеяния" in phase["note"]
    assert float(phase["relative_intensity"]) > 0
    # сильнейшая линия кварца (101) — d = 3,343 Å
    strongest = max(rows, key=lambda r: float(r["relative_intensity"]))
    assert float(strongest["d_A"]) == pytest.approx(3.343, abs=0.01)


def test_build_phase_rows_with_external_rir(tmp_path):
    cif_path = tmp_path / "123456.cif"
    cif_path.write_text(QUARTZ_CIF, encoding="utf-8")
    rir_table = tmp_path / "rir.csv"
    rir_table.write_text("cod_id,rir\n123456,46.5\n", encoding="utf-8")
    out = tmp_path / "db.csv"
    code = tool.main([
        "--cif", str(cif_path),
        "--rir-csv", str(rir_table),
        "--out", str(out),
        "--cache-dir", "",
        "--offline",
    ])
    assert code == 0
    rows = list(csv.DictReader(out.open(encoding="utf-8")))
    assert {r["rir"] for r in rows} == {"46.5"}
    assert "внешней таблицы" in rows[0]["note"]


def test_download_cif_uses_cache(tmp_path, monkeypatch):
    """CIF скачивается один раз и дальше берётся из кэша."""
    calls: list[str] = []

    def fake_get(url, timeout=60.0):
        calls.append(url)
        return b"data_test\n_cell_length_a 5.0\n"

    monkeypatch.setattr(tool, "_http_get", fake_get)
    cache = tmp_path / "cache"
    path = tool.download_cif("1000041", cache)
    assert path.is_file()
    assert calls == ["https://www.crystallography.net/cod/1000041.cif"]
    tool.download_cif("1000041", cache)
    assert len(calls) == 1, "второй раз файл должен браться из кэша"


def test_search_cod_normalizes_formula_and_limits(monkeypatch):
    urls: list[str] = []

    def fake_get(url, timeout=60.0):
        urls.append(url)
        return b'[{"file":"1000041"},{"file":"1011172"},{"file":"1010928"}]'

    monkeypatch.setattr(tool, "_http_get", fake_get)
    found = tool.search_cod(formula="NaCl", limit=2)
    assert [entry["file"] for entry in found] == ["1000041", "1011172"]
    assert "formula=Cl+Na" in urls[0]
    assert "format=json" in urls[0]


def test_offline_mode_does_not_touch_network(tmp_path, monkeypatch):
    """В офлайн-режиме сеть не трогаем: ни скачивания, ни поиска."""
    def _boom(*_args, **_kwargs):  # pragma: no cover - сюда попадать не должны
        raise AssertionError("в офлайн-режиме обращение к сети недопустимо")

    monkeypatch.setattr(tool, "_http_get", _boom)
    cif_path = tmp_path / "123456.cif"
    cif_path.write_text(QUARTZ_CIF, encoding="utf-8")
    out = tmp_path / "db.csv"
    code = tool.main([
        "--cif", str(cif_path),
        "--id", "1000041",
        "--formula", "CaCO3",
        "--out", str(out),
        "--cache-dir", "",
        "--offline",
    ])
    assert code == 0
    rows = list(csv.DictReader(out.open(encoding="utf-8")))
    # локальный CIF обработан, сеть не трогали
    assert {r["phase_id"] for r in rows} == {"COD-123456"}


def test_skipped_records_are_reported(tmp_path):
    bad = tmp_path / "999999.cif"
    bad.write_text("data_bad\n_chemical_formula_sum 'X'\n", encoding="utf-8")
    report_path = tmp_path / "report.json"
    out = tmp_path / "db.csv"
    code = tool.main([
        "--cif", str(bad),
        "--out", str(out),
        "--cache-dir", "",
        "--offline",
        "--report", str(report_path),
    ])
    assert code == 0
    import json
    report = json.loads(report_path.read_text(encoding="utf-8"))
    assert report["skipped"], "пропуск должен быть зафиксирован в отчёте"
    assert report["phases"] == []


# --- демо-база и идентификация ------------------------------------------------

def test_sample_db_exists():
    assert DB_COD.is_file(), "нет демонстрационной базы COD"


def test_sample_db_structure():
    phases = load_reference_db(DB_COD)
    ids = {p.phase_id for p in phases}
    assert {"COD-1000041", "COD-1011172", "COD-1010928"} <= ids
    for phase in phases:
        assert phase.reflections, f"у фазы {phase.phase_id} нет отражений"
        assert phase.rir is not None, "коэффициент рассеяния рассчитан по структуре"
        assert phase.rir_source == "structure"
        assert phase.source == "COD"
    # корунд — опорная фаза: его коэффициент равен 100
    corundum = next(p for p in phases if p.phase_id == "COD-1000017")
    assert corundum.rir == pytest.approx(100.0, rel=0.01)


def test_cod_pattern_is_identified():
    """Профиль, построенный по эталону COD, должен находиться самой базой."""
    phases = {p.phase_id: p for p in load_reference_db(DB_COD)}
    halite = phases["COD-1000041"]
    from xrdtoolkit.crystal import pseudo_voigt, two_theta_bragg

    x = np.arange(10.0, 80.0, 0.005)
    y = np.zeros_like(x)
    for refl in halite.reflections:
        two_theta = two_theta_bragg(refl.d_A, 1.5406)
        if two_theta is None:
            continue
        y += refl.relative_intensity * pseudo_voigt(x, two_theta, 0.12, 0.5)
    peaks = detect_peaks(
        x, y, y, np.zeros_like(y),
        {"threshold_mode": "fraction", "min_height_fraction": 0.02,
         "min_prominence": 0.02, "min_distance_deg": 0.3},
        wavelength_A=1.5406,
    )
    assert len(peaks) >= 5
    cfg = {"analyze": {"position_tolerance_deg": 0.03, "min_score": 60.0,
                       "min_matches": 3}}
    candidates = [score_phase(p, peaks, 1.5406, cfg) for p in phases.values()]
    accepted, _ = select_phases(candidates, peaks, cfg)
    assert any(c.phase.phase_id == "COD-1000041" for c in accepted), \
        "галит из COD-базы не идентифицирован на собственном профиле"


def test_powder_lines_of_quartz_fixture():
    structure = structure_from_cif(parse_cif(QUARTZ_CIF))
    lines = powder_lines(structure, wavelength=1.5406, d_min=1.0, max_index=12)
    assert lines
    strongest = lines[0]
    assert strongest.d_A == pytest.approx(3.343, abs=0.01)
    assert strongest.intensity == pytest.approx(100.0, abs=1e-6)
