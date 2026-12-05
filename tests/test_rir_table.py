"""Тесты конвертера POW COD → таблица RIR.

Настоящая база POW COD из песочницы недоступна (сервер CNR не отвечает), поэтому
проверки идут на синтетических базах QualX: та же схема SQLite, что и в
распространяемом POW COD (файл ``<cod_id>.sq`` с таблицей отражений).
"""

from __future__ import annotations

import csv
import importlib.util
import sqlite3
import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

_TOOL = ROOT / "tools" / "build_rir_table_from_powcod.py"


def _load_tool():
    spec = importlib.util.spec_from_file_location("build_rir_table_from_powcod", _TOOL)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


tool = _load_tool()


def _make_sq(path: Path, rows: list[tuple], table: str = "reflections",
             columns: str = "h INTEGER, k INTEGER, l INTEGER, d REAL, intensity REAL",
             extra_table: bool = True) -> Path:
    """Создаёт синтетическую базу QualX."""
    connection = sqlite3.connect(path)
    if extra_table:
        connection.execute("CREATE TABLE metadata (cod_id TEXT, formula TEXT)")
        connection.execute("INSERT INTO metadata VALUES ('0', 'H2O')")
    connection.execute(f"CREATE TABLE {table} ({columns})")
    connection.executemany(f"INSERT INTO {table} VALUES (?, ?, ?, ?, ?)", rows)
    connection.commit()
    connection.close()
    return path


# --- разбор одной базы --------------------------------------------------------


def test_relative_intensities_are_not_a_scattering_factor(tmp_path):
    """Относительные интенсивности (I/Ic) нельзя выдавать за RIR.

    Коэффициент рассеяния — величина между фазами (отношение к корундуму в
    смеси 1:1 по массе). Относительные интенсивности нормированы внутри фазы и
    абсолютного масштаба не несут, поэтому в таблицу попадает пустое значение,
    а в ``rir_source`` — ``relative``.
    """
    path = _make_sq(tmp_path / "1011172.sq", [
        (1, 0, 0, 4.25, 20.0),
        (1, 0, 1, 3.34, 100.0),
        (1, 1, 0, 2.45, 50.0),
    ])
    entry = tool.read_entry(path)
    assert entry.cod_id == "1011172"
    assert entry.rir is None
    assert entry.rir_source == "relative"
    assert entry.n_reflections == 3
    assert entry.strongest_hkl == "1 0 1"
    assert "коэффициент рассеяния" in entry.note


def test_existing_rir_column_is_used(tmp_path):
    path = _make_sq(tmp_path / "1000041.sq", [
        (1, 1, 1, 3.24, 100.0),
        (2, 0, 0, 2.81, 30.0),
    ], columns="h INTEGER, k INTEGER, l INTEGER, d REAL, rir REAL")
    entry = tool.read_entry(path)
    assert entry.rir == pytest.approx(100.0)
    assert entry.rir_source == "powcod"


def test_missing_reflection_table_is_reported(tmp_path):
    path = tmp_path / "999.sq"
    connection = sqlite3.connect(path)
    connection.execute("CREATE TABLE atoms (element TEXT, x REAL)")
    connection.commit()
    connection.close()
    entry = tool.read_entry(path)
    assert entry.rir is None
    assert "не найдена таблица отражений" in entry.note


def test_cod_id_taken_from_table_when_present(tmp_path):
    path = tmp_path / "file.sq"
    connection = sqlite3.connect(path)
    connection.execute(
        "CREATE TABLE peaks (cod_id TEXT, h INTEGER, k INTEGER, l INTEGER, intensity REAL)")
    connection.execute("INSERT INTO peaks VALUES ('1234567', 1, 0, 0, 55.0)")
    connection.commit()
    connection.close()
    entry = tool.read_entry(path)
    assert entry.cod_id == "1234567"
    assert entry.rir is None
    assert entry.rir_source == "relative"


def test_hkl_column_as_text(tmp_path):
    path = tmp_path / "2000000.sq"
    connection = sqlite3.connect(path)
    connection.execute("CREATE TABLE refl (hkl TEXT, intensity REAL)")
    connection.executemany("INSERT INTO refl VALUES (?, ?)",
                           [("1 0 1", 80.0), ("2 0 0", 40.0)])
    connection.commit()
    connection.close()
    entry = tool.read_entry(path)
    assert entry.strongest_hkl == "1 0 1"
    assert entry.rir is None
    assert entry.rir_source == "relative"


# --- сборка таблицы -----------------------------------------------------------


def test_build_table_from_directory(tmp_path):
    folder = tmp_path / "powcod"
    folder.mkdir()
    _make_sq(folder / "1011172.sq", [(1, 0, 1, 3.34, 100.0), (1, 0, 0, 4.25, 20.0)])
    _make_sq(folder / "1000041.sq", [(1, 1, 1, 3.24, 100.0), (2, 0, 0, 2.81, 30.0)])
    out = tmp_path / "rir.csv"
    entries, report = tool.build_table(folder)
    assert len(entries) == 2
    # готовой колонки RIR в базах нет — только относительные интенсивности
    assert report["with_rir"] == 0
    assert report["relative_only"] == 2
    tool.write_csv(entries, out)
    rows = list(csv.DictReader(out.open(encoding="utf-8")))
    assert {row["cod_id"] for row in rows} == {"1011172", "1000041"}
    assert all(row["rir_source"] == "relative" for row in rows)
    assert all(row["rir"] == "" for row in rows)


def test_build_table_from_zip(tmp_path):
    archive = tmp_path / "cod.zip"
    with zipfile.ZipFile(archive, "w") as bundle:
        for cod_id in ("1011172", "1000041"):
            source = _make_sq(tmp_path / f"{cod_id}.sq",
                              [(1, 1, 1, 3.2, 100.0), (2, 2, 0, 2.3, 10.0)])
            bundle.write(source, arcname=f"{cod_id}.sq")
    out = tmp_path / "rir.csv"
    code = tool.main(["--input", str(archive), "--out", str(out), "--quiet"])
    # коэффициентов рассеяния в базе нет — код 4, таблица всё равно записана
    assert code == 4
    rows = list(csv.DictReader(out.open(encoding="utf-8")))
    assert len(rows) == 2


def test_build_table_with_rir_column_succeeds(tmp_path):
    folder = tmp_path / "powcod"
    folder.mkdir()
    _make_sq(folder / "1011172.sq", [(1, 0, 1, 3.34, 100.0)],
             columns="h INTEGER, k INTEGER, l INTEGER, d REAL, rir REAL")
    out = tmp_path / "rir.csv"
    code = tool.main(["--input", str(folder), "--out", str(out), "--quiet"])
    assert code == 0
    rows = list(csv.DictReader(out.open(encoding="utf-8")))
    assert rows[0]["rir"] == "100"
    assert rows[0]["rir_source"] == "powcod"


def test_report_contains_problems(tmp_path):
    folder = tmp_path / "powcod"
    folder.mkdir()
    broken = folder / "1.sq"
    connection = sqlite3.connect(broken)
    connection.execute("CREATE TABLE atoms (element TEXT)")
    connection.commit()
    connection.close()
    report_path = tmp_path / "report.json"
    code = tool.main(["--input", str(folder), "--out", str(tmp_path / "rir.csv"),
                      "--report", str(report_path), "--quiet"])
    assert code == 4                      # ни одной записи с RIR
    report = report_path.read_text(encoding="utf-8")
    assert "не найдена таблица отражений" in report


def test_missing_source_returns_error(tmp_path):
    assert tool.main(["--input", str(tmp_path / "нет"), "--out", str(tmp_path / "x.csv")]) == 2


# --- совместимость с конвертером COD -----------------------------------------


def test_rir_table_is_accepted_by_cod_converter(tmp_path):
    """Таблица RIR подставляется в базу эталонов без правок формата."""
    cod_tool_path = ROOT / "tools" / "build_reference_db_from_cod.py"
    spec = importlib.util.spec_from_file_location("build_reference_db_from_cod", cod_tool_path)
    cod_tool = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = cod_tool
    spec.loader.exec_module(cod_tool)

    rir_csv = tmp_path / "rir.csv"
    rir_csv.write_text("cod_id,rir\n1011172,46.5\n", encoding="utf-8")
    cif = ROOT / "tests" / "data" / "cod_1011172.cif"
    out = tmp_path / "db.csv"
    code = cod_tool.main(["--cif", str(cif), "--rir-csv", str(rir_csv),
                          "--out", str(out), "--cache-dir", "", "--offline"])
    assert code == 0
    rows = list(csv.DictReader(out.open(encoding="utf-8")))
    assert {row["rir"] for row in rows} == {"46.5"}
    assert {row["rir_source"] for row in rows} == {"powcod"}


def test_cod_converter_computes_rir_from_structure(tmp_path):
    """Без внешней таблицы коэффициент рассеяния считается по структуре."""
    cod_tool_path = ROOT / "tools" / "build_reference_db_from_cod.py"
    spec = importlib.util.spec_from_file_location("build_reference_db_from_cod2",
                                                  cod_tool_path)
    cod_tool = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = cod_tool
    spec.loader.exec_module(cod_tool)

    cif = ROOT / "tests" / "data" / "cod_1000017.cif"      # корунд
    out = tmp_path / "db.csv"
    code = cod_tool.main(["--cif", str(cif), "--out", str(out),
                          "--cache-dir", "", "--offline"])
    assert code == 0
    rows = list(csv.DictReader(out.open(encoding="utf-8")))
    assert rows
    value = float(rows[0]["rir"])
    assert rows[0]["rir_source"] == "structure"
    # корунд — опорная фаза: её коэффициент рассеяния равен 100
    assert value == pytest.approx(100.0, rel=0.01)
    assert rows[0]["z"] == "6"
    assert float(rows[0]["zmv"]) > 0
