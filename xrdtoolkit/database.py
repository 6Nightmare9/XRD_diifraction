"""Локальная база эталонов (CSV или SQLite) и её чтение.

Формат CSV — по одной строке на отражение:

    phase_id, name, elements, crystal_system, centering, extinction,
    a, b, c, alpha, beta, gamma, space_group, hkl, d_A,
    relative_intensity, intensity_type, rir, source, note

* ``relative_intensity`` — интенсивность эталона, нормированная на 100 для
  сильнейшей линии фазы (тип ``peak_relative``) либо на 100 для сильнейшей
  интегральной площади (тип ``area_relative``);
* ``intensity_type`` — ``peak_relative`` | ``area_relative`` | ``rir``;
* ``rir`` — коэффициент рассеяния фазы по соглашению Хилла–Хоуарда
  (I/Ic, корунд = 100) — может быть пустым, тогда количественный анализ для
  фазы недоступен;
* ``rir_source`` (необязательно) — откуда взят коэффициент: ``powcod`` (из
  таблицы POW COD) или ``structure`` (рассчитан по структуре);
* ``formula``, ``z``, ``zmv`` (необязательно) — формула, число формульных
  единиц в ячейке и константа интенсивности узора ``Z·M·V`` (Хилл, 1990).
  По ``zmv`` выполняется количественный анализ в риетвельдовской форме
  Хилла—Хоуарда, которому не нужны внешние таблицы RIR;
* ``source`` — ``SYNTHETIC-TEACHING`` для учебных синтетических записей.
"""

from __future__ import annotations

import csv
import sqlite3
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from .crystal import d_spacing, two_theta_bragg


@dataclass
class ReferenceReflection:
    hkl: tuple[int, int, int]
    d_A: float
    relative_intensity: float


@dataclass
class ReferencePhase:
    phase_id: str
    name: str
    elements: list[str]
    crystal_system: str
    cell: dict
    centering: str | None
    extinction: str | None
    space_group: str | None
    intensity_type: str
    rir: float | None
    source: str
    note: str
    reflections: list[ReferenceReflection] = field(default_factory=list)
    rir_source: str = ""       # "powcod" | "structure" | ""
    formula: str = ""
    z: int | None = None       # число формульных единиц в ячейке
    zmv: float | None = None   # Z·M·V — константа интенсивности узора

    def two_theta(self, wavelength_A: float) -> list[float]:
        out = []
        for refl in self.reflections:
            tt = two_theta_bragg(refl.d_A, wavelength_A)
            out.append(float("nan") if tt is None else tt)
        return out


def _parse_hkl(text: str) -> tuple[int, int, int]:
    parts = [p for p in str(text).replace(";", ",").split(",") if p.strip() != ""]
    if len(parts) != 3:
        raise ValueError(f"некорректный hkl: {text!r}")
    return (int(parts[0]), int(parts[1]), int(parts[2]))


def _to_float(value, default=None):
    if value is None:
        return default
    text = str(value).strip()
    if text == "" or text.upper() in {"NA", "N/A", "NONE", "NULL"}:
        return default
    return float(text)


def load_reference_db(path: Path) -> list[ReferencePhase]:
    """Читает базу эталонов из CSV или SQLite."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"база эталонов не найдена: {path}")
    if path.suffix.lower() in {".csv", ".txt"}:
        rows = _read_csv_rows(path)
    elif path.suffix.lower() in {".db", ".sqlite", ".sqlite3"}:
        rows = _read_sqlite_rows(path)
    else:
        raise ValueError(
            f"неподдерживаемый формат базы эталонов '{path.suffix}'; "
            "используйте CSV или SQLite"
        )
    return _group_rows(rows)


def _read_csv_rows(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _read_sqlite_rows(path: Path) -> list[dict]:
    conn = sqlite3.connect(str(path))
    try:
        conn.row_factory = sqlite3.Row
        cur = conn.execute("SELECT * FROM references")
        return [dict(row) for row in cur.fetchall()]
    finally:
        conn.close()


def _group_rows(rows: Sequence[dict]) -> list[ReferencePhase]:
    phases: dict[str, ReferencePhase] = {}
    order: list[str] = []
    for row in rows:
        phase_id = str(row.get("phase_id") or "").strip()
        if not phase_id:
            continue
        if phase_id not in phases:
            order.append(phase_id)
            cell = {
                "a": _to_float(row.get("a"), 1.0),
                "b": _to_float(row.get("b")),
                "c": _to_float(row.get("c")),
                "alpha": _to_float(row.get("alpha"), 90.0),
                "beta": _to_float(row.get("beta"), 90.0),
                "gamma": _to_float(row.get("gamma"), 90.0),
            }
            elements = [
                e.strip() for e in str(row.get("elements") or "").replace(";", ",").split(",")
                if e.strip()
            ]
            phases[phase_id] = ReferencePhase(
                phase_id=phase_id,
                name=str(row.get("name") or phase_id),
                elements=elements,
                crystal_system=str(row.get("crystal_system") or "cubic").lower(),
                cell=cell,
                centering=(str(row.get("centering")).upper() if row.get("centering") else None),
                extinction=(str(row.get("extinction")).lower() if row.get("extinction") else None),
                space_group=(str(row.get("space_group")) if row.get("space_group") else None),
                intensity_type=str(row.get("intensity_type") or "peak_relative").lower(),
                rir=_to_float(row.get("rir")),
                rir_source=str(row.get("rir_source") or "").lower(),
                formula=str(row.get("formula") or ""),
                z=int(_to_float(row.get("z"))) if _to_float(row.get("z")) else None,
                zmv=_to_float(row.get("zmv")),
                source=str(row.get("source") or "unknown"),
                note=str(row.get("note") or ""),
            )
        phase = phases[phase_id]
        hkl_text = row.get("hkl")
        if hkl_text is None or str(hkl_text).strip() == "":
            continue
        hkl = _parse_hkl(hkl_text)
        d = _to_float(row.get("d_A"))
        if d is None:
            d = d_spacing(phase.crystal_system, phase.cell, hkl)
        intensity = _to_float(row.get("relative_intensity"), 0.0) or 0.0
        phase.reflections.append(ReferenceReflection(hkl, d, intensity))
    result = [phases[pid] for pid in order]
    for phase in result:
        phase.reflections.sort(key=lambda r: -r.relative_intensity)
    return result


def phase_to_model(phase: ReferencePhase) -> dict:
    """Эталон → модель фазы для xrd-refine (явный список hkl)."""
    return {
        "phase_id": phase.phase_id,
        "name": phase.name,
        "crystal_system": phase.crystal_system,
        "cell": {k: v for k, v in phase.cell.items() if v is not None},
        "hkl": [list(r.hkl) for r in phase.reflections],
        "reference_intensities": [r.relative_intensity for r in phase.reflections],
        "centering": phase.centering,
        "extinction": phase.extinction,
        "source": f"reference_db:{phase.source}",
    }


def filter_phases(
    phases: Sequence[ReferencePhase],
    elements: Sequence[str] | None = None,
    phase_ids: Sequence[str] | None = None,
) -> list[ReferencePhase]:
    """Фильтр по элементам и/или списку кандидатов."""
    out = []
    wanted = {str(p).strip().upper() for p in (phase_ids or []) if str(p).strip()}
    for phase in phases:
        if wanted and phase.phase_id.upper() not in wanted:
            continue
        if elements:
            have = {e.upper() for e in phase.elements}
            if not have or not set(e.upper() for e in elements) & have:
                continue
        out.append(phase)
    return out
