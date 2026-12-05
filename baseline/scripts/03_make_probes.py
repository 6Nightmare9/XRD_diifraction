#!/usr/bin/env python3
"""Готовит проверочные входные данные для baseline/known_issues.md.

Создаёт (только в каталоге baseline/):

1. baseline/probes/mix_nosigma.xy — копия examples/data/demo_mix_70_30.xy без
   третьего столбца (σ). Нужен, чтобы проверить поведение статистических
   величин (χ², Rexp, GOF) при данных без неопределённостей интенсивностей.

2. baseline/probes/powcod/*.sq — синтетические базы QualX (SQLite) в формате,
   который читает tools/build_rir_table_from_powcod.py:
     * relative_only.sq — таблица отражений только с относительными
       интенсивностями I/Ic (внутри фазы, сильнейшая = 100), колонки I/Ic нет;
     * column_ic.sq     — то же, но относительные интенсивности лежат в
       колонке с именем "Ic" (так они называются в QualX/POW COD);
     * with_rir.sq      — таблица отражений с настоящей колонкой RIR.

Ничего вне baseline/ скрипт не создаёт и не изменяет.
"""

from __future__ import annotations

import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PROBES = ROOT / "baseline" / "probes"


def make_no_sigma() -> Path:
    """Демо-файл без столбца σ."""
    source = ROOT / "examples" / "data" / "demo_mix_70_30.xy"
    target = PROBES / "mix_nosigma.xy"
    target.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    for line in source.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) >= 2:
            lines.append(f"{parts[0]} {parts[1]}")
    target.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return target


def _make_sq(path: Path, columns: list[tuple[str, str]], rows: list[tuple]) -> Path:
    """Создаёт базу QualX: таблица lines с заданными колонками."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        path.unlink()
    connection = sqlite3.connect(path)
    try:
        connection.execute(
            "CREATE TABLE lines (" + ", ".join(f'"{name}" {kind}' for name, kind in columns) + ")"
        )
        placeholders = ", ".join("?" for _ in columns)
        connection.executemany(
            f"INSERT INTO lines VALUES ({placeholders})", rows)
        connection.commit()
    finally:
        connection.close()
    return path


def make_powcod() -> list[Path]:
    """Три синтетические базы POW COD (QualX)."""
    # (h, k, l, d, интенсивность) — внутрифазовая нормировка, сильнейшая = 100.
    reflections = [
        (1, 1, 1, 3.256256, 100.0),
        (2, 0, 0, 2.820000, 55.0),
        (2, 2, 0, 1.994041, 32.0),
        (3, 1, 1, 1.700524, 16.0),
        (4, 0, 0, 1.410000, 6.0),
    ]
    made: list[Path] = []

    # 1) только относительные интенсивности (колонка "I")
    made.append(_make_sq(
        PROBES / "powcod" / "relative_only.sq",
        [("cod_id", "INTEGER"), ("h", "INTEGER"), ("k", "INTEGER"),
         ("l", "INTEGER"), ("d", "REAL"), ("I", "REAL")],
        [(1000017, *row) for row in reflections],
    ))

    # 2) относительные интенсивности в колонке "Ic" (как в QualX/POW COD)
    made.append(_make_sq(
        PROBES / "powcod" / "column_ic.sq",
        [("cod_id", "INTEGER"), ("h", "INTEGER"), ("k", "INTEGER"),
         ("l", "INTEGER"), ("d", "REAL"), ("Ic", "REAL")],
        [(1000017, *row) for row in reflections],
    ))

    # 2b) то же, но для другой фазы (COD-1000041 = NaCl): значение 100 в rir
    #     заведомо не совпадает с коэффициентом рассеяния этой фазы
    made.append(_make_sq(
        PROBES / "powcod" / "column_ic_other.sq",
        [("cod_id", "INTEGER"), ("h", "INTEGER"), ("k", "INTEGER"),
         ("l", "INTEGER"), ("d", "REAL"), ("Ic", "REAL")],
        [(1000041, *row) for row in reflections],
    ))

    # 3) настоящая колонка RIR (коэффициент рассеяния, между фазами)
    made.append(_make_sq(
        PROBES / "powcod" / "with_rir.sq",
        [("cod_id", "INTEGER"), ("h", "INTEGER"), ("k", "INTEGER"),
         ("l", "INTEGER"), ("d", "REAL"), ("I", "REAL"), ("rir", "REAL")],
        [(1000017, *row, rir) for row, rir in zip(reflections, [99.9, 55.0, 32.0, 16.0, 6.0])],
    ))
    return made


def main() -> int:
    target = make_no_sigma()
    print(f"профиль без σ: {target}")
    for path in make_powcod():
        print(f"база POW COD:  {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
