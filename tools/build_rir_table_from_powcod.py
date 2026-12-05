#!/usr/bin/env python3
"""Сборка таблицы коэффициентов рассеяния из базы POW COD.

POW COD — открытая производная от COD, в которой для каждой фазы посчитаны
относительные интенсивности отражений (по Хуббарду, 1976). Пакет выкладывается
на сайте CNR как ZIP с файлами QualX ``<cod_id>.sq`` — это SQLite-базы, по
одной на фазу.

Скрипт читает такую базу (ZIP, папку или отдельный ``.sq``) и строит таблицу
``cod_id,rir`` — ровно тот формат, который принимает конвертер
``tools/build_reference_db_from_cod.py`` (опция ``--rir-csv``).

Схема внутри ``.sq`` в разных выпусках POW COD отличается, поэтому скрипт
не полагается на конкретные имена таблиц: он разбирает состав базы и сам
находит таблицу отражений и нужные колонки. Если найти их не удалось —
скрипт честно сообщает об этом и завершается с ненулевым кодом, а не
записывает выдуманные значения.

Разница двух величин, которую важно понимать:

* **Коэффициент рассеяния (I/Ic)** — величина *между* фазами: отношение
  интегрированных интенсивностей сильнейших линий фазы и корундума в смеси
  1:1 по массе (определение ICDD). Только она годится для
  количественного анализа по Хиллу—Хоуарду.
* **Относительные интенсивности (I/Ic)** — величина *внутри* фазы: нормировка
  на сильнейшую линию (100). Абсолютного масштаба они не несут, поэтому
  коэффициент рассеяния из них получить нельзя.

Поэтому, если в базе есть готовая колонка RIR, она используется как есть; если
есть только относительные интенсивности, значение **не подставляется** — в
таблицу попадает пусто, а в колонку ``rir_source`` — ``relative``, чтобы
сборщик базы COD посчитал коэффициент рассеяния по структуре сам.

Примеры:

    python tools/build_rir_table_from_powcod.py --input powcod.zip \\
        --out data/powcod_rir.csv --report data/powcod_rir_report.json

    # объединить с уже собранной базой COD
    python tools/build_reference_db_from_cod.py --id 1011172 1000041 \\
        --out data/reference_db_cod.csv --rir-csv data/powcod_rir.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sqlite3
import sys
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

#: Псевдонимы колонок в базах POW COD (приводятся к нижнему регистру).
COLUMN_ALIASES = {
    "cod_id": ("cod_id", "codid", "cod", "phase_id", "phaseid", "id", "number", "cod_number"),
    "h": ("h", "hkl_h", "index_h", "h_index", "hkil_h"),
    "k": ("k", "hkl_k", "index_k", "k_index", "hkil_k"),
    "l": ("l", "hkl_l", "index_l", "l_index", "hkil_l"),
    "hkl": ("hkl", "hkl_list", "hkl_string", "reflection", "refl", "indices"),
    "d": ("d", "dspacing", "d_spacing", "dsp", "spacing", "d_obs", "dcalc"),
    "intensity": ("intensity", "i", "int", "rel_intensity", "relative_intensity",
                  "peak_intensity", "i_rel", "irel", "y", "counts"),
    "rir": ("rir", "riratio", "ri_ratio", "i_ic", "i_over_ic", "reference_intensity",
            "relative_intensity_ratio", "ic", "iic"),
    "formula": ("formula", "chemical_formula", "formula_sum", "composition", "name"),
}

#: Таблицы, которые заведомо не содержат отражений.
SKIP_TABLE_HINTS = ("atom", "element", "occupanc", "setting", "symmetry", "cell_info")


@dataclass
class Entry:
    """Результат разбора одной фазы POW COD."""

    cod_id: str
    rir: float | None = None
    formula: str = ""
    strongest_hkl: str = ""
    n_reflections: int = 0
    source: str = ""
    note: str = ""
    rir_source: str = ""   # "powcod" — готовая колонка RIR; "relative" — только I/Ic
    extra: dict = field(default_factory=dict)


def _normalize(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(name or "").strip().lower()).strip("_")


def _pick_column(columns: list[str], role: str) -> str | None:
    """Ищет колонку по псевдонимам роли."""
    normalized = {_normalize(c): c for c in columns}
    blocked = set(COLUMN_ALIASES["hkl"]) if role in ("h", "k", "l") else set()
    for alias in COLUMN_ALIASES[role]:
        if alias in normalized and alias not in blocked:
            return normalized[alias]
    for key, original in normalized.items():
        if key in blocked:
            continue
        if any(key.startswith(alias) or key.endswith(alias) for alias in COLUMN_ALIASES[role]):
            return original
    return None


def _hkl_text(row: dict, h_col: str | None, k_col: str | None, l_col: str | None,
              hkl_col: str | None) -> str:
    """Собирает запись hkl из строки таблицы."""
    if hkl_col and hkl_col in row and str(row[hkl_col]).strip():
        return str(row[hkl_col]).strip()
    parts = []
    for column in (h_col, k_col, l_col):
        if column and column in row and row[column] is not None:
            try:
                parts.append(str(int(round(float(row[column])))))
            except (TypeError, ValueError):
                parts.append(str(row[column]))
    return " ".join(parts)


def read_entry(db_path: Path) -> Entry:
    """Читает одну базу QualX и возвращает RIR фазы."""
    entry = Entry(cod_id=db_path.stem, source=db_path.name)
    connection = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        connection.row_factory = sqlite3.Row
        tables = [row[0] for row in connection.execute(
            "SELECT name FROM sqlite_master WHERE type='table'")]
        if not tables:
            entry.note = "в базе нет таблиц"
            return entry
        for table in tables:
            lowered = table.lower()
            if any(hint in lowered for hint in SKIP_TABLE_HINTS):
                continue
            columns = [row[1] for row in connection.execute(
                f'PRAGMA table_info("{table}")')]
            if not columns:
                continue
            hkl_col = _pick_column(columns, "hkl")
            h_col = None if hkl_col else _pick_column(columns, "h")
            k_col = None if hkl_col else _pick_column(columns, "k")
            l_col = None if hkl_col else _pick_column(columns, "l")
            rir_col = _pick_column(columns, "rir")
            int_col = _pick_column(columns, "intensity")
            if rir_col is None and int_col is None:
                continue
            rows = [dict(row) for row in connection.execute(f'SELECT * FROM "{table}"')]
            if not rows:
                continue
            entry.n_reflections = len(rows)
            id_col = _pick_column(columns, "cod_id")
            if id_col:
                for row in rows:
                    value = row[id_col]
                    if value not in (None, ""):
                        entry.cod_id = str(value).strip()
                        break
            formula_col = _pick_column(columns, "formula")
            if formula_col:
                for row in rows:
                    value = row[formula_col]
                    if value not in (None, ""):
                        entry.formula = str(value).strip()
                        break
            values = []
            for row in rows:
                column = rir_col or int_col
                raw = row[column]
                if raw in (None, ""):
                    continue
                try:
                    values.append((float(raw), row))
                except (TypeError, ValueError):
                    continue
            if not values:
                entry.note = "в таблице отражений нет числовых интенсивностей"
                continue
            strongest = max(values, key=lambda item: item[0])
            if rir_col:
                entry.rir = float(strongest[0])
                entry.rir_source = "powcod"
                if entry.rir <= 0:
                    entry.rir = None
                    entry.rir_source = ""
                    entry.note = "колонка RIR содержит неположительные значения"
            else:
                # В базе есть только относительные интенсивности (I/Ic).
                # Это НЕ коэффициент рассеяния: он нормирован внутри фазы
                # (сильнейшая линия = 100) и не содержит абсолютного масштаба,
                # который нужен для I/Ic. Поэтому значение не подставляется.
                peak = strongest[0]
                entry.rir = None
                entry.rir_source = "relative"
                if peak <= 0:
                    entry.note = ("максимальная интенсивность неположительна; "
                                  "коэффициент рассеяния не определён")
                else:
                    entry.note = ("в базе только относительные интенсивности (I/Ic); "
                                  "коэффициент рассеяния из них не определяется — "
                                  "нужен абсолютный масштаб (|F|², Z, V)")
            entry.strongest_hkl = _hkl_text(strongest[1], h_col, k_col, l_col, hkl_col)
            entry.extra["table"] = table
            return entry
        entry.note = ("не найдена таблица отражений: нужны колонки интенсивности "
                      "(intensity) или RIR (rir)")
        return entry
    finally:
        connection.close()


def _iter_entries(source: Path):
    """Перебирает базы POW COD из архива, папки или одного файла."""
    if source.is_file() and source.suffix.lower() in (".zip", ".zipx"):
        with zipfile.ZipFile(source) as archive:
            for name in archive.namelist():
                if not name.lower().endswith(".sq"):
                    continue
                extracted = Path(source.parent) / (source.stem + "_unpacked") / Path(name).name
                extracted.parent.mkdir(parents=True, exist_ok=True)
                with archive.open(name) as src, extracted.open("wb") as dst:
                    dst.write(src.read())
                yield extracted
        return
    if source.is_dir():
        for path in sorted(source.rglob("*.sq")):
            yield path
        return
    if source.is_file():
        yield source
        return
    raise FileNotFoundError(f"не найден источник POW COD: {source}")


def build_table(source: Path, limit: int | None = None) -> tuple[list[Entry], dict]:
    """Собирает таблицу RIR по всем фазам источника."""
    entries: list[Entry] = []
    report = {
        "source": str(source),
        "entries": 0,
        "with_rir": 0,
        "relative_only": 0,
        "skipped": 0,
        "problems": [],
    }
    for index, path in enumerate(_iter_entries(source)):
        if limit is not None and index >= limit:
            break
        report["entries"] += 1
        try:
            entry = read_entry(path)
        except sqlite3.Error as error:
            report["skipped"] += 1
            report["problems"].append({"file": path.name, "error": str(error)})
            continue
        if entry.rir is None:
            if entry.rir_source == "relative":
                report["relative_only"] += 1
            else:
                report["skipped"] += 1
                report["problems"].append({"file": path.name, "error": entry.note})
        else:
            report["with_rir"] += 1
        entries.append(entry)
    return entries, report


def write_csv(entries: list[Entry], path: Path) -> Path:
    """Записывает таблицу ``cod_id,rir`` (и дополнительные колонки)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["cod_id", "rir", "rir_source", "formula",
                         "strongest_hkl", "n_reflections", "note"])
        for entry in entries:
            writer.writerow([
                entry.cod_id,
                "" if entry.rir is None else f"{entry.rir:g}",
                entry.rir_source,
                entry.formula,
                entry.strongest_hkl,
                entry.n_reflections,
                entry.note,
            ])
    return path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Сборка таблицы RIR из базы POW COD (QualX, SQLite).",
        epilog="Требуется распакованная база POW COD: ZIP с файлами <cod_id>.sq "
               "либо папка с ними.")
    parser.add_argument("--input", metavar="PATH", required=True,
                        help="ZIP-архив, папка или отдельный .sq с базой POW COD")
    parser.add_argument("--out", metavar="FILE", default="data/powcod_rir.csv",
                        help="куда записать таблицу RIR (по умолчанию data/powcod_rir.csv)")
    parser.add_argument("--report", metavar="FILE",
                        help="JSON-отчёт о разборе (сколько записей, что не распознано)")
    parser.add_argument("--limit", type=int, default=None,
                        help="ограничить число обработанных файлов (для проверки)")
    parser.add_argument("--quiet", action="store_true", help="не печатать ход разбора")
    args = parser.parse_args(argv)

    source = Path(args.input)
    if not source.exists():
        print(f"источник не найден: {source}", file=sys.stderr)
        return 2
    entries, report = build_table(source, args.limit)
    if not entries:
        print(f"в источнике {source} не найдено ни одной базы POW COD (*.sq)", file=sys.stderr)
        return 3
    out = write_csv(entries, Path(args.out))
    report["output"] = str(out)
    if args.report:
        report_path = Path(args.report)
        report_path.parent.mkdir(parents=True, exist_ok=True)
        report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2),
                                encoding="utf-8")
    if not args.quiet:
        print(f"файлов разобрано: {report['entries']}")
        print(f"с найденным коэффициентом рассеяния: {report['with_rir']}")
        print(f"только относительные интенсивности (I/Ic): {report['relative_only']}")
        print(f"без данных об интенсивностях: {report['skipped']}")
        print(f"таблица: {out}")
        for problem in report["problems"][:10]:
            print(f"  ! {problem['file']}: {problem['error']}")
    if report["with_rir"]:
        return 0
    if report["relative_only"]:
        print("в источнике нет коэффициентов рассеяния — только относительные "
              "интенсивности (I/Ic); их достаточно для подгонки паттернов, но не "
              "для количественного анализа. Коэффициент рассеяния рассчитывается "
              "по структуре в tools/build_reference_db_from_cod.py",
              file=sys.stderr)
        return 4
    return 4


if __name__ == "__main__":
    sys.exit(main())
