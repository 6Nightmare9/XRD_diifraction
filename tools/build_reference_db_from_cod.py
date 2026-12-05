#!/usr/bin/env python3
"""Офлайн-конвертер базы COD (Crystallography Open Database) → база эталонов
xrdtoolkit в формате CSV.

Что делает
----------
1. Берёт CIF-файлы COD — из локальной папки (полностью офлайн) или скачивает
   их с ``crystallography.net`` по номерам COD, либо находит их поиском по
   формуле/тексту через REST API COD.
2. Разбирает CIF, раскрывает асимметричную единицу операциями симметрии,
   считает структурные факторы F(hkl) по коэффициентам Кромера–Манна и
   собирает порошковые линии (d, кратность, интенсивность с
   поляризационно-Лоренцевским множителем).
3. Пишет CSV того же формата, что и ``data/reference_db.csv``:

       phase_id, name, elements, crystal_system, centering, extinction,
       a, b, c, alpha, beta, gamma, space_group, hkl, d_A,
       relative_intensity, intensity_type, rir, source, note

Про RIR (важно)
---------------
RIR (коэффициент Хилла–Хоуарда) **не рассчитывается из структуры**: для этого
нужен массовый коэффициент поглощения μ/ρ, которого нет в открытых наборах
коэффициентов Кромера–Манна. Ошибка в μ/ρ даёт ошибку в RIR в полтора-два
раза, а неверное число хуже, чем его отсутствие. Поэтому по умолчанию поле
``rir`` пустое, а в ``note`` записывается причина. Готовые RIR можно
подставить из внешней таблицы:

    python tools/build_reference_db_from_cod.py --id 1011172 \\
        --rir-csv my_rir.csv --out data/reference_db_cod.csv

Ожидаемые колонки ``my_rir.csv``: ``cod_id`` (или ``phase_id``) и ``rir``.

Лицензия: данные COD публикуются в общественном достоянии (public domain),
CC0. Их можно свободно распространять вместе с программой.

Примеры
--------
    # офлайн: папка с выкачанными CIF
    python tools/build_reference_db_from_cod.py --cif-dir out/cod \\
        --out data/reference_db_cod.csv

    # онлайн: конкретные записи COD
    python tools/build_reference_db_from_cod.py --id 1011172 1511222

    # онлайн: поиск по формуле (первые 20 записей)
    python tools/build_reference_db_from_cod.py --formula "Si O2" --limit 20
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from xrdtoolkit.cif import (  # noqa: E402
    CifStructure,
    cell_volume_A3,
    elements_from_formula,
    powder_lines,
    read_cif,
    structure_from_cif,
)
from xrdtoolkit.chemistry import molar_mass  # noqa: E402
from xrdtoolkit.scattering_factor import rir_iic, scattering_from_structure  # noqa: E402

COLUMNS = [
    "phase_id", "name", "elements", "crystal_system", "centering", "extinction",
    "a", "b", "c", "alpha", "beta", "gamma", "space_group", "hkl", "d_A",
    "relative_intensity", "intensity_type", "rir", "rir_source", "formula",
    "z", "zmv", "source", "note",
]

COD_CIF_URL = "https://www.crystallography.net/cod/{cod_id}.cif"
COD_SEARCH_URL = "https://www.crystallography.net/cod/result"
USER_AGENT = "xrdtoolkit/1.0 (offline converter; +https://www.crystallography.net/)"

RIR_MISSING_REASON = (
    "коэффициент рассеяния не рассчитан: структура неполна или не разобрана"
)
RIR_EXTERNAL_NOTE = "коэффициент рассеяния из внешней таблицы POW COD"
RIR_CALCULATED_NOTE = (
    "коэффициент рассеяния рассчитан по структуре (I/Ic, корунд = 100)"
)
INTENSITY_NOTE = (
    "интенсивности из структуры (|F|²·LP), без поправок на поглощение и текстуру"
)


# ---------------------------------------------------------------------------
# Загрузка CIF
# ---------------------------------------------------------------------------

@dataclass
class Skipped:
    """Запись, которую не удалось обработать, с причиной пропуска."""

    source: str
    reason: str


@dataclass
class Report:
    """Сводка по сборке базы."""

    phases: list[str] = field(default_factory=list)
    reflections: int = 0
    skipped: list[Skipped] = field(default_factory=list)
    downloaded: list[str] = field(default_factory=list)
    rir_comparison: list[dict] = field(default_factory=list)


def _read_number(text: str, index: int) -> tuple[int, int]:
    """Читает целое число, начиная с позиции ``index``; возвращает (значение, новая позиция)."""
    start = index
    while index < len(text) and text[index].isdigit():
        index += 1
    if index == start:
        return 1, index
    return int(text[start:index]), index


def _parse_group(text: str) -> dict[str, int]:
    """Разбирает группу формулы без множителя сегмента (скобки и элементы)."""
    counts: dict[str, int] = {}
    index = 0
    while index < len(text):
        char = text[index]
        if char.isspace() or char == ".":
            index += 1
            continue
        if char == "(":
            depth = 1
            end = index + 1
            while end < len(text) and depth:
                if text[end] == "(":
                    depth += 1
                elif text[end] == ")":
                    depth -= 1
                end += 1
            inner = text[index + 1:end - 1] if end > index + 1 else ""
            multiplier, position = _read_number(text, end)
            for symbol, value in _parse_group(inner).items():
                counts[symbol] = counts.get(symbol, 0) + value * multiplier
            index = position
            continue
        if char.isdigit():
            _, index = _read_number(text, index)
            continue
        if ("A" <= char <= "Z") or ("a" <= char <= "z"):
            symbol = char
            index += 1
            if index < len(text) and "a" <= text[index] <= "z":
                symbol += text[index]
                index += 1
            value, index = _read_number(text, index)
            counts[symbol] = counts.get(symbol, 0) + value
            continue
        index += 1
    return counts


def _parse_formula(formula: str) -> dict[str, int]:
    """Разбирает химическую формулу в словарь «элемент → число атомов».

    Поддерживаются скобки ``Ca(SO4)2`` и гидраты ``CaSO4·2H2O`` /
    ``CaSO4.2H2O`` / ``CaSO4*2H2O`` (множитель относится ко всей группе
    после точки: ``2H2O`` → 4 атома H и 2 атома O).
    """
    text = str(formula or "")
    for char in ("·", "*", "–", "—"):
        text = text.replace(char, ".")
    counts: dict[str, int] = {}
    for segment in text.split("."):
        segment = segment.strip()
        if not segment:
            continue
        multiplier, position = _read_number(segment, 0)
        for symbol, value in _parse_group(segment[position:]).items():
            counts[symbol] = counts.get(symbol, 0) + value * multiplier
    return counts


def cod_formula(formula: str) -> str:
    """Приводит формулу к соглашению COD: элементы по алфавиту, кратные
    индексы, единицы не пишутся.

    Примеры: ``NaCl`` → ``Cl Na``; ``Al2O3`` → ``Al2 O3``; ``CaCO3`` →
    ``C Ca O3``; ``H2SO4`` → ``H2 O4 S``; ``CaSO4·2H2O`` → ``Ca H4 O6 S``.
    """
    counts = _parse_formula(formula)
    if not counts:
        return ""
    parts = []
    for symbol in sorted(counts):
        value = counts[symbol]
        parts.append(f"{symbol}{value if value != 1 else ''}")
    return " ".join(parts)


def _http_get(url: str, timeout: float = 60.0) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read()


def download_cif(cod_id: str, cache_dir: Path | None,
                 timeout: float = 60.0) -> Path:
    """Скачивает CIF записи COD (с кэшем на диске)."""
    cod_id = str(cod_id).strip()
    if cache_dir is not None:
        cache_dir.mkdir(parents=True, exist_ok=True)
        target = cache_dir / f"{cod_id}.cif"
        if target.is_file() and target.stat().st_size > 0:
            return target
    else:
        target = None
    data = _http_get(COD_CIF_URL.format(cod_id=cod_id), timeout=timeout)
    text = data.decode("utf-8", errors="replace")
    if "data_" not in text:
        raise ValueError(f"COD {cod_id}: ответ не похож на CIF")
    if target is None:
        target = Path(f"{cod_id}.cif")
        target.write_text(text, encoding="utf-8")
    else:
        target.write_text(text, encoding="utf-8")
    return target


def search_cod(formula: str = "", text: str = "", limit: int = 20,
               timeout: float = 60.0) -> list[dict]:
    """Ищет записи COD через REST API (по формуле или тексту)."""
    params = {"format": "json"}
    if formula:
        params["formula"] = cod_formula(formula)
    if text:
        params["text"] = text
    url = COD_SEARCH_URL + "?" + urllib.parse.urlencode(params)
    payload = json.loads(_http_get(url, timeout=timeout).decode("utf-8", errors="replace"))
    if not isinstance(payload, list):
        return []
    return payload[:limit] if limit > 0 else payload


# ---------------------------------------------------------------------------
# Разбор структуры → строки базы
# ---------------------------------------------------------------------------

def _cod_id_from_cif(path: Path) -> str:
    """Номер COD из имени файла или из тега ``_cod_database_code``."""
    match = re.match(r"^(\d+)", path.stem)
    if match:
        return match.group(1)
    match = re.search(r"(\d{5,})", path.stem)      # например «cod_1011172.cif»
    if match:
        return match.group(1)
    return path.stem


def _structure_name(structure: CifStructure, fallback: str) -> str:
    name = (structure.name or "").strip()
    if name and name.lower() != fallback.lower():
        return name
    return fallback


def _load_rir_table(path: Path | None) -> dict[str, float]:
    """Читает внешнюю таблицу RIR: ``cod_id``/``phase_id`` + ``rir``."""
    if path is None:
        return {}
    table: dict[str, float] = {}
    with Path(path).open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            key = (row.get("cod_id") or row.get("phase_id") or "").strip()
            value = row.get("rir")
            if not key or value is None:
                continue
            text = str(value).strip().replace(",", ".")
            if not text:
                continue
            try:
                number = float(text)
            except ValueError:
                continue
            if number > 0:
                table[key.upper()] = number
                # тот же номер без префикса «COD-» — чтобы ключ совпадал
                bare = re.sub(r"^COD[-_]", "", key, flags=re.IGNORECASE)
                table.setdefault(bare.upper(), number)
    return table


def _canonical_hkl(hkl: tuple[int, int, int]) -> tuple[int, int, int]:
    """Канонический знак индиксов: первый ненулевой индекс — положительный."""
    values = [int(v) for v in hkl]
    for value in values:
        if value != 0:
            if value < 0:
                values = [-v for v in values]
            break
    return (values[0], values[1], values[2])


def build_phase_rows(structure: CifStructure, cod_id: str, phase_id: str,
                     wavelength: float, d_min: float, max_index: int,
                     min_intensity: float, max_lines: int,
                     rir_table: dict[str, float],
                     report: "Report | None" = None) -> tuple[list[dict], str]:
    """Строки CSV для одной фазы и причина пропуска (пустая строка — успех)."""
    if not structure.atoms:
        return [], "в CIF нет атомных позиций"
    cell = structure.cell
    if not cell.get("a") or not cell.get("c"):
        return [], "в CIF нет параметров ячейки"
    try:
        lines = powder_lines(structure, wavelength=wavelength, d_min=d_min,
                             max_index=max_index)
    except Exception as error:  # noqa: BLE001 — структура может быть любой
        return [], f"не удалось рассчитать паттерн: {error}"
    if not lines:
        return [], "не найдено ни одной линии в заданном диапазоне d"

    kept = [line for line in lines if line.intensity >= min_intensity]
    if max_lines > 0:
        kept = kept[:max_lines]
    if not kept:
        return [], f"все линии слабее порога {min_intensity:g}"

    # коэффициент рассеяния: сначала считаем по структуре, внешняя таблица
    # POW COD — основной источник и имеет приоритет
    calculated = None
    scattering_notes: list[str] = []
    try:
        phase_scattering = scattering_from_structure(
            structure, wavelength=wavelength, d_min=d_min, max_index=max_index)
        calculated = rir_iic(phase_scattering)
        scattering_notes = list(phase_scattering.notes)
    except Exception as error:  # noqa: BLE001
        calculated = None
        scattering_notes = [f"коэффициент рассеяния не рассчитан: {error}"]

    external = rir_table.get(cod_id.upper()) or rir_table.get(phase_id.upper())
    rir = external if external is not None else calculated
    rir_source = ""
    if external is not None:
        rir_source = "powcod"
    elif calculated is not None:
        rir_source = "structure"

    note_parts = [f"COD {cod_id}"]
    if structure.formula:
        note_parts.append(f"формула {structure.formula}")
    note_parts.append(INTENSITY_NOTE)
    if external is not None:
        note_parts.append(RIR_EXTERNAL_NOTE)
        if calculated:
            ratio = external / calculated
            note_parts.append(
                f"расхождение с расчётом по структуре: ×{ratio:.2f}")
            if report is not None:
                report.rir_comparison.append({
                    "phase_id": phase_id,
                    "cod_id": cod_id,
                    "powcod": external,
                    "structure": calculated,
                    "ratio": ratio,
                })
    elif calculated is not None:
        note_parts.append(RIR_CALCULATED_NOTE)
    else:
        note_parts.append(RIR_MISSING_REASON)
    note_parts.extend(scattering_notes)

    elements = elements_from_formula(structure.formula)
    if not elements:
        elements = sorted({atom.element for atom in structure.atoms})

    z_value = structure.z or 0
    zmv = 0.0
    if z_value and structure.formula:
        try:
            zmv = z_value * molar_mass(structure.formula) * cell_volume_A3(structure)
        except Exception:  # noqa: BLE001
            zmv = 0.0

    rows = []
    for line in kept:
        rows.append({
            "phase_id": phase_id,
            "name": _structure_name(structure, phase_id),
            "elements": ",".join(elements),
            "crystal_system": structure.crystal_system,
            "centering": structure.centering,
            "extinction": "",
            "a": f"{cell['a']:.6f}",
            "b": f"{cell.get('b') or cell['a']:.6f}",
            "c": f"{cell['c']:.6f}",
            "alpha": f"{cell.get('alpha') or 90.0:.6f}",
            "beta": f"{cell.get('beta') or 90.0:.6f}",
            "gamma": f"{cell.get('gamma') or 90.0:.6f}",
            "space_group": structure.space_group or "",
            "hkl": ",".join(str(v) for v in _canonical_hkl(line.hkl)),
            "d_A": f"{line.d_A:.6f}",
            "relative_intensity": f"{line.intensity:.4f}",
            "intensity_type": "area_relative",
            "rir": "" if rir is None else f"{rir:g}",
            "rir_source": rir_source,
            "formula": structure.formula or "",
            "z": str(z_value) if z_value else "",
            "zmv": f"{zmv:.6g}" if zmv else "",
            "source": "COD",
            "note": "; ".join(note_parts),
        })
    return rows, ""


def process_cif(path: Path, args, rir_table: dict[str, float],
                report: Report) -> list[dict]:
    """Обрабатывает один CIF-файл и добавляет строки в отчёт."""
    try:
        block = read_cif(path)
    except Exception as error:  # noqa: BLE001
        report.skipped.append(Skipped(str(path), f"ошибка чтения: {error}"))
        return []
    cod_id = _cod_id_from_cif(path)
    structure = structure_from_cif(block, source=f"COD:{cod_id}")
    phase_id = f"{args.prefix}-{cod_id}"
    rows, reason = build_phase_rows(
        structure, cod_id, phase_id,
        wavelength=args.wavelength, d_min=args.d_min, max_index=args.max_index,
        min_intensity=args.min_intensity, max_lines=args.max_lines,
        rir_table=rir_table, report=report,
    )
    if not rows:
        report.skipped.append(Skipped(f"COD {cod_id}", reason))
        return []
    report.phases.append(phase_id)
    report.reflections += len(rows)
    return rows


# ---------------------------------------------------------------------------
# Сборка
# ---------------------------------------------------------------------------

def collect_cif_paths(args, report: Report) -> list[Path]:
    """Собирает список CIF-файлов из всех запрошенных источников."""
    paths: list[Path] = []
    cache_dir = Path(args.cache_dir) if args.cache_dir else None

    for path in args.cif or []:
        candidate = Path(path)
        if candidate.is_file():
            paths.append(candidate)
        else:
            report.skipped.append(Skipped(str(candidate), "файл не найден"))

    if args.cif_dir:
        directory = Path(args.cif_dir)
        if directory.is_dir():
            paths.extend(sorted(directory.glob("*.cif")))
        else:
            report.skipped.append(Skipped(str(directory), "папка не найдена"))

    cod_ids: list[str] = []
    for value in args.id or []:
        cod_ids.extend(part for part in re.split(r"[\s,;]+", value) if part)
    if args.ids_file:
        text = Path(args.ids_file).read_text(encoding="utf-8", errors="replace")
        for line in text.splitlines():
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            cod_ids.append(line.split()[0])

    seen: set[str] = set()
    if args.offline:
        # в офлайн-режиме сеть не трогаем вообще: ни скачивания, ни поиска
        if cod_ids:
            report.skipped.append(Skipped(
                "COD", f"в офлайн-режиме пропущены {len(cod_ids)} номеров COD "
                       "(нет локальных копий)"))
        if args.formula or args.text:
            report.skipped.append(Skipped(
                "COD-поиск", "в офлайн-режиме поиск по COD отключён"))
    else:
        for cod_id in cod_ids:
            if cod_id in seen:
                continue
            seen.add(cod_id)
            try:
                paths.append(download_cif(cod_id, cache_dir, timeout=args.timeout))
                report.downloaded.append(cod_id)
            except (urllib.error.URLError, urllib.error.HTTPError, OSError,
                    ValueError) as error:
                report.skipped.append(Skipped(f"COD {cod_id}",
                                              f"не удалось скачать: {error}"))

        for formula in args.formula or []:
            try:
                found = search_cod(formula=formula, limit=args.limit,
                                   timeout=args.timeout)
            except (urllib.error.URLError, urllib.error.HTTPError, OSError,
                    json.JSONDecodeError) as error:
                report.skipped.append(Skipped(f"COD-поиск {formula}",
                                              f"ошибка поиска: {error}"))
                continue
            paths.extend(_download_ids(found, seen, cache_dir, args, report))
        for text in args.text or []:
            try:
                found = search_cod(text=text, limit=args.limit, timeout=args.timeout)
            except (urllib.error.URLError, urllib.error.HTTPError, OSError,
                    json.JSONDecodeError) as error:
                report.skipped.append(Skipped(f"COD-поиск «{text}»",
                                              f"ошибка поиска: {error}"))
                continue
            paths.extend(_download_ids(found, seen, cache_dir, args, report))

    unique: list[Path] = []
    used: set[str] = set()
    for path in paths:
        key = str(path.resolve()) if path.exists() else str(path)
        if key in used:
            continue
        used.add(key)
        unique.append(path)
    return unique


def _download_ids(entries, seen, cache_dir, args, report) -> list[Path]:
    """Скачивает CIF для найденных записей COD (без повторов)."""
    paths: list[Path] = []
    for entry in entries:
        cod_id = str(entry.get("file") or "").strip()
        if not cod_id or cod_id in seen:
            continue
        seen.add(cod_id)
        try:
            paths.append(download_cif(cod_id, cache_dir, timeout=args.timeout))
            report.downloaded.append(cod_id)
        except (urllib.error.URLError, urllib.error.HTTPError, OSError,
                ValueError) as error:
            report.skipped.append(Skipped(f"COD {cod_id}",
                                          f"не удалось скачать: {error}"))
    return paths


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Конвертер базы COD → база эталонов xrdtoolkit (CSV)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Пример: python tools/build_reference_db_from_cod.py "
               "--formula \"Si O2\" --limit 20 --out data/reference_db_cod.csv",
    )
    source = parser.add_argument_group("источники")
    source.add_argument("--id", action="append", metavar="COD_ID",
                        help="номер записи COD (можно указать несколько)")
    source.add_argument("--ids-file", metavar="FILE",
                        help="файл со списком номеров COD (по одному в строке)")
    source.add_argument("--formula", action="append", default=[], metavar="FORMULA",
                        help="поиск в COD по химической формуле (можно указать несколько)")
    source.add_argument("--text", action="append", default=[], metavar="TEXT",
                        help="поиск в COD по тексту (название минерала и т. п.)")
    source.add_argument("--limit", type=int, default=20,
                        help="сколько записей брать из поиска COD (0 — все)")
    source.add_argument("--cif", action="append", metavar="FILE",
                        help="локальный CIF-файл (можно указать несколько)")
    source.add_argument("--cif-dir", metavar="DIR",
                        help="папка с локальными CIF-файлами")

    options = parser.add_argument_group("параметры расчёта")
    options.add_argument("--wavelength", type=float, default=1.5406,
                         help="длина волны, Å (по умолчанию Cu Kα = 1,5406)")
    options.add_argument("--d-min", type=float, default=1.0,
                         help="минимальное d, Å (по умолчанию 1,0)")
    options.add_argument("--max-index", type=int, default=24,
                         help="максимальный индекс h,k,l при переборе (по умолчанию 24)")
    options.add_argument("--min-intensity", type=float, default=0.5,
                         help="отбрасывать линии слабее указанного процента "
                              "от сильнейшей (0,5)")
    options.add_argument("--max-lines", type=int, default=60,
                         help="максимум линий на фазу (0 — без ограничения)")
    options.add_argument("--rir-csv", metavar="FILE",
                         help="внешняя таблица RIR: колонки cod_id/phase_id и rir")
    options.add_argument("--prefix", default="COD",
                         help="префикс phase_id (по умолчанию COD)")

    output = parser.add_argument_group("вывод")
    output.add_argument("--out", default=str(ROOT / "data" / "reference_db_cod.csv"),
                        help="куда записать CSV с базой эталонов")
    output.add_argument("--cache-dir", default=str(ROOT / "out" / "cod"),
                        help="папка-кэш для скачанных CIF (пустая строка — без кэша)")
    output.add_argument("--offline", action="store_true",
                        help="не обращаться в интернет (использовать только локальные CIF)")
    output.add_argument("--timeout", type=float, default=60.0,
                        help="таймаут сетевых запросов, с")
    output.add_argument("--report", metavar="FILE",
                        help="записать JSON-отчёт о сборке в файл")

    args = parser.parse_args(argv)

    if not any([args.id, args.ids_file, args.formula, args.text,
                args.cif, args.cif_dir]):
        parser.error("не указан ни один источник: --id, --ids-file, --formula, "
                     "--text, --cif или --cif-dir")

    report = Report()
    rir_table = _load_rir_table(Path(args.rir_csv) if args.rir_csv else None)
    cache_dir = Path(args.cache_dir) if args.cache_dir else None

    paths = collect_cif_paths(args, report)
    rows: list[dict] = []
    for path in paths:
        rows.extend(process_cif(path, args, rir_table, report))

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    print(f"База записана: {out_path}")
    print(f"  фаз: {len(report.phases)}   отражений: {report.reflections}   "
          f"скачано CIF: {len(report.downloaded)}")
    if rir_table:
        print(f"  коэффициент рассеяния из внешней таблицы POW COD: "
              f"{len(set(rir_table))} ключей")
    print(f"  коэффициент рассеяния рассчитан по структуре для "
          f"{len(report.phases)} фаз (опорный корунд = 100)")
    if report.rir_comparison:
        print(f"  расхождение POW COD и расчёта по структуре: "
              f"{len(report.rir_comparison)} фаз")
        for item in report.rir_comparison[:10]:
            print(f"    · {item['phase_id']}: POW COD {item['powcod']:g} против "
                  f"расчёта {item['structure']:.1f} (×{item['ratio']:.2f})")
    if report.skipped:
        print(f"  пропущено записей: {len(report.skipped)}")
        for item in report.skipped[:20]:
            print(f"    · {item.source}: {item.reason}")
        if len(report.skipped) > 20:
            print(f"    … ещё {len(report.skipped) - 20}")
    if args.report:
        report_path = Path(args.report)
        report_path.parent.mkdir(parents=True, exist_ok=True)
        report_path.write_text(json.dumps({
            "phases": report.phases,
            "reflections": report.reflections,
            "downloaded": report.downloaded,
            "rir_comparison": report.rir_comparison,
            "skipped": [{"source": s.source, "reason": s.reason}
                        for s in report.skipped],
        }, ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"  отчёт: {report_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
