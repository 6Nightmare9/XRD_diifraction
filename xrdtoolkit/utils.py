"""Общие утилиты: идентификаторы образцов, запись CSV/JSON, метаданные запуска."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import unicodedata
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np

from . import SCHEMA_VERSION, __version__

# --- совместимость numpy 1.x / 2.x -----------------------------------------
_trapezoid = getattr(np, "trapezoid", None)
if _trapezoid is None:  # numpy < 2.0
    _trapezoid = np.trapz


def trapezoid(y, x=None) -> float:
    """Интеграл с правилом трапеций (работает и на numpy 1.x, и на 2.x)."""
    return float(_trapezoid(np.asarray(y, dtype=float), x))


def utc_now_iso() -> str:
    """Текущее время UTC в ISO-формате (секундная точность, суффикс +00:00)."""
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


# --- идентификаторы образцов ------------------------------------------------

_TRANSLIT = {
    "а": "a", "б": "b", "в": "v", "г": "g", "д": "d", "е": "e", "ё": "e",
    "ж": "zh", "з": "z", "и": "i", "й": "y", "к": "k", "л": "l", "м": "m",
    "н": "n", "о": "o", "п": "p", "р": "r", "с": "s", "т": "t", "у": "u",
    "ф": "f", "х": "h", "ц": "c", "ч": "ch", "ш": "sh", "щ": "sch", "ъ": "",
    "ы": "y", "ь": "", "э": "e", "ю": "yu", "я": "ya",
}


def slugify(text: str, max_len: int = 40) -> str:
    """Приводит имя файла к безопасному «слегу»: латиница, цифры, дефис."""
    text = unicodedata.normalize("NFKD", str(text))
    text = "".join(_TRANSLIT.get(ch.lower(), ch) for ch in text)
    text = re.sub(r"[^0-9A-Za-z]+", "-", text).strip("-").lower()
    return text[:max_len].strip("-")


def make_sample_id(path: Path, root: Path) -> str:
    """Устойчивый идентификатор образца.

    Идентификатор строится из имени файла и короткого хэша пути *относительно
    корня входа*, поэтому:
      * повторный запуск на тех же данных даёт те же id;
      * два файла с одинаковым именем из разных каталогов получают разные id.
    """
    path = Path(path)
    try:
        rel = path.resolve().relative_to(Path(root).resolve())
        key = str(rel).replace(os.sep, "/")
    except ValueError:
        key = str(path.resolve())
    digest = hashlib.sha1(key.encode("utf-8")).hexdigest()[:8]
    stem = slugify(path.stem) or "sample"
    return f"{stem}-{digest}"


def common_root(paths: Sequence[Path]) -> Path:
    """Общий предок для набора путей (используется как корень относительных id)."""
    resolved = [Path(p).resolve() for p in paths]
    if not resolved:
        return Path.cwd()
    if len(resolved) == 1:
        return resolved[0].parent if resolved[0].is_file() else resolved[0]
    try:
        return Path(os.path.commonpath([str(p) for p in resolved]))
    except ValueError:  # разные диски — не бывает на одной ФС, но на всякий случай
        return Path.cwd()


# --- запись файлов ----------------------------------------------------------

def write_json(path: Path, payload: Any) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2, default=_json_default)
        fh.write("\n")
    return path


def _json_default(obj):
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        value = float(obj)
        return value if math.isfinite(value) else None
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, Path):
        return str(obj)
    raise TypeError(f"неподдерживаемый тип для JSON: {type(obj)!r}")


def write_csv(path: Path, fieldnames: Sequence[str], rows: Iterable[dict]) -> Path:
    """CSV с явными именами колонок (в том числе для пустого набора строк)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(fieldnames), extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: _csv_value(row.get(k)) for k in fieldnames})
    return path


def _csv_value(value):
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        if not math.isfinite(value):
            return ""
        return f"{value:.6g}"
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return _csv_value(float(value))
    if isinstance(value, (list, tuple)):
        return ";".join(str(v) for v in value)
    return value


def read_csv_rows(path: Path) -> list[dict]:
    with Path(path).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


# --- метаданные запуска -----------------------------------------------------

def run_metadata(
    program: str,
    *,
    source_files: Sequence[Path],
    config: dict,
    wavelength_A: float | None,
    wavelength_source: str | None,
    status: str,
    warnings: Sequence[str] = (),
    extra: dict | None = None,
) -> dict:
    """Единый блок метаданных для JSON-отчётов всех трёх программ."""
    payload = {
        "program": program,
        "program_version": __version__,
        "schema_version": SCHEMA_VERSION,
        "timestamp_utc": utc_now_iso(),
        "source_files": [str(Path(p)) for p in source_files],
        "config": config,
        "wavelength_A": wavelength_A,
        "wavelength_source": wavelength_source,
        "status": status,
        "warnings": list(warnings),
    }
    if extra:
        payload.update(extra)
    return payload


def unavailable(reason: str) -> dict:
    """Машиночитаемое «значение недоступно»: null + причина."""
    return {"value": None, "reason": reason}


def value_or_none(block: dict | None, key: str = "value"):
    if block is None:
        return None
    if isinstance(block, dict):
        return block.get(key)
    return block


def reason_or_none(block: dict | None, key: str = "reason"):
    if isinstance(block, dict):
        return block.get(key)
    return None
