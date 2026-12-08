"""Общая инфраструктура CLI: разбор аргументов, поиск образцов, сводки, коды возврата."""

from __future__ import annotations

import argparse
import hashlib
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

from .config import build_config
from .io_profiles import DATA_SUFFIXES, XRDML_SUFFIXES
from .utils import common_root, make_sample_id, slugify, utc_now_iso, write_csv

BATCH_COLUMNS = [
    "sample_id",
    "source",
    "program",
    "status",
    "message",
    "output_dir",
    "timestamp_utc",
]


@dataclass
class Sample:
    """Образец для обработки."""
    sample_id: str
    source: Path          # исходный файл (сырой) или каталог результатов
    kind: str             # 'raw' | 'profile'
    root: Path            # корень для вычисления устойчивого sample_id


def add_common_arguments(parser: argparse.ArgumentParser, program: str) -> None:
    parser.add_argument(
        "inputs", nargs="+",
        help="файлы с дифрактограммами или каталоги с ними",
    )
    parser.add_argument("--out", required=True, help="каталог результатов")
    parser.add_argument("--config", default=None, help="JSON (или YAML) файл конфигурации")
    parser.add_argument("--plot", action="store_true", help="сохранить графики PNG")
    parser.add_argument(
        "--set", action="append", default=[], metavar="KEY=VALUE",
        help="переопределение параметра конфигурации (например --set analyze.min_score=70)",
    )
    parser.add_argument(
        "--overwrite", action="store_true",
        help="перезаписать существующие результаты (по умолчанию — тоже перезаписываются)",
    )
    parser.add_argument("--quiet", action="store_true", help="меньше сообщений в консоль")
    parser.add_argument("--version", action="store_true", help="показать версию и выйти")


def load_effective_config(args) -> dict:
    return build_config(
        config_path=Path(args.config) if args.config else None,
        overrides=args.set,
    )


def _has_marker(directory: Path, marker: str) -> bool:
    return (directory / marker).exists()


def _dir_sample_id(directory: Path) -> str:
    """Идентификатор образца наследуется из имени каталога результатов.

    Благодаря этому профиль, пики, модель и отчёт связываются одним
    ``sample_id`` на всех этапах конвейера.
    """
    name = slugify(directory.name) or "sample"
    return name


def discover_samples(inputs: Sequence[str], marker: str, kind: str) -> list[Sample]:
    """Находит образцы во входных путях.

    ``marker`` — имя файла результата предыдущей программы (``profile.csv`` для
    xrd-refine, ``peaks.csv`` для xrd-analyze).
    """
    paths = [Path(p) for p in inputs]
    found: list[tuple[Path, str, str | None]] = []
    for path in paths:
        if path.is_file():
            if path.name == marker:
                found.append((path.parent, kind, _dir_sample_id(path.parent)))
            elif path.suffix.lower() in DATA_SUFFIXES | XRDML_SUFFIXES:
                found.append((path, "raw", None))
            else:
                raise FileNotFoundError(f"неподдерживаемый входной файл: {path}")
        elif path.is_dir():
            if _has_marker(path, marker):
                found.append((path, kind, _dir_sample_id(path)))
                continue
            subdirs = [
                d for d in sorted(path.iterdir())
                if d.is_dir() and _has_marker(d, marker)
            ]
            if subdirs:
                for d in subdirs:
                    found.append((d, kind, _dir_sample_id(d)))
                continue
            files = [
                f for f in sorted(path.iterdir())
                if f.is_file() and f.suffix.lower() in DATA_SUFFIXES | XRDML_SUFFIXES
            ]
            if files:
                for f in files:
                    found.append((f, "raw", None))
                continue
            raise FileNotFoundError(
                f"в каталоге {path} не найдено ни '{marker}', ни файлов данных"
            )
        else:
            raise FileNotFoundError(f"входной путь не существует: {path}")

    root = common_root([p for p, _, _ in found])
    samples = []
    seen: dict[str, int] = {}
    for path, sample_kind, inherited in found:
        if inherited:
            sid = inherited
        else:
            sid = make_sample_id(path, root)
        count = seen.get(sid, 0)
        seen[sid] = count + 1
        if count:
            # коллизия имён — добавляем короткий хэш пути
            sid = f"{sid}-{hashlib.sha1(str(path).encode()).hexdigest()[:6]}"
        samples.append(Sample(sample_id=sid, source=path, kind=sample_kind, root=root))
    return samples


def discover_raw_samples(inputs: Sequence[str]) -> list[Sample]:
    """Находит сырые файлы с дифрактограммами (xrd-preprocess)."""
    paths = [Path(p) for p in inputs]
    found: list[Path] = []
    for path in paths:
        if path.is_file():
            if path.suffix.lower() not in DATA_SUFFIXES | XRDML_SUFFIXES:
                raise FileNotFoundError(f"неподдерживаемый входной файл: {path}")
            found.append(path)
        elif path.is_dir():
            files = [
                f for f in sorted(path.rglob("*"))
                if f.is_file() and f.suffix.lower() in DATA_SUFFIXES | XRDML_SUFFIXES
            ]
            if not files:
                raise FileNotFoundError(f"в каталоге {path} не найдено файлов данных")
            found.extend(files)
        else:
            raise FileNotFoundError(f"входной путь не существует: {path}")
    root = common_root(found)
    samples = []
    seen = set()
    for path in found:
        sid = make_sample_id(path, root)
        if sid in seen:
            continue
        seen.add(sid)
        samples.append(Sample(sample_id=sid, source=path, kind="raw", root=root))
    return samples


def sample_output_dir(out_dir: Path, sample_id: str) -> Path:
    path = Path(out_dir) / sample_id
    path.mkdir(parents=True, exist_ok=True)
    return path


def write_batch_summary(out_dir: Path, rows: Sequence[dict]) -> Path:
    return write_csv(Path(out_dir) / "batch_summary.csv", BATCH_COLUMNS, rows)


def configure_stdio() -> None:
    """Переводит вывод CLI в UTF-8 независимо от кодовой страницы консоли.

    На Windows консоль по умолчанию отдаёт текст в кодовой странице
    (cp1251 или cp1252), и символ «θ» или «°» в справке приводил к
    UnicodeEncodeError. Здесь потоки переключаются на UTF-8 с заменой
    непечатаемых символов, поэтому перенаправление вывода (`> файл`)
    всегда даёт читаемый текст.
    """
    for stream in (sys.stdout, sys.stderr):
        reconfigure = getattr(stream, "reconfigure", None)
        if reconfigure is None:
            continue
        try:
            reconfigure(encoding="utf-8", errors="replace")
        except (ValueError, OSError):
            pass


def report(message: str, quiet: bool = False) -> None:
    if not quiet:
        print(message, flush=True)


def finalize(rows: Sequence[dict], out_dir: Path, quiet: bool = False) -> int:
    """Печатает итог и возвращает код возврата процесса (1 — были ошибки)."""
    write_batch_summary(out_dir, rows)
    ok = sum(1 for r in rows if r["status"] == "ok")
    failed = len(rows) - ok
    report(
        f"\nГотово: обработано {ok} из {len(rows)} образцов, ошибок: {failed}.",
        quiet,
    )
    report(f"Сводка: {Path(out_dir) / 'batch_summary.csv'}", quiet)
    return 1 if failed else 0


def run_program(program: str, samples: Sequence[Sample], args, handler) -> int:
    """Выполняет обработку пакета образцов, фиксируя ошибки по каждому образцу."""
    configure_stdio()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    stamp = utc_now_iso()
    for sample in samples:
        report(f"[{program}] {sample.sample_id}: обработка…", args.quiet)
        try:
            handler(sample, out_dir, args)
            rows.append({
                "sample_id": sample.sample_id,
                "source": str(sample.source),
                "program": program,
                "status": "ok",
                "message": "",
                "output_dir": str(out_dir / sample.sample_id),
                "timestamp_utc": stamp,
            })
            report(f"[{program}] {sample.sample_id}: готово", args.quiet)
        except Exception as exc:  # ошибка одного файла не останавливает пакет
            message = f"{type(exc).__name__}: {exc}"
            report(f"[{program}] {sample.sample_id}: ОШИБКА — {message}", args.quiet)
            rows.append({
                "sample_id": sample.sample_id,
                "source": str(sample.source),
                "program": program,
                "status": "error",
                "message": message,
                "output_dir": str(out_dir / sample.sample_id),
                "timestamp_utc": stamp,
            })
    return finalize(rows, out_dir, args.quiet)
