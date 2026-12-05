#!/usr/bin/env python3
"""Проверка окончаний строк в репозитории xrdtoolkit и в готовом архиве.

Правила репозитория (они в точности совпадают с правилами .gitattributes):

* файлы Windows-сценариев (*.bat, *.cmd) обязаны храниться с окончаниями
  строк CRLF: с LF cmd.exe спотыкается о метки и goto, а сборка
  Windows-поставки падает;
* остальные текстовые файлы (исходники, скрипты, документация, данные
  в текстовом виде) обязаны храниться с окончаниями строк LF — в том числе
  файлы без расширения (.gitignore);
* двоичные файлы (PNG, DLL, EXE, ZIP, SQLite *.sq) и файлы измерений
  (*.mdi) не проверяются: их содержимое не переписывается и не должно
  меняться при сборке поставки.

Правила .gitattributes, которым соответствует эта проверка:

    * text=auto eol=lf     — все текстовые файлы, LF;
    *.bat, *.cmd           — text eol=crlf, CRLF;
    *.mdi, *.png, *.dll …  — binary / -text, без нормализации.

Запуск:

    python tools/check_line_endings.py
    python tools/check_line_endings.py --archive dist/xrdtoolkit-2.1.0-gui.zip

Коды возврата:

    0 — нарушений не найдено;
    1 — найдены нарушения (список печатается в stderr);
    2 — ошибка использования или чтения данных.
"""

from __future__ import annotations

import argparse
import os
import sys
import zipfile
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[1]

#: Расширения, для которых обязателен CRLF.
CRLF_REQUIRED_SUFFIXES = frozenset({".bat", ".cmd"})

#: Расширения, для которых обязателен LF.
LF_ONLY_SUFFIXES = frozenset({
    ".sh", ".py", ".cpp", ".cxx", ".cc", ".c", ".hpp", ".hh", ".hxx", ".h",
    ".txt", ".md", ".json", ".yaml", ".yml", ".toml", ".cmake", ".in", ".cfg",
    ".ini", ".sql", ".mm", ".m",
    ".csv", ".cif", ".xy", ".js", ".html", ".css", ".xrdproj", ".rst", ".tsv",
})

#: Файлы без расширения (.gitignore и подобные) — тоже текстовые:
#: правило `* text=auto eol=lf` в .gitattributes требует от них LF.
NO_SUFFIX_IS_LF = True

#: Каталоги, которые не проверяются (сборка, копии виртуального окружения).
SKIP_DIRS = frozenset({
    ".git", ".venv", "venv", "build", "build_core", "build-windows",
    # windows_build — сгенерированная раскладка поставки (exe, DLL, moc),
    # а не исходники репозитория.
    "windows_build", "dist", "out",
    "__pycache__", ".pytest_cache", ".mypy_cache", ".ruff_cache",
    "node_modules", ".idea", ".vscode",
})


@dataclass(frozen=True)
class Problem:
    """Одно нарушение правила окончаний строк."""

    source: str   #: Путь к файлу или имя записи архива.
    line: int     #: Номер строки (0 — нарушение на уровне файла).
    message: str  #: Описание нарушения.

    def format(self) -> str:
        if self.line > 0:
            return f"{self.source}:{self.line}: {self.message}"
        return f"{self.source}: {self.message}"


def looks_binary(data: bytes) -> bool:
    """Определяет, что содержимое — двоичные данные (такой файл не проверяем)."""
    return b"\x00" in data[:8000]


def _line_of(data: bytes, offset: int) -> int:
    """Номер строки (с единицы) по смещению в байтах."""
    return data[:offset].count(b"\n") + 1


def find_crlf_offsets(data: bytes) -> list[int]:
    """Смещения всех пар CRLF в содержимом."""
    offsets: list[int] = []
    index = data.find(b"\r\n")
    while index != -1:
        offsets.append(index)
        index = data.find(b"\r\n", index + 1)
    return offsets


def find_lone_cr_offsets(data: bytes) -> list[int]:
    """Смещения одиночных CR (перевод строки без LF)."""
    offsets: list[int] = []
    index = data.find(b"\r")
    while index != -1:
        if data[index + 1:index + 2] != b"\n":
            offsets.append(index)
        index = data.find(b"\r", index + 1)
    return offsets


def scan_crlf(data: bytes) -> list[tuple[int, str]]:
    """Находит строки, где перевод строки не CRLF.

    В сообщении названы и ожидаемое, и фактическое окончание строки —
    по нему видно, что именно нужно исправить.
    """
    problems: list[tuple[int, str]] = []
    lines = data.split(b"\n")
    for number, line in enumerate(lines[:-1], start=1):
        if not line.endswith(b"\r"):
            problems.append((number, "ожидается окончание строки CRLF, найдено LF"))
    for offset in find_lone_cr_offsets(data):
        problems.append((_line_of(data, offset),
                         "ожидается окончание строки CRLF, найден одиночный CR"))
    return problems


def scan_lf_only(data: bytes) -> list[tuple[int, str]]:
    """Находит CRLF и одиночные CR в файле, который должен быть в формате LF.

    В сообщении названы и ожидаемое, и фактическое окончание строки.
    """
    problems: list[tuple[int, str]] = []
    for offset in find_crlf_offsets(data):
        problems.append((_line_of(data, offset),
                         "ожидается окончание строки LF, найдено CRLF"))
    for offset in find_lone_cr_offsets(data):
        problems.append((_line_of(data, offset),
                         "ожидается окончание строки LF, найден одиночный CR"))
    return problems


def check_bytes(label: str, data: bytes) -> list[Problem]:
    """Проверяет содержимое файла по правилу, соответствующего расширению.

    Расширение определяет ожидаемое окончание строки:

    * .bat/.cmd — CRLF;
    * текстовые расширения и файлы без расширения — LF;
    * остальное (PNG, DLL, EXE, ZIP, SQLite, .mdi) — не проверяется.
    """
    suffix = PurePosixPath(label).suffix.lower()
    if suffix in CRLF_REQUIRED_SUFFIXES:
        return [Problem(label, line, text) for line, text in scan_crlf(data)]
    if suffix in LF_ONLY_SUFFIXES:
        return [Problem(label, line, text) for line, text in scan_lf_only(data)]
    if not suffix and NO_SUFFIX_IS_LF:
        # Файл без расширения: правило .gitattributes требует LF.
        return [Problem(label, line, text) for line, text in scan_lf_only(data)]
    return []


def check_file(path: Path, label: str | None = None) -> list[Problem]:
    """Проверяет один файл репозитория."""
    data = path.read_bytes()
    if looks_binary(data):
        return []
    return check_bytes(label or str(path), data)


def iter_repo_files(root: Path):
    """Перебирает проверяемые текстовые файлы репозитория.

    Каталоги из SKIP_DIRS не обходятся: копии виртуального окружения и
    каталоги сборки проверять не нужно.
    """
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIRS)
        for name in sorted(filenames):
            path = Path(dirpath) / name
            suffix = path.suffix.lower()
            if suffix in CRLF_REQUIRED_SUFFIXES | LF_ONLY_SUFFIXES:
                yield path
            elif not suffix and NO_SUFFIX_IS_LF:
                yield path


def check_repository(root: Path) -> tuple[list[Problem], int]:
    """Проверяет репозиторий; возвращает список нарушений и число файлов."""
    problems: list[Problem] = []
    checked = 0
    for path in iter_repo_files(root):
        checked += 1
        problems.extend(check_file(path, str(path.relative_to(root))))
    return problems, checked


def check_archive(archive_path: Path) -> tuple[list[Problem], int]:
    """Проверяет записи готового архива; возвращает нарушения и число записей."""
    problems: list[Problem] = []
    checked = 0
    with zipfile.ZipFile(archive_path) as archive:
        for info in archive.infolist():
            if info.is_dir():
                continue
            name = info.filename
            suffix = PurePosixPath(name).suffix.lower()
            if suffix not in CRLF_REQUIRED_SUFFIXES | LF_ONLY_SUFFIXES:
                continue
            data = archive.read(info)
            if looks_binary(data):
                continue
            checked += 1
            problems.extend(check_bytes(name, data))
    return problems, checked


def _report(problems: list[Problem], title: str) -> None:
    """Печатает список нарушений в stderr."""
    print(f"ОШИБКА: {title} (нарушений: {len(problems)}):", file=sys.stderr)
    for problem in problems:
        print(f"  {problem.format()}", file=sys.stderr)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Проверка окончаний строк в репозитории и в архиве поставки")
    parser.add_argument("--root", default=str(ROOT),
                        help="корень репозитория (по умолчанию — корень проекта)")
    parser.add_argument("--archive", default=None,
                        help="готовый архив поставки (.zip) для дополнительной проверки")
    parser.add_argument("--quiet", action="store_true",
                        help="печатать только итог и нарушения")
    args = parser.parse_args(argv)

    root = Path(args.root).resolve()
    if not root.is_dir():
        print(f"ОШИБКА: каталог репозитория не найден: {root}", file=sys.stderr)
        return 2

    problems, checked = check_repository(root)
    if not args.quiet:
        print(f"Проверено файлов в репозитории: {checked}")

    if args.archive:
        archive_path = Path(args.archive)
        if not archive_path.is_file():
            print(f"ОШИБКА: архив не найден: {archive_path}", file=sys.stderr)
            return 2
        archive_problems, archive_checked = check_archive(archive_path)
        problems.extend(archive_problems)
        if not args.quiet:
            print(f"Проверено записей в архиве: {archive_checked}")

    if problems:
        _report(problems, "нарушены правила окончаний строк")
        return 1

    if not args.quiet:
        print("Нарушений окончаний строк не найдено.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
