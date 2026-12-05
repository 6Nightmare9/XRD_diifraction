#!/usr/bin/env python3
"""Сборка Windows-поставки xrdtoolkit из ПРОВЕРЕННОЙ раскладки.

Раскладку DLL собирает и проверяет tools/build_qt_windows.sh: он кладёт в
windows_build/ исполняемый файл окна, Qt5, ICU, C++ runtime и платформенный
плагин, а затем сверяет таблицы импорта и экспорта. Этот скрипт ничего не
дособирает — он копирует проверенную раскладку целиком, добавляет к ней
командную строку, тесты и их данные, повторяет проверку символов на уже
собранном каталоге поставки и пишет манифест.

Используется только стандартная библиотека Python.

Что попадает в поставку:

1. xrdtoolkit-qt.exe и все DLL из windows_build/ (раскладка владельца).
2. platforms/qwindows.dll.
3. xrd-core.exe и xrdcore_tests.exe из каталога ядра (core/bin, ключ
   --core-dir): та же проверенная сборка, что и в полном архиве
   tools/build_release.py.
4. Каталог testdata/ — ресурсы тестов по списку core/tests/testdata.txt
   (тот же список читают CMake и сами тесты).

Раскладка архива (корень распакованного ZIP):

    xrd-core.exe, xrdtoolkit-qt.exe, xrdcore_tests.exe,
    *.dll, platforms/qwindows.dll, testdata/..., manifest.json, manifest.txt

Именно эту раскладку проверяет tools/verify_distribution.py --dist-dir:
бинарники ищутся только внутри распакованного архива.

Манифест manifest.json и manifest.txt содержат: ревизию исходников,
архитектуру, версии компилятора и Qt5, путь и SHA-256 каждого бинарника.

Код возврата: 0 — поставка собрана и проверка символов пройдена;
1 — проверка символов не пройдена (упаковка не считается успешной);
2 — раскладка неполна (нет exe, плагина или ресурсов тестов).

Запуск:

    QT_WIN=/путь/к/root/mingw64 python3 tools/package_windows.py --zip

Ключи:

    --build-dir DIR   каталог проверенной раскладки (по умолчанию windows_build)
    --qt-win DIR      каталог Qt5 для Windows из MSYS2 (или $QT_WIN)
    --out DIR         каталог поставки (по умолчанию dist/windows)
    --core-dir DIR    каталог с xrd-core.exe и xrdcore_tests.exe
                      (по умолчанию core/bin)
    --extra FILE      дополнительный файл поставки (ключ можно повторять)
    --revision REV    ревизия исходников (по умолчанию — git или хеш дерева)
    --version VER     версия проекта в манифесте
    --zip             собрать zip-архив поставки рядом с каталогом
    --skip-symbol-check  не запускать проверку символов (только для отладки)
    --dry-run         ничего не копировать, только показать план
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import zipfile
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

#: Схема манифеста поставки.
MANIFEST_SCHEMA = "xrdtoolkit/manifest/2"

MANIFEST_JSON = "manifest.json"
MANIFEST_TEXT = "manifest.txt"

#: Единственный список обязательных ресурсов тестов.
TESTDATA_LIST = ROOT / "core" / "tests" / "testdata.txt"

#: DLL C++ runtime: они приходят из того же снимка MSYS2, что и ICU.
CXX_RUNTIME_DLLS = ("libstdc++-6.dll", "libgcc_s_seh-1.dll", "libwinpthread-1.dll")

#: Исполняемые файлы ядра, которые обязаны быть в поставке.
CORE_EXE_NAMES = ("xrd-core.exe", "xrdcore_tests.exe")


class PackagingError(RuntimeError):
    """Ошибка сборки поставки: в сообщении — что именно не так."""


# --- вспомогательные функции --------------------------------------------------


def windows_archive_path(out_dir: Path, version: str) -> Path:
    """Путь к архиву Windows-поставки: xrdtoolkit-<версия>-windows.zip.

    Версия в имени совпадает с версией в манифесте и с версией полного
    архива (tools/build_release.py).
    """
    return out_dir.parent / f"xrdtoolkit-{version}-windows.zip"


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_machine(path: Path) -> str:
    """Архитектура PE-файла по полю Machine."""
    try:
        data = path.read_bytes()[:0x100]
    except OSError:
        return "unknown"
    if len(data) < 0x40 or data[:2] != b"MZ":
        return "unknown"
    pe_offset = struct.unpack_from("<I", data, 0x3C)[0]
    if pe_offset + 6 > len(data) or data[pe_offset:pe_offset + 4] != b"PE\0\0":
        return "unknown"
    machine = struct.unpack_from("<H", data, pe_offset + 4)[0]
    return {0x014C: "x86", 0x8664: "x86-64", 0xAA64: "ARM64"}.get(
        machine, f"unknown(0x{machine:04X})")


def tool_version(command: list[str]) -> str:
    """Строка версии компилятора или причина, почему её не удалось получить.

    Wine печатает в stderr свои предупреждения (например, про отсутствие
    wine32), поэтому версия ищется по шаблону «компилятор + номер версии», а
    не берётся первой строкой вывода.
    """
    environment = dict(os.environ)
    environment.setdefault("WINEDEBUG", "-all")
    try:
        proc = subprocess.run(command, capture_output=True, text=True,
                              timeout=180, env=environment)
    except FileNotFoundError:
        return "не найден"
    except (OSError, subprocess.SubprocessError) as error:
        return f"ошибка запуска: {error}"
    lines = ((proc.stdout or "") + "\n" + (proc.stderr or "")).strip().splitlines()
    for line in lines:
        if re.search(r"(g\+\+|gcc|clang)[^\n]*\d+\.\d+", line, re.IGNORECASE):
            return line.strip()[:200]
    return lines[0][:200] if lines else f"нет вывода (код {proc.returncode})"


def project_version(root: Path, override: str | None) -> str:
    if override:
        return override
    cmake = root / "CMakeLists.txt"
    if cmake.is_file():
        text = cmake.read_text(encoding="utf-8", errors="replace")
        match = re.search(r"project\s*\(\s*xrdtoolkit\s+VERSION\s+([0-9][^\s)]*)", text)
        if match:
            return match.group(1)
    init = root / "xrdtoolkit" / "__init__.py"
    if init.is_file():
        text = init.read_text(encoding="utf-8", errors="replace")
        match = re.search(r"__version__\s*=\s*[\"']([^\"']+)[\"']", text)
        if match:
            return match.group(1)
    return "unknown"


def source_revision(root: Path, override: str | None) -> dict:
    """Ревизия исходников: полный SHA коммита, короткий SHA, «грязное» дерево.

    Полный SHA обязателен: он попадает в поле revision манифеста, и по нему
    исходники поставки опознаются однозначно. Короткий SHA и признак
    «грязного» дерева — справочные: они показывают, совпадают ли исходники
    поставки с зафиксированным коммитом.

    Репозиторий может быть не под git, поэтому ревизия всегда вычисляется и
    по содержимому: этого достаточно, чтобы две поставки можно было сравнить.
    """
    if override:
        sha = override.strip()
        return {"sha": sha, "short": sha[:12], "dirty": None,
                "source": "задана вручную"}
    try:
        full = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"],
                              capture_output=True, text=True, timeout=30)
        if full.returncode == 0 and full.stdout.strip():
            sha = full.stdout.strip()
            short = subprocess.run(
                ["git", "-C", str(root), "rev-parse", "--short=12", "HEAD"],
                capture_output=True, text=True, timeout=30)
            status = subprocess.run(
                ["git", "-C", str(root), "status", "--porcelain"],
                capture_output=True, text=True, timeout=60)
            return {
                "sha": sha,
                "short": short.stdout.strip() if short.returncode == 0 else sha[:12],
                "dirty": bool(status.stdout.strip()) if status.returncode == 0 else None,
                "source": "git",
            }
    except (OSError, subprocess.SubprocessError):
        pass
    digest = hashlib.sha256()
    files: list[Path] = []
    for directory in ("core/include", "core/src", "core/tests", "qt/src", "tools"):
        base = root / directory
        if base.is_dir():
            files.extend(sorted(p for p in base.rglob("*") if p.is_file()))
    for path in sorted(files):
        digest.update(str(path.relative_to(root)).encode("utf-8"))
        digest.update(b"\0")
        digest.update(path.read_bytes())
        digest.update(b"\0")
    return {"sha": f"tree:{digest.hexdigest()}", "short": digest.hexdigest()[:12],
            "dirty": None, "source": "хеш дерева исходников"}


def qt_version(qt_win: Path | None) -> str:
    """Версия Qt5 из конфигурации пакета MSYS2."""
    if qt_win is None:
        return "не указана"
    for candidate in (
        qt_win / "lib" / "cmake" / "Qt5Core" / "Qt5CoreConfigVersion.cmake",
        qt_win / "lib" / "cmake" / "Qt5Core" / "Qt5CoreConfigExtras.cmake",
    ):
        if candidate.is_file():
            text = candidate.read_text(encoding="utf-8", errors="replace")
            match = re.search(r'set\(PACKAGE_VERSION\s+"?([0-9][^")\s]*)"?', text)
            if match:
                return match.group(1)
    return "не найдена в " + str(qt_win / "lib" / "cmake")


def count_expected_tests(root: Path) -> int | None:
    """Число тестов ядра в дереве исходников (по макросам TEST).

    Значение попадает в манифест, чтобы проверка поставки знала, сколько
    тестов должно пройти, и не зависела от зашитой константы.
    """
    total = 0
    tests_dir = root / "core" / "tests"
    if not tests_dir.is_dir():
        return None
    pattern = re.compile(r"(?m)^TEST\(")
    for path in sorted(tests_dir.glob("*.cpp")):
        try:
            text = path.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        total += len(pattern.findall(text))
    return total or None


def read_testdata_list(path: Path) -> list[tuple[str, str]]:
    """Читает core/tests/testdata.txt: [(путь в репозитории, путь в testdata)]."""
    if not path.is_file():
        raise PackagingError(f"нет списка ресурсов тестов: {path}")
    entries: list[tuple[str, str]] = []
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        if "|" not in stripped:
            raise PackagingError(f"{path}:{number}: в строке нет разделителя «|»")
        source, target = (part.strip() for part in stripped.split("|", 1))
        if not source or not target:
            raise PackagingError(f"{path}:{number}: пустой путь")
        entries.append((source, target))
    if not entries:
        raise PackagingError(f"{path}: список ресурсов пуст")
    return entries


def check_symbols(directory: Path) -> tuple[int, str]:
    """Запускает tools/check_pe_symbols.py на каталоге поставки."""
    script = ROOT / "tools" / "check_pe_symbols.py"
    proc = subprocess.run([sys.executable, str(script), str(directory)],
                          capture_output=True, text=True, timeout=600)
    output = ((proc.stdout or "") + (proc.stderr or "")).strip()
    return proc.returncode, output


def manifest_text(manifest: dict) -> str:
    lines: list[str] = []
    project = manifest["project"]
    lines.append("Поставка xrdtoolkit — манифест сборки")
    lines.append("")
    lines.append(f"Проект:         {project['name']} {project['version']}")
    lines.append(f"Ревизия (SHA): {manifest['revision']}")
    lines.append(f"Ревизия (короткая): {manifest.get('revision_short', '')}")
    dirty = manifest.get("revision_dirty")
    if dirty is True:
        state = "есть незафиксированные изменения"
    elif dirty is False:
        state = "чистое"
    else:
        state = "неизвестно"
    lines.append(f"Рабочее дерево: {state}")
    lines.append(f"Архитектура:    {manifest['architecture']}")
    lines.append(f"Дата сборки:    {manifest['build_date']}")
    lines.append(f"Компилятор:     {manifest['compiler'].get('command', 'не задан')}")
    lines.append(f"Версия компилятора: {manifest['compiler'].get('version', 'неизвестна')}")
    for name, info in (manifest.get("compilers") or {}).items():
        lines.append(f"Компилятор ({name}): {info.get('command', 'не задан')}")
        lines.append(f"Версия ({name}): {info.get('version', 'неизвестна')}")
    lines.append(f"Qt5:            {manifest['qt'].get('version', 'неизвестна')}")
    lines.append(f"Каталог Qt5:    {manifest['qt'].get('path') or 'не указан'}")
    lines.append(f"Раскладка:      {manifest['layout_dir']}")
    lines.append(f"Исполняемый:    {manifest['main_executable']}")
    lines.append("")
    lines.append("Файлы поставки (SHA-256):")
    for entry in manifest["files"]:
        lines.append(f"  {entry['sha256']}  {entry['size']:>10}  {entry['path']}")
        if entry.get("source"):
            lines.append(f"      источник: {entry['source']}")
    if manifest["testdata"]:
        lines.append("")
        lines.append("Ресурсы тестов (testdata/):")
        for entry in manifest["testdata"]:
            lines.append(f"  {entry['sha256']}  {entry['size']:>10}  {entry['path']}")
    if manifest["warnings"]:
        lines.append("")
        lines.append("Предупреждения:")
        for warning in manifest["warnings"]:
            lines.append(f"  * {warning}")
    lines.append("")
    return "\n".join(lines)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Сборка Windows-поставки xrdtoolkit из проверенной раскладки")
    parser.add_argument("--build-dir", default=None,
                        help="каталог проверенной раскладки (по умолчанию windows_build)")
    parser.add_argument("--qt-win", default=None,
                        help="каталог Qt5 для Windows из MSYS2 (или $QT_WIN)")
    parser.add_argument("--out", default=None,
                        help="каталог поставки (по умолчанию dist/windows)")
    parser.add_argument("--core-dir", default=None,
                        help="каталог с xrd-core.exe и xrdcore_tests.exe "
                             "(по умолчанию core/bin)")
    parser.add_argument("--extra", action="append", default=[],
                        help="дополнительный файл поставки (ключ можно повторять)")
    parser.add_argument("--revision", default=None,
                        help="ревизия исходников (по умолчанию — git или хеш дерева)")
    parser.add_argument("--version", default=None, help="версия проекта в манифесте")
    parser.add_argument("--compiler", default=None,
                        help="компилятор окна (по умолчанию — g++.exe из QT_WIN)")
    parser.add_argument("--zip", action="store_true", help="собрать zip-архив поставки")
    parser.add_argument("--skip-symbol-check", action="store_true",
                        help="не запускать проверку символов (только для отладки)")
    parser.add_argument("--dry-run", action="store_true",
                        help="ничего не копировать, только показать план")
    args = parser.parse_args(argv)

    build_dir = Path(args.build_dir).resolve() if args.build_dir else ROOT / "windows_build"
    qt_win = Path(args.qt_win).resolve() if args.qt_win else (
        Path(os.environ["QT_WIN"]).resolve() if os.environ.get("QT_WIN") else None)
    out_dir = Path(args.out).resolve() if args.out else ROOT / "dist" / "windows"
    version = project_version(ROOT, args.version)
    revision = source_revision(ROOT, args.revision)

    exe = build_dir / "xrdtoolkit-qt.exe"
    if not exe.is_file():
        print(f"ОШИБКА: не найден исполняемый файл окна: {exe}", file=sys.stderr)
        print("Соберите окно: QT_WIN=<путь> sh tools/build_qt_windows.sh", file=sys.stderr)
        return 2

    # --- раскладка владельца -------------------------------------------------
    layout: list[tuple[str, Path]] = [(exe.name, exe)]
    for path in sorted(build_dir.glob("*.dll")):
        layout.append((path.name, path))
    plugin = build_dir / "platforms" / "qwindows.dll"
    if not plugin.is_file():
        print(f"ОШИБКА: в раскладке нет платформенного плагина: {plugin}", file=sys.stderr)
        return 2
    layout.append(("platforms/qwindows.dll", plugin))

    warnings: list[str] = []
    if qt_win is None:
        warnings.append("QT_WIN не указан — источник DLL не зафиксирован в манифесте")
    else:
        for name in CXX_RUNTIME_DLLS:
            shipped = build_dir / name
            reference = qt_win / "bin" / name
            if not shipped.is_file():
                warnings.append(f"в раскладке нет {name}")
            elif reference.is_file() and sha256_of(shipped) != sha256_of(reference):
                warnings.append(
                    f"{name} в раскладке отличается от {reference}: "
                    "runtime и ICU могут быть из разных снимков")

    # --- исполняемые файлы ядра ---------------------------------------------
    # Ядро и тесты обязаны быть в поставке: без них проверка --dist-dir
    # не может выполнить шаги «смесь 70/30» и «комплектные тесты».
    core_dir = (Path(args.core_dir).resolve() if args.core_dir
                else ROOT / "core" / "bin")
    for name in CORE_EXE_NAMES:
        candidate = core_dir / name
        if not candidate.is_file():
            print(f"ОШИБКА: не найден исполняемый файл ядра: {candidate}",
                  file=sys.stderr)
            print("Соберите ядро: sh tools/build_core_binaries.sh", file=sys.stderr)
            return 2
        if all(relative != name for relative, _ in layout):
            layout.append((name, candidate))

    # --- дополнительные файлы ------------------------------------------------
    for extra in args.extra:
        extra_path = Path(extra).resolve()
        if not extra_path.is_file():
            print(f"ОШИБКА: дополнительный файл не найден: {extra_path}", file=sys.stderr)
            return 2
        if all(relative != extra_path.name for relative, _ in layout):
            layout.append((extra_path.name, extra_path))

    # --- ресурсы тестов ------------------------------------------------------
    try:
        testdata = read_testdata_list(TESTDATA_LIST)
    except PackagingError as error:
        print(f"ОШИБКА: {error}", file=sys.stderr)
        return 2
    testdata_entries: list[dict] = []
    for source, target in testdata:
        source_path = ROOT / source
        if not source_path.is_file():
            print(f"ОШИБКА: нет ресурса тестов {source} "
                  f"(ожидался файл {source_path})", file=sys.stderr)
            return 2
        testdata_entries.append({
            "path": f"testdata/{target}",
            "source": str(source_path),
            "size": source_path.stat().st_size,
            "sha256": sha256_of(source_path),
        })

    # --- компилятор и Qt -----------------------------------------------------
    if args.compiler:
        compiler_command = args.compiler
    elif qt_win is not None and (qt_win / "bin" / "g++.exe").is_file():
        compiler_command = f"wine {qt_win / 'bin' / 'g++.exe'}"
    else:
        compiler_command = os.environ.get("CXX", "x86_64-w64-mingw32-g++-posix")
    compiler_version = tool_version([*compiler_command.split(), "--version"])

    # Ядро и тесты собираются другим компилятором (кросс-компилятор
    # mingw-w64), и его версия тоже записывается в манифест: по манифесту
    # видно, чем собран каждый исполняемый файл поставки.
    core_compiler = os.environ.get("MINGW_CXX_COMPILER",
                                   "x86_64-w64-mingw32-g++-posix")
    core_cache = ROOT / "core" / "build-windows" / "CMakeCache.txt"
    if core_cache.is_file():
        cache_text = core_cache.read_text(encoding="utf-8", errors="replace")
        match = re.search(r"^CMAKE_CXX_COMPILER:[^=]*=(.+)$", cache_text,
                          re.MULTILINE)
        if match:
            core_compiler = match.group(1).strip()
    core_compiler_version = tool_version([core_compiler, "--version"])

    manifest = {
        "schema": MANIFEST_SCHEMA,
        "expected_tests": count_expected_tests(ROOT),
        "project": {"name": "xrdtoolkit", "version": version},
        # Полный SHA исходников (40 знаков) — по нему поставка опознаётся.
        "revision": revision["sha"],
        "revision_short": revision["short"],
        "revision_dirty": revision["dirty"],
        "revision_source": revision["source"],
        "architecture": read_machine(exe),
        "build_date": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "compiler": {"command": compiler_command, "version": compiler_version},
        "compilers": {
            "qt_window": {"command": compiler_command,
                          "version": compiler_version},
            "core": {"command": core_compiler,
                     "version": core_compiler_version},
        },
        "testdata_root": "testdata",
        "qt": {"version": qt_version(qt_win), "path": str(qt_win) if qt_win else None},
        "layout_dir": str(build_dir),
        "main_executable": exe.name,
        "files": [
            {
                "path": relative,
                "source": str(source),
                "size": source.stat().st_size,
                "sha256": sha256_of(source),
                "kind": "exe" if source.suffix.lower() == ".exe" else "dll",
            }
            for relative, source in layout
        ],
        "testdata": testdata_entries,
        "warnings": warnings,
    }

    print(f"Поставка:    {out_dir}")
    print(f"Проект:      xrdtoolkit {version} ({revision['sha']})")
    print(f"Архитектура: {manifest['architecture']}")
    print(f"Компилятор:  {compiler_command} — {compiler_version}")
    print(f"Qt5:         {manifest['qt']['version']}")
    print(f"Файлов:      {len(layout)} + ресурсов тестов {len(testdata_entries)}")
    for warning in warnings:
        print(f"ВНИМАНИЕ: {warning}")

    if args.dry_run:
        print("\nРежим --dry-run: файлы не копируются.")
        for entry in manifest["files"]:
            print(f"  {entry['sha256']}  {entry['path']}")
        return 0

    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    for relative, source in layout:
        target = out_dir / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
    for entry in testdata_entries:
        target = out_dir / entry["path"]
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(entry["source"], target)

    # --- проверка символов на собранной поставке -----------------------------
    symbol_status = 0
    if not args.skip_symbol_check:
        print("\n== Проверка символов импорта в поставке ==")
        symbol_status, output = check_symbols(out_dir)
        print(output)
    manifest["symbol_check"] = {
        "status": "PASS" if symbol_status == 0 else "FAIL",
        "returncode": symbol_status,
        "skipped": bool(args.skip_symbol_check),
    }

    (out_dir / MANIFEST_JSON).write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out_dir / MANIFEST_TEXT).write_text(manifest_text(manifest), encoding="utf-8")

    if args.zip:
        # Имя архива Windows-поставки содержит ту же версию, что и полный
        # архив (tools/build_release.py) и манифест внутри.
        archive = windows_archive_path(out_dir, version)
        if archive.exists():
            archive.unlink()
        # Корень архива — корень раскладки: файлы кладутся без
        # вложенного каталога, поэтому распакованный ZIP проверяется
        # командой verify_distribution.py --dist-dir <каталог>.
        with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as bundle:
            for path in sorted(out_dir.rglob("*")):
                if path.is_file():
                    bundle.write(path, path.relative_to(out_dir))
        print(f"Архив: {archive}")

    if symbol_status != 0:
        print("\nПРОВАЛ: проверка символов не пройдена — поставка не собирается.",
              file=sys.stderr)
        return 1

    print("\nГотово.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
