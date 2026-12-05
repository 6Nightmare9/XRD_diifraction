#!/usr/bin/env python3
"""Проверка символов PE: все ли импортируемые имена есть в поставляемых DLL.

Используется упаковщиком Windows-поставки (tools/package_windows.py) и может
запускаться отдельно:

    python tools/check_pe_symbols.py dist/windows

Для каждого PE-файла в каталоге читается таблица импортов; для каждой
импортируемой DLL ищется файл в этом же каталоге (включая platforms/) и
проверяется, что все импортируемые символы есть в её таблице экспорта.
Системные DLL Windows не проверяются: их состав определяет система.
Импорт по номеру (ordinal) не проверяется — он не содержит имени.

Код возврата: 0 — расхождений нет, 1 — найдены отсутствующие символы.
"""

from __future__ import annotations

import struct
import sys
from pathlib import Path

#: Системные DLL Windows: их таблиц экспорта в поставке нет и быть не должно.
SYSTEM_DLL_PREFIXES = (
    "api-ms-win-", "msvcp", "msvcr", "vcruntime", "ucrtbase",
)
SYSTEM_DLLS = {
    "advapi32.dll", "bcrypt.dll", "cfgmgr32.dll", "combase.dll",
    "comctl32.dll", "comdlg32.dll", "crypt32.dll", "cryptbase.dll",
    "d3d11.dll", "dcomp.dll", "dwrite.dll", "dwmapi.dll", "dxgi.dll",
    "gdi32.dll", "gdi32full.dll", "glu32.dll", "imm32.dll", "kernel32.dll",
    "kernelbase.dll", "mpr.dll", "msasn1.dll", "netapi32.dll", "ntdll.dll",
    "ole32.dll", "oleaut32.dll", "opengl32.dll", "psapi.dll", "rpcrt4.dll",
    "sechost.dll", "secur32.dll", "shell32.dll", "shlwapi.dll", "user32.dll",
    "userenv.dll", "usp10.dll", "uxtheme.dll", "version.dll", "winmm.dll",
    "wldap32.dll", "ws2_32.dll", "wtsapi32.dll",
}


def _sections(data: bytes, pe_offset: int):
    coff = pe_offset + 4
    count = struct.unpack_from("<H", data, coff + 2)[0]
    size_of_optional = struct.unpack_from("<H", data, coff + 16)[0]
    table = coff + 20 + size_of_optional
    result = []
    for index in range(count):
        entry = table + 40 * index
        if entry + 40 > len(data):
            break
        virtual_size, virtual_address, raw_size, raw_pointer = struct.unpack_from(
            "<IIII", data, entry + 8)
        result.append((virtual_address, max(virtual_size, raw_size), raw_pointer))
    return result


def _load(path: Path):
    data = path.read_bytes()
    if len(data) < 0x40 or data[:2] != b"MZ":
        return None
    pe_offset = struct.unpack_from("<I", data, 0x3C)[0]
    if pe_offset + 24 > len(data) or data[pe_offset:pe_offset + 4] != b"PE\0\0":
        return None
    coff = pe_offset + 4
    size_of_optional = struct.unpack_from("<H", data, coff + 16)[0]
    optional = coff + 20
    magic = struct.unpack_from("<H", data, optional)[0]
    directories = optional + (112 if magic == 0x20B else 96)
    sections = _sections(data, pe_offset)

    def to_offset(rva: int):
        for address, size, raw in sections:
            if address <= rva < address + size:
                return raw + (rva - address)
        return None

    return data, directories, to_offset, magic


def import_symbols(path: Path) -> dict[str, list[str]]:
    """Возвращает {имя DLL: [импортируемые символы]} для PE-файла."""
    loaded = _load(path)
    if loaded is None:
        return {}
    data, directories, to_offset, magic = loaded
    pointer_size = 8 if magic == 0x20B else 4
    import_rva = struct.unpack_from("<I", data, directories + 8)[0]
    if not import_rva:
        return {}
    result: dict[str, list[str]] = {}
    offset = to_offset(import_rva)
    while offset is not None and offset + 20 <= len(data):
        # Дескриптор импорта: OriginalFirstThunk (0), TimeDateStamp (4),
        # ForwarderChain (8), Name (12), FirstThunk (16).
        first_thunk = struct.unpack_from("<I", data, offset)[0]
        name_rva = struct.unpack_from("<I", data, offset + 12)[0]
        iat = struct.unpack_from("<I", data, offset + 16)[0]
        if not name_rva:
            break
        name_offset = to_offset(name_rva)
        if name_offset is None:
            break
        end = data.find(b"\0", name_offset)
        dll = data[name_offset:end].decode("ascii", "replace")
        names: list[str] = []
        # Без ILT используется IAT; до загрузки она содержит те же указатели.
        thunk = to_offset(first_thunk if first_thunk else iat)
        while thunk is not None and thunk + pointer_size <= len(data):
            if pointer_size == 8:
                value = struct.unpack_from("<Q", data, thunk)[0]
            else:
                value = struct.unpack_from("<I", data, thunk)[0]
            if not value:
                break
            ordinal_flag = 1 << (pointer_size * 8 - 1)
            if not value & ordinal_flag:
                hint_offset = to_offset(value & 0x7FFFFFFF)
                if hint_offset is not None:
                    symbol_end = data.find(b"\0", hint_offset + 2)
                    names.append(data[hint_offset + 2:symbol_end].decode("ascii", "replace"))
            thunk += pointer_size
        result.setdefault(dll, []).extend(names)
        offset += 20
    return result


def export_names(path: Path) -> set[str]:
    """Возвращает множество экспортируемых имён PE-файла."""
    loaded = _load(path)
    if loaded is None:
        return set()
    data, directories, to_offset, _ = loaded
    export_rva = struct.unpack_from("<I", data, directories)[0]
    if not export_rva:
        return set()
    base = to_offset(export_rva)
    if base is None:
        return set()
    number_of_names = struct.unpack_from("<I", data, base + 24)[0]
    names_rva = struct.unpack_from("<I", data, base + 32)[0]
    names_offset = to_offset(names_rva)
    if names_offset is None:
        return set()
    result: set[str] = set()
    for index in range(number_of_names):
        entry = names_offset + 4 * index
        if entry + 4 > len(data):
            break
        name_offset = to_offset(struct.unpack_from("<I", data, entry)[0])
        if name_offset is None:
            continue
        end = data.find(b"\0", name_offset)
        result.add(data[name_offset:end].decode("ascii", "replace"))
    return result


def is_system_dll(name: str) -> bool:
    lowered = name.lower()
    if lowered in SYSTEM_DLLS:
        return True
    return any(lowered.startswith(prefix) for prefix in SYSTEM_DLL_PREFIXES)


def check_layout(directory: Path) -> list[dict]:
    """Проверяет все PE-файлы каталога поставки.

    Возвращает список расхождений: импортёр, DLL и отсутствующие символы.
    """
    files = [path for path in directory.rglob("*") if path.is_file()]
    available = {path.name.lower(): path for path in files}
    exports: dict[str, set[str]] = {}
    problems: list[dict] = []
    for path in sorted(files):
        if path.suffix.lower() not in (".dll", ".exe"):
            continue
        for dll, symbols in import_symbols(path).items():
            lowered = dll.lower()
            if is_system_dll(dll):
                continue
            target = available.get(lowered)
            if target is None:
                problems.append({"importer": str(path), "dll": dll,
                                 "missing": symbols, "reason": "DLL нет в поставке"})
                continue
            if lowered not in exports:
                exports[lowered] = export_names(target)
            missing = [symbol for symbol in symbols if symbol not in exports[lowered]]
            if missing:
                problems.append({"importer": str(path), "dll": dll,
                                 "missing": missing,
                                 "reason": "символа нет в таблице экспорта"})
    return problems


def main(argv=None) -> int:
    arguments = list(sys.argv[1:] if argv is None else argv)
    if not arguments:
        print("использование: python tools/check_pe_symbols.py <каталог поставки>",
              file=sys.stderr)
        return 2
    directory = Path(arguments[0]).resolve()
    if not directory.is_dir():
        print(f"ОШИБКА: каталог не найден: {directory}", file=sys.stderr)
        return 2
    problems = check_layout(directory)
    if not problems:
        print(f"Проверка символов: {directory} — расхождений нет")
        return 0
    print(f"Найдено расхождений: {len(problems)}")
    for problem in problems:
        print(f"  импортёр: {problem['importer']}")
        print(f"  DLL:      {problem['dll']} ({problem['reason']})")
        print(f"  нет символов ({len(problem['missing'])}): "
              + ", ".join(problem["missing"][:12]) + " ...")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
