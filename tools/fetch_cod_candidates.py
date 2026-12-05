#!/usr/bin/env python3
"""Готовит библиотеку кандидатов из открытой базы COD для приёмки SrW N5.

Зачем: сайт COD (www.crystallography.net) из среды сборки недоступен — TLS
соединение сбрасывается на уровне шлюза. Открытая копия тех же записей COD
доступна в зеркале QualX на Zenodo (запись 23297507, файлы cod.zip и
cod_inorg.zip). Лицензия набора на Zenodo — CC-BY-4.0; сами записи COD
распространяются по лицензии CC0.

Зеркало хранит базу Topcryst в формате SQLite: cod_inorg.sq (сводка фаз:
формула, пространственная группа, RIR, список d и интенсивностей) и
cod_inorg.sq.info (ячейка и списки hkl). Файл читается без распаковки всего
архива: используются HTTP-запросы с диапазоном (Range).

Запуск (из корня репозитория):

    python tools/fetch_cod_candidates.py --out data/structures/cod_candidates.json

Результат: JSON со списком записей COD (формула, пространственная группа,
ячейка, RIR, hkl, интенсивности) и блоком происхождения.
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import struct
import time
import urllib.request
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

ZENODO_RECORD = "23297507"
ZENODO_FILE = "cod_inorg.zip"
URL = ("https://zenodo.org/api/records/" + ZENODO_RECORD +
       "/files/" + ZENODO_FILE + "/content")

# Записи COD, нужные для приёмки SrW N5 (обоснование — в PHASE_META).
DEFAULT_IDS = [2013050, 9005887, 2101169, 2101535, 5000093]

PHASE_META = {
    2013050: {
        "role": "целевая фаза (прокси)",
        "justification": (
            "W-гексаферрит с Sr в ячейке (P6(3)/mmc) — ближайший родственник "
            "целевого SrCo2Fe16O27 среди доступных записей COD: состав "
            "Co Fe16 O27 Sr Zn, гексагональная ячейка гексаферритового типа"),
        "chemistry": "W-гексаферрит (Sr)",
        "system": "hexagonal",
    },
    9005887: {
        "role": "кандидат",
        "justification": (
            "Co3O4 (шпинель, Fd-3m) — фаза, названная в имени измерения "
            "SrW_relax_Co3O4_X=2; ячейка a = 8,0821 Å ближе всего к справочной "
            "a = 8,0847 Å среди записей Co3O4 в зеркале"),
        "chemistry": "оксид кобальта (II, III)",
        "system": "cubic",
    },
    2101169: {
        "role": "кандидат",
        "justification": (
            "Fe2O3 (гематрит, R-3c) — типичная железооксидная примесь "
            "в порошковой пробе гексаферрита"),
        "chemistry": "оксид железа (III)",
        "system": "trigonal",
    },
    2101535: {
        "role": "кандидат",
        "justification": (
            "Fe3O4 (магнетит, Fd-3m) — фаза восстановления при синтезе "
            "и возможный побочный продукт"),
        "chemistry": "оксид железа (II, III)",
        "system": "cubic",
    },
    5000093: {
        "role": "кандидат",
        "justification": (
            "SrCO3 (арагонит, Pmcn) — карбонат стронция, обычная примесь "
            "при синтезе ферритов из SrCO3"),
        "chemistry": "карбонат стронция",
        "system": "orthorhombic",
    },
}


def fetch_range(url, start, end):
    request = urllib.request.Request(url, headers={"Range": "bytes=%d-%d" % (start, end)})
    with urllib.request.urlopen(request, timeout=300) as response:
        return response.read()


def remote_size(url):
    request = urllib.request.Request(url, headers={"Range": "bytes=0-0"})
    with urllib.request.urlopen(request, timeout=120) as response:
        return int(response.headers.get("Content-Range", "0/0").split("/")[-1])


def zip_entries(url):
    """Читает центральный каталог удалённого ZIP без скачивания всего файла."""
    total = remote_size(url)
    tail = fetch_range(url, max(0, total - 66000), total - 1)
    index = tail.rfind(b"PK" + bytes([5, 6]))
    if index < 0:
        raise RuntimeError("не найден EOCD в удалённом ZIP")
    cd_size, cd_offset = struct.unpack("<II", tail[index + 12:index + 20])
    catalog = fetch_range(url, cd_offset, cd_offset + cd_size - 1)
    entries = []
    position = 0
    while position < len(catalog) - 4 and catalog[position:position + 4] == b"PK" + bytes([1, 2]):
        header = catalog[position:position + 46]
        name_len, extra_len, comment_len = struct.unpack("<HHH", header[28:34])
        compressed = struct.unpack("<I", header[20:24])[0]
        local_offset = struct.unpack("<I", header[42:46])[0]
        name = catalog[position + 46:position + 46 + name_len].decode("utf-8", "replace")
        entries.append((name, compressed, local_offset))
        position += 46 + name_len + extra_len + comment_len
    return entries


def download_member(url, name, compressed, local_offset, target):
    """Скачивает и распаковывает одного участника архива (с кэшем на диске)."""
    if target.exists() and target.stat().st_size > 0:
        return target
    header = fetch_range(url, local_offset, local_offset + 30)
    name_len, extra_len = struct.unpack("<HH", header[26:30])
    start = local_offset + 30 + name_len + extra_len
    payload = fetch_range(url, start, start + compressed - 1)
    raw = zlib.decompressobj(-15).decompress(payload)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(raw)
    return target


def numbers(text):
    return [float(item) for item in text.split(",") if item.strip()]


def guess_system(cell):
    """Кристаллическая система по геометрии ячейки (запасной вариант)."""
    a, b, c = cell["a"], cell["b"], cell["c"]
    alpha, beta, gamma = cell["alpha"], cell["beta"], cell["gamma"]
    right = abs(alpha - 90) < 1e-6 and abs(beta - 90) < 1e-6
    if right and abs(gamma - 90) < 1e-6:
        if abs(a - b) < 1e-6 and abs(b - c) < 1e-6:
            return "cubic"
        if abs(a - b) < 1e-6:
            return "tetragonal"
        return "orthorhombic"
    if right and abs(gamma - 120) < 1e-6:
        return "trigonal"
    if right:
        return "hexagonal"
    return "monoclinic"


def build(cod_ids, cache):
    entries = zip_entries(URL)
    wanted = {
        "cod_inorg/cod_inorg.sq": cache / "cod_inorg.sq.sqlite",
        "cod_inorg/cod_inorg.sq.info": cache / "cod_inorg.sq.info.sqlite",
    }
    for name, compressed, local_offset in entries:
        if name in wanted:
            download_member(URL, name, compressed, local_offset, wanted[name])
    summary = sqlite3.connect(str(wanted["cod_inorg/cod_inorg.sq"]))
    cell_db = sqlite3.connect(str(wanted["cod_inorg/cod_inorg.sq.info"]))

    phases = []
    for cod_id in cod_ids:
        row = summary.execute(
            "select chemical_formula, spacegroup, rir, natoms, nreflections,"
            " dvalue, intensita from id where id = ?", (cod_id,)).fetchone()
        if row is None:
            raise RuntimeError("записи COD %d нет в зеркале" % cod_id)
        formula, spacegroup, rir, natoms, nreflections, dvalues, intensities = row
        info = cell_db.execute(
            "select a, b, c, alpha, beta, gamma, z, h, k, l from info where id = ?",
            (cod_id,)).fetchone()
        if info is None:
            raise RuntimeError("для записи COD %d нет ячейки" % cod_id)
        a, b, c, alpha, beta, gamma, z, h_list, k_list, l_list = info
        hkl = []
        for h, k, l in zip(numbers(h_list), numbers(k_list), numbers(l_list)):
            hkl.append([int(h), int(k), int(l)])
        values = numbers(intensities)
        if len(values) != len(hkl):
            raise RuntimeError(
                "у записи COD %d разошлись списки hkl и интенсивностей" % cod_id)
        meta = PHASE_META.get(cod_id, {})
        phases.append({
            "phase_id": "COD-%d" % cod_id,
            "name": "%s (COD %d)" % (formula, cod_id),
            "source": "COD %d" % cod_id,
            "system": meta.get("system") or guess_system(
                {"a": a, "b": b, "c": c, "alpha": alpha, "beta": beta, "gamma": gamma}),
            "cell": {"a": a, "b": b, "c": c,
                     "alpha": alpha, "beta": beta, "gamma": gamma},
            "hkl": hkl,
            "reference_intensities": values,
            "cod": {
                "cod_id": cod_id,
                "formula": formula,
                "space_group": spacegroup,
                "z": z,
                "natoms_in_cell": natoms,
                "n_reflections": nreflections,
                "rir_cod": rir,
                "rir_scale": "RIR в шкале COD (не I/Ic): несопоставим с I/Ic ядра",
                "chemistry": meta.get("chemistry", ""),
                "role": meta.get("role", "кандидат"),
                "justification": meta.get("justification", ""),
            },
        })
    return {
        "schema": "xrdtoolkit/cod-candidates/1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "provenance": {
            "database": "Crystallography Open Database (COD)",
            "cod_license": "CC0 1.0 (записи COD)",
            "mirror": "Zenodo record %s, файл %s" % (ZENODO_RECORD, ZENODO_FILE),
            "mirror_license": "CC-BY-4.0 (набор QualX reference databases from COD)",
            "mirror_url": URL,
            "cod_home": "https://www.crystallography.net/cod/",
            "note": ("Сайт COD из среды сборки недоступен (TLS-сброс шлюза); "
                     "записи взяты из открытого зеркала COD на Zenodo."),
            "retrieval_tool": "tools/fetch_cod_candidates.py",
        },
        "phases": phases,
    }


def main():
    parser = argparse.ArgumentParser(description="Библиотека кандидатов из COD")
    parser.add_argument("--out", default=str(ROOT / "data/structures/cod_candidates.json"))
    parser.add_argument("--cache", default=str(ROOT / ".cache/cod"))
    parser.add_argument("--ids", default=",".join(str(i) for i in DEFAULT_IDS))
    args = parser.parse_args()
    ids = [int(item) for item in args.ids.split(",") if item.strip()]
    payload = build(ids, Path(args.cache))
    target = Path(args.out)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(payload, ensure_ascii=False, indent=1), encoding="utf-8")
    print("записано:", target, "| фаз:", len(payload["phases"]))
    for phase in payload["phases"]:
        print("  ", phase["phase_id"], phase["name"], phase["cod"]["space_group"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
