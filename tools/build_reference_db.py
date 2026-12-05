#!/usr/bin/env python3
"""Сборка учебной базы эталонов (data/reference_db.csv).

Все записи помечены как SYNTHETIC-TEACHING: это учебные синтетические эталоны,
не справочные данные реальных веществ. Интенсивности нормированы на 100 для
сильнейшей линии фазы и относятся к интегральным площадям (area_relative).
Коэффициенты RIR заданы в соглашении Хилла–Хоуарда (RIR = 100 для корундума)
и также являются синтетическими.

Запуск:
    python tools/build_reference_db.py
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from xrdtoolkit.crystal import d_spacing  # noqa: E402

COLUMNS = [
    "phase_id", "name", "elements", "crystal_system", "centering", "extinction",
    "a", "b", "c", "alpha", "beta", "gamma", "space_group", "hkl", "d_A",
    "relative_intensity", "intensity_type", "rir", "source", "note",
]

PHASES = [
    {
        "phase_id": "SYN-NACL",
        "name": "синтетический NaCl (Fm-3m)",
        "elements": "Na,Cl",
        "crystal_system": "cubic",
        "centering": "F",
        "extinction": "",
        "cell": {"a": 5.640, "b": 5.640, "c": 5.640},
        "space_group": "Fm-3m",
        "intensity_type": "area_relative",
        "rir": 100.0,
        "lines": [
            ((1, 1, 1), 100.0), ((2, 0, 0), 55.0), ((2, 2, 0), 32.0),
            ((3, 1, 1), 16.0), ((2, 2, 2), 8.0), ((4, 0, 0), 6.0),
            ((3, 3, 1), 4.0), ((4, 2, 0), 3.0), ((4, 2, 2), 2.0),
            ((5, 1, 1), 1.5), ((4, 4, 0), 1.2),
        ],
        "note": "учебный эталон; интенсивности — интегральные площади",
    },
    {
        "phase_id": "SYN-QZ",
        "name": "синтетический цинковый блеск (F-43m)",
        "elements": "Zn,S",
        "crystal_system": "cubic",
        "centering": "F",
        "extinction": "diamond",
        "cell": {"a": 5.409, "b": 5.409, "c": 5.409},
        "space_group": "F-43m",
        "intensity_type": "area_relative",
        "rir": 46.0,
        "lines": [
            ((1, 1, 1), 100.0), ((2, 2, 0), 48.0), ((3, 1, 1), 22.0),
            ((4, 0, 0), 10.0), ((3, 3, 1), 6.0), ((4, 2, 2), 3.0),
            ((4, 4, 0), 2.0), ((5, 1, 1), 1.5), ((4, 4, 4), 1.0),
        ],
        "note": "учебный эталон; правило погашения diamond",
    },
    {
        "phase_id": "SYN-CUB-BIG",
        "name": "синтетический кубический P-эталон (посторонняя фаза)",
        "elements": "Si",
        "crystal_system": "cubic",
        "centering": "P",
        "extinction": "",
        "cell": {"a": 7.500, "b": 7.500, "c": 7.500},
        "space_group": "Pm-3m",
        "intensity_type": "area_relative",
        "rir": 30.0,
        "lines": [
            ((1, 0, 0), 100.0), ((1, 1, 0), 60.0), ((1, 1, 1), 45.0),
            ((2, 0, 0), 35.0), ((2, 1, 0), 25.0), ((2, 1, 1), 20.0),
            ((2, 2, 0), 15.0), ((3, 0, 0), 12.0), ((2, 2, 1), 10.0),
            ((3, 1, 0), 9.0), ((3, 1, 1), 8.0), ((2, 2, 2), 7.0),
            ((3, 2, 0), 6.0), ((3, 2, 1), 5.0), ((4, 0, 0), 4.0),
            ((4, 1, 0), 3.5), ((4, 1, 1), 3.0), ((4, 2, 0), 3.0),
            ((4, 2, 2), 2.5), ((5, 0, 0), 2.0), ((5, 1, 1), 1.8),
            ((6, 0, 0), 1.5),
        ],
        "note": "посторонняя фаза для проверки отбраковки",
    },
    {
        "phase_id": "SYN-HEX",
        "name": "синтетический гексагональный эталон (посторонняя фаза)",
        "elements": "Mg",
        "crystal_system": "hexagonal",
        "centering": "P",
        "extinction": "",
        "cell": {"a": 3.200, "b": 3.200, "c": 5.200, "alpha": 90.0,
                 "beta": 90.0, "gamma": 120.0},
        "space_group": "P6/mmm",
        "intensity_type": "area_relative",
        "rir": 25.0,
        "lines": [
            ((1, 0, 0), 100.0), ((0, 0, 2), 60.0), ((1, 0, 1), 55.0),
            ((1, 0, 2), 40.0), ((1, 1, 0), 35.0), ((1, 0, 3), 30.0),
            ((2, 0, 1), 25.0), ((0, 0, 4), 20.0), ((2, 0, 2), 15.0),
            ((2, 0, 3), 12.0), ((0, 0, 6), 9.0),
        ],
        "note": "посторонняя фаза для проверки отбраковки",
    },
    {
        "phase_id": "SYN-CACO3",
        "name": "синтетический кальцитоподобный эталон (без RIR)",
        "elements": "Ca,C,O",
        "crystal_system": "hexagonal",
        "centering": "P",
        "extinction": "",
        "cell": {"a": 5.200, "b": 5.200, "c": 13.200, "alpha": 90.0,
                 "beta": 90.0, "gamma": 120.0},
        "space_group": "R-3c (упрощённый)",
        "intensity_type": "area_relative",
        "rir": None,
        "lines": [
            ((0, 1, 2), 100.0), ((1, 0, 4), 45.0), ((0, 0, 6), 25.0),
            ((1, 1, 0), 35.0), ((1, 1, 3), 30.0), ((2, 0, 2), 22.0),
            ((0, 1, 8), 12.0), ((1, 1, 6), 18.0), ((2, 1, 1), 14.0),
            ((3, 0, 0), 10.0), ((2, 1, 4), 8.0), ((0, 2, 4), 9.0),
        ],
        "note": "RIR отсутствует — количественный анализ для этой фазы недоступен",
    },
]


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Сборка учебной базы эталонов")
    parser.add_argument("--out", default=str(ROOT / "data" / "reference_db.csv"))
    args = parser.parse_args(argv)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        for phase in PHASES:
            cell = phase["cell"]
            for hkl, intensity in phase["lines"]:
                d = d_spacing(phase["crystal_system"], cell, hkl)
                writer.writerow({
                    "phase_id": phase["phase_id"],
                    "name": phase["name"],
                    "elements": phase["elements"],
                    "crystal_system": phase["crystal_system"],
                    "centering": phase["centering"],
                    "extinction": phase["extinction"],
                    "a": cell["a"], "b": cell.get("b", cell["a"]), "c": cell["c"],
                    "alpha": cell.get("alpha", 90.0),
                    "beta": cell.get("beta", 90.0),
                    "gamma": cell.get("gamma", 90.0),
                    "space_group": phase["space_group"],
                    "hkl": ",".join(str(v) for v in hkl),
                    "d_A": f"{d:.6f}",
                    "relative_intensity": f"{intensity:g}",
                    "intensity_type": phase["intensity_type"],
                    "rir": "" if phase["rir"] is None else f"{phase['rir']:g}",
                    "source": "SYNTHETIC-TEACHING",
                    "note": phase["note"],
                })
    print(f"База эталонов записана: {out_path} "
          f"({len(PHASES)} фаз, {sum(len(p['lines']) for p in PHASES)} отражений)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
