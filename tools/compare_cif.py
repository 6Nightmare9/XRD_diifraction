#!/usr/bin/env python3
"""Сверка расчёта эталона по CIF: ядро C++ ↔ эталонный Python-конвейер.

Запуск:

    python3 tools/compare_cif.py --binary core/build/xrd-core

Для каждого файла `tests/data/cod_*.cif` выполняются два независимых
расчёта:

* ядро: `xrd-core cif --input Файл --out результат.json`;
* Python: `xrdtoolkit.cif.structure_from_cif` + `powder_lines` и
  `xrdtoolkit.scattering_factor.scattering_from_structure`.

Сравниваются параметры ячейки, пространственная группа, число линий,
межплоскостные расстояния, положения линий, интенсивности, кратности и
коэффициент рассеяния I/Ic. Расхождения печатаются с величиной; итог —
в конце.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from xrdtoolkit.cif import (cell_volume_A3, powder_lines, read_cif,  # noqa: E402
                             structure_from_cif)
from xrdtoolkit.scattering_factor import (corundum_reference,  # noqa: E402
                                           scattering_from_structure)

WAVELENGTH = 1.5406
D_MIN = 1.0
MAX_INDEX = 24

#: Допуски: абсолютный для длин, относительный для интенсивностей.
TOL_LENGTH = 1e-6
TOL_RELATIVE = 1e-6


def canonical_hkl(hkl: tuple[int, int, int]) -> tuple[int, int, int]:
    """Канонический знак индексов (как в базе эталонов)."""
    values = [int(v) for v in hkl]
    for value in values:
        if value != 0:
            if value < 0:
                values = [-v for v in values]
            break
    return (values[0], values[1], values[2])


def run_core(binary: Path, cif: Path, out_json: Path) -> dict:
    """Расчёт эталона ядром C++."""
    command = [str(binary), "cif", "--input", str(cif), "--out", str(out_json),
               "--wavelength", str(WAVELENGTH), "--d-min", str(D_MIN),
               "--max-index", str(MAX_INDEX)]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"ядро вернуло код {result.returncode}: {result.stderr.strip()}")
    return json.loads(out_json.read_text(encoding="utf-8"))


def compare_phase(name: str, core: dict, python: dict, problems: list[str]) -> None:
    """Сравнивает один результат и дополняет список расхождений."""

    def fail(message: str) -> None:
        problems.append(f"{name}: {message}")

    if core["formula"] != python["formula"]:
        fail(f"формула: ядро «{core['formula']}», Python «{python['formula']}»")
    if core["system"] != python["system"]:
        fail(f"система: ядро «{core['system']}», Python «{python['system']}»")
    core_group = core["space_group"].get("number")
    if core_group != python["space_group_number"]:
        fail(f"номер группы: ядро {core_group}, Python {python['space_group_number']}")
    for key in ("a", "b", "c", "alpha", "beta", "gamma"):
        delta = abs(core["cell"][key] - python["cell"][key])
        if delta > TOL_LENGTH:
            fail(f"параметр ячейки {key}: расхождение {delta:.3e}")
    volume_delta = abs(core["cell"]["volume_A3"] - python["volume"])
    if volume_delta > 1e-6:
        fail(f"объём ячейки: расхождение {volume_delta:.3e}")

    core_lines = core["reflections"]
    python_lines = python["lines"]
    if len(core_lines) != len(python_lines):
        fail(f"число линий: ядро {len(core_lines)}, Python {len(python_lines)}")
    else:
        for index, (left, right) in enumerate(zip(core_lines, python_lines)):
            if tuple(left["hkl"]) != canonical_hkl(right.hkl):
                fail(f"линия {index}: индексы ядро {tuple(left['hkl'])}, "
                     f"Python {canonical_hkl(right.hkl)}")
            if abs(left["d_A"] - right.d_A) > TOL_LENGTH:
                fail(f"линия {index}: d {left['d_A']:.9f} против {right.d_A:.9f}")
            if abs(left["two_theta_deg"] - right.two_theta) > TOL_LENGTH:
                fail(f"линия {index}: 2θ {left['two_theta_deg']:.9f} против "
                     f"{right.two_theta:.9f}")
            if abs(left["intensity"] - right.intensity) > TOL_RELATIVE:
                fail(f"линия {index}: интенсивность {left['intensity']:.6f} против "
                     f"{right.intensity:.6f}")
            if int(left["multiplicity"]) != int(right.multiplicity):
                fail(f"линия {index}: кратность {left['multiplicity']} против "
                     f"{right.multiplicity}")

    core_rir = core["rir"].get("value")
    if core_rir is None:
        fail("ядро не вернуло коэффициент рассеяния")
    else:
        delta = abs(core_rir - python["rir_iic"]) / max(abs(python["rir_iic"]), 1e-12)
        if delta > TOL_RELATIVE:
            fail(f"I/Ic: ядро {core_rir:.6f}, Python {python['rir_iic']:.6f} "
                 f"(относительное расхождение {delta:.3e})")


def python_reference(cif: Path) -> dict:
    """Эталонный расчёт на Python."""
    structure = structure_from_cif(read_cif(cif), source=str(cif))
    lines = powder_lines(structure, wavelength=WAVELENGTH, d_min=D_MIN,
                          max_index=MAX_INDEX)
    scattering = scattering_from_structure(structure, wavelength=WAVELENGTH,
                                           d_min=D_MIN, max_index=MAX_INDEX)
    reference = corundum_reference(wavelength=WAVELENGTH, d_min=D_MIN,
                                   max_index=MAX_INDEX)
    rir = 100.0 * scattering.scattering / reference.scattering
    return {
        "formula": structure.formula,
        "system": structure.crystal_system,
        "space_group_number": structure.space_group_number,
        "cell": structure.cell,
        "volume": cell_volume_A3(structure),
        "lines": lines,
        "rir_iic": rir,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default="core/build/xrd-core",
                        help="путь к исполняемому файлу ядра")
    parser.add_argument("--data", default="tests/data",
                        help="каталог с файлами CIF")
    options = parser.parse_args()

    binary = Path(options.binary)
    if not binary.exists():
        print(f"не найден исполняемый файл ядра: {binary}", file=sys.stderr)
        return 2
    data = Path(options.data)
    files = sorted(data.glob("*.cif"))
    if not files:
        print(f"в каталоге {data} нет файлов CIF", file=sys.stderr)
        return 2

    problems: list[str] = []
    with tempfile.TemporaryDirectory() as temporary:
        for cif in files:
            out_json = Path(temporary) / (cif.stem + ".json")
            core = run_core(binary, cif, out_json)
            python = python_reference(cif)
            before = len(problems)
            compare_phase(cif.name, core, python, problems)
            status = "ОК" if len(problems) == before else "РАСХОЖДЕНИЕ"
            print(f"{cif.name}: {status} "
                  f"(линий: {len(core['reflections'])}, "
                  f"I/Ic: {core['rir'].get('value') if core['rir'].get('value') is not None else '—'})")
    if problems:
        print("\nРасхождения:")
        for problem in problems:
            print("  • " + problem)
        print(f"\n{len(problems)} расхождений")
        return 1
    print(f"\nРасхождений нет: {len(files)} файлов CIF совпали с эталоном Python")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
