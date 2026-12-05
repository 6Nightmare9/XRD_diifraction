#!/usr/bin/env python3
"""Замер вычислений: ядро C++ против Python-эталонного конвейера.

Сравниваются только вычисления (без сериализации JSON и без запуска
процессов), поэтому числа сопоставимы. Ядро собирается на лету.

Замер идёт по контрольному образцу: файл .mdi синтетического образца
SrW N5 (4501 точка, 5–95° 2θ). Печатается время каждого этапа и пропускная
способность (тысяч точек в секунду) — по ней проверяется требование
«не менее 60 тыс. точек в секунду».

    .venv/bin/python tools/bench_core.py
"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

MDI = REPO / "legacy_mdi/examples/SrW_N5_synthetic.mdi"
ROUNDS = 5


def build_benchmark(target: Path) -> Path:
    sources = [
        REPO / "core/tools/bench_core.cpp",
        REPO / "core/src/profile.cpp",
        REPO / "core/src/background.cpp",
        REPO / "core/src/peaks.cpp",
        REPO / "core/src/linalg.cpp",
        REPO / "core/src/crystal.cpp",
        REPO / "core/src/engine.cpp",
    ]
    cmd = ["g++", "-std=c++17", "-O2", f"-I{REPO / 'core/include'}",
           *[str(s) for s in sources], "-o", str(target)]
    subprocess.run(cmd, check=True)
    return target


def python_profile() -> None:
    from legacy_mdi.mdi_reference import read_mdi
    read_mdi(str(MDI))


def python_background() -> None:
    import numpy as np
    from legacy_mdi.mdi_reference import read_mdi
    from xrdtoolkit.background import polynomial_background
    r = read_mdi(str(MDI))
    polynomial_background(np.asarray(r.two_theta_deg), np.asarray(r.intensity),
                          degree=8, iterations=12, exclude_sigma=1.5)


def python_peaks() -> None:
    import numpy as np
    from legacy_mdi.mdi_reference import read_mdi
    from xrdtoolkit.background import polynomial_background
    from xrdtoolkit.signal import detect_peaks, savgol_smooth
    r = read_mdi(str(MDI))
    x = np.asarray(r.two_theta_deg)
    y = np.asarray(r.intensity)
    bg = polynomial_background(x, y, degree=8, iterations=12, exclude_sigma=1.5)
    det = savgol_smooth(y, 11, 3)
    detect_peaks(x, det, y, bg, {
        "threshold_mode": "fraction", "min_height_fraction": 0.02,
        "min_prominence_fraction": 0.02, "min_distance_deg": 0.3,
    }, wavelength_A=r.wavelength_A)


def python_refine() -> None:
    """Полнопрофильное уточнение эталона: та же модельная фаза, что и в C++."""
    import numpy as np
    from legacy_mdi.mdi_reference import read_mdi
    from xrdtoolkit.background import polynomial_background
    from xrdtoolkit.refine import refine_pattern
    r = read_mdi(str(MDI))
    x = np.asarray(r.two_theta_deg)
    y = np.asarray(r.intensity)
    bg = polynomial_background(x, y, degree=8, iterations=12, exclude_sigma=1.5)
    hkl = [[1, 1, 1], [2, 0, 0], [2, 2, 0], [3, 1, 1], [2, 2, 2],
           [4, 0, 0], [3, 3, 1], [4, 2, 0], [4, 2, 2], [5, 1, 1]]
    phase = {
        "phase_id": "BENCH-NACL", "name": "bench", "crystal_system": "cubic",
        "cell": {"a": 5.64},
        "cell_refine": {"a": {"refine": True, "min": 5.358, "max": 5.922}},
        "hkl": hkl,
        "reference_intensities": [100.0, 55.0, 32.0, 16.0, 8.0, 6.0, 4.0, 3.0, 2.0, 1.5],
    }
    cfg = {
        "wavelength_A": 1.54184,
        "refine": {
            "method": "le_bail",
            "profile": {"model": "pseudo_voigt", "mixing": 0.5},
            "width": {"model": "constant_fwhm", "fwhm_deg": 0.15},
            "background": {"mode": "model"},
            "zero_shift": {"value": 0.0, "refine": False},
            "le_bail_inner_iterations": 8,
            "max_iterations": 200,
        },
    }
    refine_pattern(x, y, [phase], cfg, sigma=None, background=bg)


def time_python(fn, rounds: int = ROUNDS) -> float:
    best = float("inf")
    for _ in range(rounds):
        start = time.perf_counter()
        fn()
        best = min(best, time.perf_counter() - start)
    return best


def main() -> int:
    with tempfile.TemporaryDirectory() as tmp:
        binary = build_benchmark(Path(tmp) / "bench_core")
        out = subprocess.run([str(binary), str(MDI)], capture_output=True, text=True,
                             check=True)
        cpp = json.loads(out.stdout.strip().splitlines()[-1])

    python_ms = {
        "профиль": time_python(python_profile) * 1000.0,
        "фон": time_python(python_background) * 1000.0,
        "пики": time_python(python_peaks) * 1000.0,
        "уточнение": time_python(python_refine, rounds=1) * 1000.0,
    }
    cpp_ms = {
        "профиль": cpp["profile_ms"],
        "фон": cpp["background_ms"],
        "пики": cpp["peaks_ms"],
        "уточнение": cpp["refine_ms"],
    }
    points = int(cpp["points"])
    print(f"Файл: {MDI.name}, точек: {points}, повторов ядра: 3")
    print(f"чтение файла (I/O): {cpp['io_ms']:.1f} мс, разбор: {cpp['parse_ms']:.1f} мс")
    print()
    print("этап             C++        Python    ускорение   C++, тыс. точек/с")
    for stage in ("профиль", "фон", "пики", "уточнение"):
        c = cpp_ms[stage]
        p = python_ms[stage]
        kpts = points / c * 1000.0 / 1000.0 if c > 0 else 0.0
        print(f"{stage:<16}{c:>8.1f} мс{p:>10.1f} мс{p / c:>10.1f} х{kpts:>14.1f}")
    total = sum(cpp_ms.values())
    kpts_total = points / total * 1000.0 / 1000.0 if total > 0 else 0.0
    print("-" * 66)
    print(f"{'всего (C++)':<16}{total:>8.1f} мс{'':>21}{kpts_total:>14.1f}")
    print(f"требование 60 тыс. точек/с на всём конвейере: "
          f"{'выполнено' if kpts_total >= 60.0 else 'НЕ ВЫПОЛНЕНО'}")
    print(f"требование 60 тыс. точек/с по вычислениям без чтения файла: "
          f"{'выполнено' if kpts_total * total / (total - cpp['io_ms']) >= 60.0 else 'НЕ ВЫПОЛНЕНО'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
