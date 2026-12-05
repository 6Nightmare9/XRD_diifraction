#!/usr/bin/env python3
"""Поэтапное сравнение эталонного конвейера Python и ядра C++.

Скрипт читает один и тот же файл профиля эталонным читателем Python
(legacy_mdi) и командной строкой ядра C++ и сравнивает результаты по этапам:

  этап 1 — чтение профиля (ось, интенсивности, длина волны, хвост);
  этап 2 — расчёт фона (полином Лежандра с одинаковыми параметрами);
  этап 3 — поиск пиков (положения, высоты, FWHM);
  этап 4 — метрики (Rp, Rwp) по двум профилям.

Сравнение идёт по одинаковым параметрам метода, поэтому расхождения
объясняются только различием реализаций (numpy.linalg.lstsq против
собственного метода Гаусса), а не различием настроек.

Запуск:
    .venv/bin/python tools/compare_core.py --mdi legacy_mdi/examples/SrW_N5_synthetic.mdi
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

import numpy as np  # noqa: E402


# --- Вспомогательные функции -------------------------------------------------


def build_binary(target: Path) -> Path:
    """Собирает исполняемый файл ядра, если его ещё нет."""
    sources = [
        "src/profile.cpp", "src/linalg.cpp", "src/background.cpp", "src/peaks.cpp",
        "src/metrics.cpp", "src/json.cpp", "src/csv.cpp", "src/cli.cpp",
        "src/space_groups.cpp", "src/element_tables.cpp", "src/scattering.cpp",
        "src/crystal.cpp", "src/cif.cpp", "src/reference.cpp",
        "src/absorption.cpp", "src/quantify.cpp",
    ]
    core = REPO / "core"
    missing = [s for s in sources if not (core / s).exists()]
    if missing:
        raise SystemExit(f"Нет исходников ядра: {', '.join(missing)}")
    driver = target.parent / "cli_driver.cpp"
    driver.write_text(
        '#include "xrd/cli.hpp"\n'
        "int main(int argc, char** argv) { return xrd::runCli(argc, argv); }\n",
        encoding="utf-8",
    )
    cmd = [
        "g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Wpedantic",
        f"-I{core / 'include'}",
        *[str(core / s) for s in sources],
        str(driver),
        "-o", str(target),
    ]
    subprocess.run(cmd, check=True)
    return target


def run_cli(binary: Path, args: list[str]) -> dict:
    """Запускает команду ядра и возвращает разобранный JSON."""
    proc = subprocess.run([str(binary), *args], capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"Ядро вернуло код {proc.returncode}: {proc.stderr.strip()}")
    return json.loads(proc.stdout)


def max_abs_diff(a: np.ndarray, b: np.ndarray) -> float:
    if a.size == 0 and b.size == 0:
        return 0.0
    if a.size != b.size:
        return float("inf")
    return float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))))


def rel_diff(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    if a.size != b.size or a.size == 0:
        return float("inf")
    scale = float(np.max(np.abs(a)))
    if scale <= 0:
        return 0.0
    return float(np.max(np.abs(a - b))) / scale


def fmt(value: float) -> str:
    if value != value:  # nan
        return "nan"
    if value == float("inf"):
        return "inf"
    if value == 0:
        return "0"
    return f"{value:.3e}"


# --- Этапы сравнения ---------------------------------------------------------


def stage_profile(binary: Path, mdi: Path) -> dict:
    """Этап 1: чтение профиля."""
    from legacy_mdi.mdi_reference import read_mdi

    ref = read_mdi(str(mdi))
    cpp = run_cli(binary, ["profile", "--input", str(mdi)])
    ref_x = np.asarray(ref.two_theta_deg, float)
    ref_y = np.asarray(ref.intensity, float)
    cpp_x = np.asarray(cpp["two_theta_deg"], float)
    cpp_y = np.asarray(cpp["intensity"], float)
    ref_wl = ref.wavelength_A
    cpp_wl = (cpp["wavelength"]["components"][0]["wavelength_A"]
              if cpp["wavelength"]["components"] else None)
    return {
        "stage": "чтение профиля",
        "n_points": [len(ref_x), len(cpp_x)],
        "axis_max_diff": max_abs_diff(ref_x, cpp_x),
        "intensity_max_diff": max_abs_diff(ref_y, cpp_y),
        "wavelength": [ref_wl, cpp_wl],
        "tail": [list(ref.tail), cpp["tail"]["raw"]],
        "ok": (len(ref_x) == len(cpp_x)
               and max_abs_diff(ref_x, cpp_x) < 1e-9
               and max_abs_diff(ref_y, cpp_y) < 1e-6
               and ref_wl == cpp_wl),
    }


def stage_background(binary: Path, x: np.ndarray, y: np.ndarray,
                     degree: int, iterations: int, exclude_sigma: float) -> dict:
    """Этап 2: расчёт фона полиномом Лежандра."""
    from xrdtoolkit.background import polynomial_background

    ref = polynomial_background(
        x, y, degree=degree, iterations=iterations, exclude_sigma=exclude_sigma
    )
    cpp = run_cli(binary, [
        "background", "--input", str(MDI_PATH), "--method", "polynomial",
        "--degree", str(degree), "--iterations", str(iterations),
        "--exclude-sigma", str(exclude_sigma),
    ])
    cpp_bg = np.asarray(cpp["background_intensity"], float)
    return {
        "stage": "фон (полином Лежандра)",
        "params": {"degree": degree, "iterations": iterations,
                   "exclude_sigma": exclude_sigma},
        "max_abs_diff": max_abs_diff(ref, cpp_bg),
        "rel_diff": rel_diff(ref, cpp_bg),
        "ok": rel_diff(ref, cpp_bg) < 1e-3,
    }


def stage_peaks(binary: Path, x: np.ndarray, y: np.ndarray, bg: np.ndarray,
                cfg: dict, wavelength: float) -> dict:
    """Этап 3: поиск пиков."""
    from xrdtoolkit.signal import detect_peaks, savgol_smooth

    detection = savgol_smooth(
        y, window_points=int(cfg.get("smoothing_window_points", 11)),
        polyorder=int(cfg.get("smoothing_polyorder", 3)),
    )
    ref = detect_peaks(x, detection, y, bg, cfg, wavelength_A=wavelength)
    cpp = run_cli(binary, [
        "peaks", "--input", str(MDI_PATH),
        "--background-method", "polynomial",
        "--background-degree", str(int(cfg.get("background_degree", 8))),
        "--threshold-mode", str(cfg.get("threshold_mode", "fraction")),
        "--min-height", str(float(cfg.get("min_height_fraction", 0.02))),
        "--min-prominence", str(float(cfg.get("min_prominence_fraction", 0.02))),
        "--min-distance", str(float(cfg.get("min_distance_deg", 0.3))),
        "--smooth-window", str(int(cfg.get("smoothing_window_points", 11))),
        "--smooth-poly", str(int(cfg.get("smoothing_polyorder", 3))),
    ])
    cpp_peaks = cpp["peaks"]
    ref_x = np.asarray([p["two_theta_deg"] for p in ref], float)
    cpp_x = np.asarray([p["two_theta_deg"] for p in cpp_peaks], float)
    matched = min(len(ref_x), len(cpp_x))
    shift = float("nan")
    if matched:
        shift = float(np.max(np.abs(ref_x[:matched] - cpp_x[:matched])))
    ref_h = np.asarray([p["intensity"] for p in ref], float)
    cpp_h = np.asarray([p["intensity"] for p in cpp_peaks], float)
    height_diff = max_abs_diff(ref_h[:matched], cpp_h[:matched]) if matched else 0.0
    ref_f = np.asarray([p["fwhm_deg"] for p in ref], float)
    cpp_f = np.asarray([p["fwhm_deg"] for p in cpp_peaks], float)
    fwhm_diff = max_abs_diff(ref_f[:matched], cpp_f[:matched]) if matched else 0.0
    ref_d = np.asarray([p["d_A"] or 0.0 for p in ref], float)
    cpp_d = np.asarray([p["d_A"] or 0.0 for p in cpp_peaks], float)
    d_diff = max_abs_diff(ref_d[:matched], cpp_d[:matched]) if matched else 0.0
    return {
        "stage": "поиск пиков",
        "n_peaks": [len(ref), len(cpp_peaks)],
        "max_position_shift_deg": shift,
        "max_height_diff": height_diff,
        "max_fwhm_diff_deg": fwhm_diff,
        "max_d_diff_A": d_diff,
        "ok": (len(ref) == len(cpp_peaks)
               and (matched == 0 or (shift <= 0.021 and height_diff <= 1.0
                                    and fwhm_diff <= 1e-6 and d_diff <= 1e-6))),
    }


def stage_metrics(binary: Path, x: np.ndarray, observed: np.ndarray,
                  calculated: np.ndarray) -> dict:
    """Этап 4: метрики по двум профилям."""
    cpp = run_cli(binary, [
        "metrics", "--observed", str(MDI_PATH), "--calculated", str(MDI_PATH),
    ])
    weights = np.ones_like(observed)
    denom = float(np.sum(np.abs(observed)))
    rp = float(np.sum(np.abs(observed - calculated)) / denom) if denom else float("nan")
    ssq = float(np.sum(weights * (observed - calculated) ** 2))
    denom_w = float(np.sum(weights * observed ** 2))
    rwp = float(np.sqrt(ssq / denom_w)) if denom_w else float("nan")
    return {
        "stage": "метрики (Rp, Rwp)",
        "Rp": [rp, cpp["metrics"]["Rp"]],
        "Rwp": [rwp, cpp["metrics"]["Rwp"]],
        "ok": (abs(rp - cpp["metrics"]["Rp"]) < 1e-9
               and abs(rwp - cpp["metrics"]["Rwp"]) < 1e-9),
    }


# --- Точка входа -------------------------------------------------------------


MDI_PATH = Path("")


def main() -> int:
    global MDI_PATH
    parser = argparse.ArgumentParser(
        description="Поэтапное сравнение Python-конвейера и ядра C++",
    )
    parser.add_argument(
        "--mdi", default=str(REPO / "legacy_mdi/examples/SrW_N5_synthetic.mdi"),
        help="файл профиля .mdi для сравнения",
    )
    parser.add_argument("--binary", default="", help="путь к исполняемому файлу ядра")
    parser.add_argument("--out", default="", help="файл для JSON-отчёта")
    parser.add_argument("--degree", type=int, default=8, help="степень полинома фона")
    parser.add_argument("--iterations", type=int, default=12,
                        help="итерации исключения пиков")
    parser.add_argument("--exclude-sigma", type=float, default=1.5,
                        help="порог отбрасывания точек, в σ")
    args = parser.parse_args()

    MDI_PATH = Path(args.mdi).resolve()
    if not MDI_PATH.exists():
        raise SystemExit(f"Файл профиля не найден: {MDI_PATH}")

    if args.binary:
        binary = Path(args.binary).resolve()
    else:
        binary = Path(os.environ.get("TMPDIR", "/tmp")) / "xrd-core-compare"
        build_binary(binary)

    from legacy_mdi.mdi_reference import read_mdi

    ref = read_mdi(str(MDI_PATH))
    x = np.asarray(ref.two_theta_deg, float)
    y = np.asarray(ref.intensity, float)
    wavelength = ref.wavelength_A if ref.wavelength_A else 1.5406

    results = []
    results.append(stage_profile(binary, MDI_PATH))
    results.append(stage_background(binary, x, y, args.degree, args.iterations,
                                    args.exclude_sigma))

    bg = np.asarray(
        run_cli(binary, [
            "background", "--input", str(MDI_PATH), "--method", "polynomial",
            "--degree", str(args.degree), "--iterations", str(args.iterations),
            "--exclude-sigma", str(args.exclude_sigma),
        ])["background_intensity"], float,
    )
    cfg = {
        "threshold_mode": "fraction",
        "min_height_fraction": 0.02,
        "min_prominence_fraction": 0.02,
        "min_distance_deg": 0.3,
        "smoothing_window_points": 11,
        "smoothing_polyorder": 3,
        "background_degree": args.degree,
    }
    results.append(stage_peaks(binary, x, y, bg, cfg, wavelength))
    results.append(stage_metrics(binary, x, y, y))

    print(f"Сравнение Python ↔ C++ по файлу {MDI_PATH.name}")
    print("=" * 72)
    all_ok = True
    for item in results:
        mark = "OK  " if item["ok"] else "РАСХ"
        all_ok = all_ok and bool(item["ok"])
        print(f"[{mark}] {item['stage']}")
        for key, value in item.items():
            if key in ("stage", "ok"):
                continue
            if isinstance(value, float):
                value = fmt(value)
            print(f"        {key}: {value}")
    print("=" * 72)
    print("Итог: " + ("все этапы совпали в пределах допуска" if all_ok
                      else "есть расхождения — см. строки «РАСХ»"))

    if args.out:
        Path(args.out).write_text(
            json.dumps({"file": str(MDI_PATH), "results": results, "ok": all_ok},
                       ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
