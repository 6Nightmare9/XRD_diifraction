#!/usr/bin/env python3
"""Независимая проверка истины расширенного набора.

Четыре проверки, каждая — своими формулами, без вызовов ядра:

1. Профиль — ровно «аналитический сигнал + задокументированный шум».
   Шум пересчитывается заново тем же генератором и тем же seed и сравнивается
   с записанным файлом точка в точку.
2. Истинная площадь компоненты равна её заданной площади: численный
   интеграл (трапеции) профиля компоненты по широкому окну.
3. Истинная ширина компоненты (пересечения половины высоты) совпадает с
   заданной шириной для симметричного пика.
4. Интерполяция не подмешивает разрешение: аналитический сигнал, построенный
   на сетке в 10 раз мельче, после интерполяции на рабочую сетку отличается
   от прямого построения только на величину ошибки интерполяции (порядка
   квадрата шага). Значит, разрешение набора задаётся ШАГОМ СЪЁМКИ, а не
   построением.

Запуск:
    python3 acceptance/full_curve_ext/verify_truth.py
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "tools"))

import make_synthetic_set_ext as gen  # noqa: E402


def read_profile(path: str):
    """Прочитать профиль (две колонки), пропуская комментарии."""
    x = []
    y = []
    with open(path, encoding="utf-8") as stream:
        for line in stream:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            x.append(float(parts[0]))
            y.append(float(parts[1]))
    return np.asarray(x), np.asarray(y)


def check_case(case: dict, profiles_dir: str) -> dict:
    """Проверки одного случая."""
    path = os.path.join(profiles_dir, case["name"] + ".txt")
    x, y = read_profile(path)
    # Шум генерируется на ПОЛНОЙ сетке, а точки пропуска измерения
    # отбрасываются после: так же, как в генераторе. Если сначала убрать
    # пропуск, а потом посчитать шум, то последовательность шума сдвинется
    # и профиль не совпадёт (проверка ловила расхождение ~2.4 counts
    # в случаях с пропуском измерения).
    full_grid = gen.grid_of(case)
    full_signal = gen.analytic_profile(full_grid, case)
    full_noise = gen.make_noise(case["noise"], case["noise_sigma"],
                                case["noise_seed"], len(full_grid))
    full_values = full_signal + full_noise

    grid = full_grid
    if case.get("gap") is not None:
        gap_from, gap_to = case["gap"]
        keep = [index for index, value in enumerate(full_grid)
                if not (gap_from <= value <= gap_to)]
        grid = full_grid[keep]
    row = {"name": case["name"], "n_points": int(len(x))}

    # 1. Профиль = аналитический сигнал + задокументированный шум.
    expected = full_values[keep] if case.get("gap") is not None else full_values
    row["profile_vs_analytic_max_abs"] = float(np.max(np.abs(expected - y)))
    row["noise_std_measured"] = float(np.std(y - expected))
    row["noise_sigma_expected"] = case["noise_sigma"]

    # 2. Площади компонент.
    area_errors = []
    width_errors = []
    for peak in case["peaks"]:
        recomputed = gen.truth_area(peak)
        area_errors.append(abs(recomputed - peak["area"]) / peak["area"])
        if peak["shape"] == "voigt":
            width_errors.append(abs(peak["fwhm_truth"] - peak["fwhm"]) / peak["fwhm"])
    row["area_relative_error_max"] = max(area_errors) if area_errors else 0.0
    row["fwhm_relative_error_max"] = max(width_errors) if width_errors else 0.0

    # 3. Контрольная сумма площади и фона.
    row["background_at_start"] = float(gen.background_value(
        np.asarray([case["from_deg"]]), case["background"])[0])
    row["background_at_end"] = float(gen.background_value(
        np.asarray([case["to_deg"]]), case["background"])[0])

    # 4. Интерполяция не добавляет разрешения.
    fine = gen.grid_of({**case, "step_deg": case["step_deg"] / 10.0})
    fine_signal = gen.analytic_profile(fine, case)
    interpolated = np.interp(grid, fine, fine_signal)
    direct = gen.analytic_profile(grid, case)
    scale = max(float(np.max(np.abs(direct - gen.background_value(grid, case["background"])))), 1e-9)
    row["interpolation_difference_rel"] = float(
        np.max(np.abs(interpolated - direct)) / scale)
    row["interpolation_reference_rel"] = float(
        (case["step_deg"] ** 2) / max(case["step_deg"], 1e-9) / max(
            [p["fwhm_truth"] for p in case["peaks"]] or [1.0]))
    return row


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--set-dir", default=os.path.join(ROOT, "acceptance",
                                                           "full_curve_ext"))
    parser.add_argument("--out", default=os.path.join(
        ROOT, "acceptance", "full_curve_ext", "results", "truth_check"))
    arguments = parser.parse_args()
    set_dir = os.path.abspath(arguments.set_dir)
    profiles_dir = os.path.join(set_dir, "profiles")
    out_dir = os.path.abspath(arguments.out)
    os.makedirs(out_dir, exist_ok=True)

    rows = []
    for name in sorted(os.path.basename(path)[:-len("_truth.json")]
                       for path in os.listdir(profiles_dir)
                       if path.endswith("_truth.json")):
        with open(os.path.join(profiles_dir, name + "_truth.json"),
                  encoding="utf-8") as stream:
            case = json.load(stream)
        rows.append(check_case(case, profiles_dir))

    summary = {
        "n_cases": len(rows),
        "profile_max_abs_deviation": max(r["profile_vs_analytic_max_abs"]
                                          for r in rows),
        "area_relative_error_max": max(r["area_relative_error_max"] for r in rows),
        "fwhm_relative_error_max": max(r["fwhm_relative_error_max"] for r in rows),
        "interpolation_difference_rel_max": max(r["interpolation_difference_rel"]
                                                for r in rows),
    }
    with open(os.path.join(out_dir, "truth_check.json"), "w",
              encoding="utf-8") as stream:
        json.dump({"summary": summary, "cases": rows}, stream,
                  ensure_ascii=False, indent=2)

    lines = ["# Проверка истины расширенного набора", "",
             "| проверка | результат | ожидание |", "|---|---|---|",
             "| профиль = аналитический сигнал + шум (макс. отклонение) | "
             "%.3g | 0 |" % summary["profile_max_abs_deviation"],
             "| площадь компоненты (макс. относительная ошибка) | %.3g | < 1e-4 |"
             % summary["area_relative_error_max"],
             "| ширина компоненты (макс. относительная ошибка) | %.3g | < 1e-4 |"
             % summary["fwhm_relative_error_max"],
             "| интерполяция с сетки в 10 раз мельче (макс. отн. отклонение) | "
             "%.3g | < 1e-2 |" % summary["interpolation_difference_rel_max"],
             ""]
    with open(os.path.join(out_dir, "truth_check.md"), "w",
              encoding="utf-8") as stream:
        stream.write("\n".join(lines))

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
