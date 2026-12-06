#!/usr/bin/env python3
"""Синтетический набор профилей для проверки обработки по ВСЕЙ кривой.

Скрипт строит набор профилей с ИЗВЕСТНЫМИ параметрами (фон, шум, шаг сетки,
изолированные и перекрывающиеся пики, профиль без пиков, профиль с разрывом
измерения), прогоняет по каждому команду «xrd-core curve» и сравнивает
найденные компоненты с истиной.

Считаются:
  * смещения центров пиков, ° 2θ;
  * ошибки FWHM, ° 2θ;
  * ошибки интегральных площадей (относительные);
  * пропущенные пики (истина без найденного компонента);
  * ложные обнаружения (компонент без пары в истине).

Запуск:
    python3 acceptance/full_curve/make_synthetic_set.py --binary build/core/xrd-core
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_DIR = os.path.join(ROOT, "acceptance", "full_curve")


def pseudo_voigt(x: float, center: float, fwhm: float, mixing: float = 0.5) -> float:
    """Псевдо-Войг с нормировкой на единичную площадь (как в ядре)."""
    width = max(fwhm, 1e-9)
    eta = min(max(mixing, 0.0), 1.0)
    sigma = width / 2.3548200450309493
    gauss = math.exp(-0.5 * (x - center) / sigma * ((x - center) / sigma)) / (
        sigma * math.sqrt(2.0 * math.pi)
    )
    half = 0.5 * width
    lorentz = half / (math.pi * ((x - center) ** 2 + half * half))
    return (1.0 - eta) * gauss + eta * lorentz


def profile_value(x: float, case: dict) -> float:
    """Значение синтетического профиля в точке x."""
    value = case["background"]["level"] + case["background"]["slope"] * x
    for peak in case["peaks"]:
        value += peak["area"] * pseudo_voigt(x, peak["two_theta"], peak["fwhm"])
    return value


def write_profile(path: str, case: dict) -> None:
    """Записывает профиль в текстовом формате (2θ, интенсивность)."""
    from_deg = case["from_deg"]
    to_deg = case["to_deg"]
    step = case["step_deg"]
    count = int(round((to_deg - from_deg) / step)) + 1
    rows = []
    seed = case["noise_seed"]
    for index in range(count):
        x = from_deg + step * index
        y = profile_value(x, case)
        if case["noise"] > 0.0:
            # Детерминированный шум: последовательность от фиксированного
            # значения, чтобы набор повторялся от прогона к прогону.
            seed = (seed * 6364136223846793005 + 1442695040888963407) % (2 ** 64)
            unit = ((seed >> 11) & ((1 << 53) - 1)) / float(1 << 53)
            y += case["noise"] * (unit - 0.5)
        if case.get("gap") is not None:
            gap_from, gap_to = case["gap"]
            if gap_from <= x <= gap_to:
                continue  # пропуск измерения
        rows.append(f"{x:.6f} {y:.6f}")
    with open(path, "w", encoding="utf-8") as stream:
        stream.write("# synthetic full-curve case: " + case["name"] + "\n")
        stream.write("\n".join(rows) + "\n")


def match_components(components: list, truth: list, tolerance: float = 0.15):
    """Сопоставляет найденные компоненты с истиной по ближайшему центру."""
    pairs = []
    used = set()
    for peak in truth:
        best = None
        best_distance = None
        for position, component in enumerate(components):
            if position in used:
                continue
            distance = abs(component["two_theta_deg"] - peak["two_theta"])
            if best_distance is None or distance < best_distance:
                best = position
                best_distance = distance
        if best is not None and best_distance is not None and best_distance <= tolerance:
            used.add(best)
            pairs.append((peak, components[best]))
    matched_truth = {id(pair[0]) for pair in pairs}
    missed = [peak for peak in truth if id(peak) not in matched_truth]
    false_detections = [
        component for position, component in enumerate(components) if position not in used
    ]
    return pairs, missed, false_detections


def evaluate(binary: str, case: dict, profile_path: str) -> dict:
    """Прогоняет команду curve по профилю и сравнивает результат с истиной."""
    output_path = os.path.join(OUT_DIR, "summaries", case["name"] + ".json")
    csv_path = os.path.join(OUT_DIR, "profiles", case["name"] + "_arrays.csv")
    command = [
        binary, "curve",
        "--input", profile_path,
        "--mode", "empirical",
        "--no-smooth",
        "--local-window-deg", "1.0",
        "--worst-intervals", "5",
        "--out", output_path,
        "--csv", csv_path,
    ]
    completed = subprocess.run(command, capture_output=True, text=True)
    if completed.returncode != 0:
        raise SystemExit(
            f"ошибка прогона для {case['name']}: {completed.stderr.strip()}"
        )
    with open(output_path, encoding="utf-8") as stream:
        report = json.load(stream)
    components = report.get("components", [])
    pairs, missed, false_detections = match_components(components, case["peaks"])
    shifts = []
    fwhm_errors = []
    area_errors = []
    for peak, component in pairs:
        shifts.append(component["two_theta_deg"] - peak["two_theta"])
        fwhm_errors.append(component["fwhm_deg"] - peak["fwhm"])
        area_errors.append(
            (component["area"] - peak["area"]) / peak["area"] if peak["area"] else 0.0
        )
    quality = report.get("quality_raw", {})
    return {
        "name": case["name"],
        "n_points": report.get("n_points"),
        "n_components": len(components),
        "n_truth": len(case["peaks"]),
        "n_matched": len(pairs),
        "n_missed": len(missed),
        "n_false": len(false_detections),
        "missed_peaks": [peak["two_theta"] for peak in missed],
        "false_detections": [
            component["two_theta_deg"] for component in false_detections
        ],
        "center_shift_max_deg": max((abs(value) for value in shifts), default=0.0),
        "center_shift_mean_deg": (sum(shifts) / len(shifts) if shifts else 0.0),
        "fwhm_error_max_deg": max((abs(value) for value in fwhm_errors), default=0.0),
        "area_error_max_rel": max((abs(value) for value in area_errors), default=0.0),
        "Rp": quality.get("Rp"),
        "RMSE": quality.get("RMSE"),
        "mean_bias": quality.get("mean_bias"),
        "n_quality_points": quality.get("n_points"),
        "weights_scheme": quality.get("weights_scheme"),
        "chi2_reason": quality.get("chi2_reason"),
        "report": os.path.relpath(output_path, ROOT),
        "arrays_csv": os.path.relpath(csv_path, ROOT),
    }


def build_cases() -> list:
    """Набор синтетических профилей с известными параметрами."""
    return [
        {
            "name": "flat_background_isolated",
            "description": "постоянный фон, изолированные пики, шума нет",
            "from_deg": 10.0, "to_deg": 60.0, "step_deg": 0.01,
            "background": {"level": 40.0, "slope": 0.0},
            "noise": 0.0, "noise_seed": 1,
            "peaks": [
                {"two_theta": 20.0, "area": 300.0, "fwhm": 0.18},
                {"two_theta": 32.5, "area": 180.0, "fwhm": 0.22},
                {"two_theta": 45.0, "area": 90.0, "fwhm": 0.25},
            ],
        },
        {
            "name": "sloped_background_noisy",
            "description": "наклонный фон, шум 1.5 counts, шаг 0.02°",
            "from_deg": 10.0, "to_deg": 70.0, "step_deg": 0.02,
            "background": {"level": 20.0, "slope": 0.5},
            "noise": 1.5, "noise_seed": 7,
            "peaks": [
                {"two_theta": 22.0, "area": 260.0, "fwhm": 0.20},
                {"two_theta": 41.0, "area": 140.0, "fwhm": 0.16},
            ],
        },
        {
            "name": "weak_peak_low_snr",
            "description": "слабый пик на уровне шума, шаг 0.01°",
            "from_deg": 10.0, "to_deg": 50.0, "step_deg": 0.01,
            "background": {"level": 100.0, "slope": 0.0},
            "noise": 4.0, "noise_seed": 11,
            "peaks": [
                {"two_theta": 30.0, "area": 60.0, "fwhm": 0.20},
            ],
        },
        {
            "name": "overlapping_pair",
            "description": "перекрывающиеся пики, шаг 0.005°",
            "from_deg": 10.0, "to_deg": 60.0, "step_deg": 0.005,
            "background": {"level": 35.0, "slope": 0.0},
            "noise": 0.0, "noise_seed": 3,
            "peaks": [
                {"two_theta": 30.0, "area": 200.0, "fwhm": 0.25},
                {"two_theta": 30.6, "area": 160.0, "fwhm": 0.25},
            ],
        },
        {
            "name": "without_peaks",
            "description": "профиль без выраженных пиков (только фон и шум)",
            "from_deg": 10.0, "to_deg": 50.0, "step_deg": 0.01,
            "background": {"level": 55.0, "slope": 0.1},
            "noise": 1.0, "noise_seed": 13,
            "peaks": [],
        },
        {
            "name": "measurement_gap",
            "description": "пропуск измерения: сегменты обрабатываются раздельно",
            "from_deg": 10.0, "to_deg": 60.0, "step_deg": 0.01,
            "background": {"level": 30.0, "slope": 0.0},
            "noise": 0.0, "noise_seed": 5,
            "gap": [33.0, 35.0],
            "peaks": [
                {"two_theta": 25.0, "area": 220.0, "fwhm": 0.18},
                {"two_theta": 40.0, "area": 150.0, "fwhm": 0.20},
            ],
        },
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=os.path.join(ROOT, "build", "core", "xrd-core"))
    arguments = parser.parse_args()
    if not os.path.exists(arguments.binary):
        raise SystemExit("не найден исполняемый файл ядра: " + arguments.binary)

    profiles_dir = os.path.join(OUT_DIR, "profiles")
    results_dir = os.path.join(OUT_DIR, "summaries")
    os.makedirs(profiles_dir, exist_ok=True)
    os.makedirs(results_dir, exist_ok=True)

    cases = build_cases()
    summary = []
    for case in cases:
        profile_path = os.path.join(profiles_dir, case["name"] + ".txt")
        write_profile(profile_path, case)
        truth_path = os.path.join(profiles_dir, case["name"] + "_truth.json")
        with open(truth_path, "w", encoding="utf-8") as stream:
            json.dump(case, stream, ensure_ascii=False, indent=2)
        summary.append(evaluate(arguments.binary, case, profile_path))
        # Полный отчёт ядра содержит все массивы; в репозитории остаётся
        # компактная часть (пики, компоненты, качество), а массивы — в CSV.
        compact = os.path.join(OUT_DIR, "summaries", case["name"] + ".json")
        with open(compact, encoding="utf-8") as stream:
            full = json.load(stream)
        keep = {
            "mode": full.get("mode"),
            "n_points": full.get("n_points"),
            "n_selected": full.get("n_selected"),
            "smooth": full.get("smooth"),
            "segments": full.get("segments"),
            "peaks": full.get("peaks"),
            "components": full.get("components"),
            "quality_raw": full.get("quality_raw"),
            "quality_smooth": full.get("quality_smooth"),
            "arrays_csv": os.path.relpath(
                os.path.join(OUT_DIR, "profiles", case["name"] + "_arrays.csv"), ROOT
            ),
        }
        with open(compact, "w", encoding="utf-8") as stream:
            json.dump(keep, stream, ensure_ascii=False, indent=2)

    with open(os.path.join(OUT_DIR, "synthetic_truth.json"), "w", encoding="utf-8") as stream:
        json.dump(cases, stream, ensure_ascii=False, indent=2)
    with open(os.path.join(OUT_DIR, "synthetic_summary.json"), "w", encoding="utf-8") as stream:
        json.dump(summary, stream, ensure_ascii=False, indent=2)

    # Сводная таблица (Markdown и CSV) — по ней сверяются числа отчёта.
    lines = [
        "| профиль | истина | найдено | сопоставлено | пропущено | ложных | "
        "max |Δцентра|, ° | max ошибка FWHM, ° | max ошибка площади, % | Rp | RMSE |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for row in summary:
        lines.append(
            "| {name} | {n_truth} | {n_components} | {n_matched} | {n_missed} | "
            "{n_false} | {center_shift_max_deg:.5f} | {fwhm_error_max_deg:.5f} | "
            "{area_error_max_rel:.2f} | {Rp:.5f} | {RMSE:.5f} |".format(
                **{key: (value if value is not None else float("nan"))
                   for key, value in row.items()}
            )
        )
    with open(os.path.join(OUT_DIR, "synthetic_summary.md"), "w", encoding="utf-8") as stream:
        stream.write("\n".join(lines) + "\n")

    with open(os.path.join(OUT_DIR, "synthetic_summary.csv"), "w", encoding="utf-8") as stream:
        stream.write(
            "name,n_points,n_truth,n_components,n_matched,n_missed,n_false,"
            "center_shift_max_deg,fwhm_error_max_deg,area_error_max_rel,Rp,RMSE,"
            "mean_bias,n_quality_points,weights_scheme\n"
        )
        for row in summary:
            stream.write(
                "{name},{n_points},{n_truth},{n_components},{n_matched},{n_missed},"
                "{n_false},{center_shift_max_deg},{fwhm_error_max_deg},"
                "{area_error_max_rel},{Rp},{RMSE},{mean_bias},{n_quality_points},"
                "{weights_scheme}\n".format(**row)
            )

    print("профилей: " + str(len(summary)))
    for row in summary:
        print(
            "  {name}: истина {n_truth}, найдено {n_components}, пропущено "
            "{n_missed}, ложных {n_false}, max |Δцентра| "
            "{center_shift_max_deg:.5f}°".format(**row)
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
