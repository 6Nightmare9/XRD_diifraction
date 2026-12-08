#!/usr/bin/env python3
"""Сравнение полного остатка ΔI_raw до и после изменения обработки (SrW N5).

Сравнение идёт по ОДНОЙ И ТОЙ ЖЕ маске и ОДНОМУ И ТОМУ ЖЕ диапазону 2θ,
поэтому разница остатка относится к обработке, а не к набору точек.

Варианты:
  * «до»   — уточнение фазовой модели (прежний путь обработки);
  * «после, фазовая модель» — тот же расчёт, но через общий порядок
    «фон → I_corr → I_smooth → пики → I_fit»;
  * «после, эмпирическое разложение» — полная кривая без фаз: I_fit —
    сумма совместно уточнённых компонент по всему диапазону.

Для каждого варианта сохраняются машиночитаемые массивы (I_raw, B, I_corr,
I_smooth, I_fit, ΔI_smooth, ΔI_raw) и сводка качества по всему диапазону;
дополнительно считается покомпонентное сравнение локального RMSE.

Запуск:
    python3 acceptance/full_curve/compare_srw.py --binary build/core/xrd-core
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_DIR = os.path.join(ROOT, "acceptance", "full_curve", "srw")
MEASUREMENT = os.path.join(
    ROOT, "data", "measurements",
    "SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi",
)
PHASES = os.path.join(ROOT, "acceptance", "srw_n5_final", "phases.json")


def run(command: list) -> dict:
    """Запускает команду ядра и читает её JSON-отчёт."""
    completed = subprocess.run(command, capture_output=True, text=True)
    if completed.returncode != 0:
        raise SystemExit(
            "ошибка прогона: " + " ".join(command) + "\n" + completed.stderr.strip()
        )
    with open(command[command.index("--out") + 1], encoding="utf-8") as stream:
        return json.load(stream)


def local_rmse(x: list, residual: list, window_deg: float = 1.0) -> list:
    """Локальный RMSE в скользящем окне (как в ядре: перекрытие в пол-окна)."""
    pairs = [
        (angle, value)
        for angle, value in zip(x, residual)
        if value is not None and math.isfinite(value)
    ]
    if not pairs:
        return []
    first = pairs[0][0]
    last = pairs[-1][0]
    step = 0.5 * window_deg
    windows = []
    start = first
    while start < last:
        stop = start + window_deg
        values = [value for angle, value in pairs if start <= angle <= stop]
        if values:
            rmse = math.sqrt(sum(value * value for value in values) / len(values))
            windows.append(
                {
                    "from_deg": start,
                    "to_deg": min(stop, last),
                    "n_points": len(values),
                    "rmse": rmse,
                }
            )
        start += step
    return windows


def arrays_from_curve(report: dict) -> dict:
    """Машиночитаемые массивы из отчёта команды curve."""
    return {
        "two_theta_deg": report.get("two_theta_deg"),
        "raw": report.get("raw"),
        "background": report.get("background"),
        "corrected": report.get("corrected"),
        "smoothed": report.get("smoothed"),
        "fit": report.get("fit"),
        "residual_smooth": report.get("residual_smooth"),
        "residual_raw": report.get("residual_raw"),
        "mask": report.get("mask"),
    }


def arrays_from_refine(report: dict) -> dict:
    """Машиночитаемые массивы из отчёта команды refine."""
    block = report.get("profile", {})
    return {
        "two_theta_deg": block.get("two_theta_deg"),
        "raw": block.get("raw"),
        "background": block.get("background"),
        "observed": block.get("observed"),
        "calculated": block.get("calculated"),
        "phase_sum": block.get("phase_sum"),
        "residual": block.get("residual"),
        "mask": block.get("mask"),
    }


def write_arrays(name: str, arrays: dict) -> str:
    """Сохраняет массивы в CSV (по одному столбцу на величину)."""
    path = os.path.join(OUT_DIR, name + ".csv")
    columns = list(arrays.keys())
    length = 0
    for column in columns:
        values = arrays[column] or []
        length = max(length, len(values))
    with open(path, "w", encoding="utf-8") as stream:
        stream.write(",".join(columns) + "\n")
        for index in range(length):
            row = []
            for column in columns:
                values = arrays[column] or []
                value = values[index] if index < len(values) else None
                row.append("" if value is None else repr(value))
            stream.write(",".join(row) + "\n")
    return path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=os.path.join(ROOT, "build", "core", "xrd-core"))
    parser.add_argument("--mask-from", type=float, default=None)
    parser.add_argument("--mask-to", type=float, default=None)
    arguments = parser.parse_args()
    if not os.path.exists(arguments.binary):
        raise SystemExit("не найден исполняемый файл ядра: " + arguments.binary)
    if not os.path.exists(MEASUREMENT):
        raise SystemExit("не найден файл измерения: " + MEASUREMENT)
    os.makedirs(OUT_DIR, exist_ok=True)
    # Полные отчёты ядра (со всеми массивами) не хранятся в репозитории:
    # машиночитаемые массивы сохраняются в CSV, а сводки — в comparison.json.
    reports_dir = tempfile.mkdtemp(prefix="full_curve_srw_")

    mask_options = []
    if arguments.mask_from is not None:
        mask_options += ["--mask-from", str(arguments.mask_from)]
    if arguments.mask_to is not None:
        mask_options += ["--mask-to", str(arguments.mask_to)]

    variants = {}

    # «до»: уточнение фазовой модели — прежний путь обработки.
    before_path = os.path.join(reports_dir, "before_refine.json")
    before = run([
        arguments.binary, "refine",
        "--input", MEASUREMENT,
        "--phases", PHASES,
        "--method", "le_bail",
        "--weights", "unit",
        "--background-method", "polynomial",
        "--background-degree", "8",
        "--out", before_path,
    ] + mask_options)
    variants["before_refine"] = {
        "title": "до: уточнение фазовой модели",
        "arrays": arrays_from_refine(before),
        "metrics": before.get("metrics", {}),
    }

    # «после, фазовая модель»: тот же расчёт через общий порядок.
    after_phase_path = os.path.join(reports_dir, "after_phase_curve.json")
    after_phase = run([
        arguments.binary, "curve",
        "--input", MEASUREMENT,
        "--phases", PHASES,
        "--mode", "phase",
        "--background-method", "polynomial",
        "--background-degree", "8",
        "--out", after_phase_path,
    ] + mask_options)
    variants["after_phase_curve"] = {
        "title": "после: фазовая модель через общий порядок",
        "arrays": arrays_from_curve(after_phase),
        "metrics": after_phase.get("quality_raw", {}),
    }

    # «после, эмпирическое разложение»: полная кривая без фаз.
    after_empirical_path = os.path.join(reports_dir, "after_empirical_curve.json")
    after_empirical = run([
        arguments.binary, "curve",
        "--input", MEASUREMENT,
        "--mode", "empirical",
        "--background-method", "polynomial",
        "--background-degree", "8",
        "--out", after_empirical_path,
    ] + mask_options)
    variants["after_empirical_curve"] = {
        "title": "после: эмпирическое разложение по всей кривой",
        "arrays": arrays_from_curve(after_empirical),
        "metrics": after_empirical.get("quality_raw", {}),
    }

    summary = {}
    for key, variant in variants.items():
        arrays = variant["arrays"]
        residual = arrays.get("residual_raw") or arrays.get("residual") or []
        x = arrays.get("two_theta_deg") or []
        path = write_arrays(key, arrays)
        windows = local_rmse(x, residual)
        metrics = variant["metrics"]
        # Показатели по остатку считаются из самого массива: так все
        # варианты сравниваются по одной и той же величине.
        finite = [
            value for value in residual
            if value is not None and math.isfinite(value)
        ]
        rmse = (
            math.sqrt(sum(value * value for value in finite) / len(finite))
            if finite else float("nan")
        )
        mean_bias = (sum(finite) / len(finite)) if finite else float("nan")
        summary[key] = {
            "title": variant["title"],
            "arrays_csv": os.path.relpath(path, ROOT),
            "Rp": metrics.get("Rp"),
            "RMSE": rmse,
            "mean_bias": mean_bias,
            "n_points": metrics.get("n_observations") or metrics.get("n_points"),
            "weights_scheme": metrics.get("weights_scheme"),
            "weights_scheme_label": metrics.get("weights_scheme_label"),
            "chi2_reason": metrics.get("chi2_reason"),
            "local_windows": windows,
        }
        variant["summary"] = summary[key]

    # Покомпонентное сравнение: где модель улучшилась, а где ухудшилась.
    comparisons = {}
    base_key = "before_refine"
    for key in ("after_phase_curve", "after_empirical_curve"):
        base_windows = summary[base_key]["local_windows"]
        new_windows = summary[key]["local_windows"]
        rows = []
        improved = 0
        worsened = 0
        unchanged = 0
        for before_window, new_window in zip(base_windows, new_windows):
            delta = new_window["rmse"] - before_window["rmse"]
            # Различия меньше численного шума (1e-9 от масштаба) считаются
            # отсутствием изменения: иначе знак определяет округление JSON.
            tolerance = 1e-9 * max(1.0, abs(before_window["rmse"]))
            if delta < -tolerance:
                improved += 1
                state = "improved"
            elif delta > tolerance:
                worsened += 1
                state = "worsened"
            else:
                unchanged += 1
                state = "unchanged"
            rows.append(
                {
                    "from_deg": before_window["from_deg"],
                    "to_deg": before_window["to_deg"],
                    "rmse_before": before_window["rmse"],
                    "rmse_after": new_window["rmse"],
                    "delta_rmse": delta,
                    "state": state,
                    "improved": state == "improved",
                }
            )
        comparisons[key] = {
            "baseline": base_key,
            "n_improved": improved,
            "n_worsened": worsened,
            "n_unchanged": unchanged,
            "windows": rows,
        }
        worst = sorted(rows, key=lambda item: item["delta_rmse"], reverse=True)[:5]
        comparisons[key]["worst_windows"] = worst

    with open(os.path.join(OUT_DIR, "comparison.json"), "w", encoding="utf-8") as stream:
        json.dump(
            {"variants": summary, "comparisons": comparisons}, stream,
            ensure_ascii=False, indent=2
        )

    lines = [
        "| вариант | Rp | RMSE | среднее смещение | точек | улучшилось окон | "
        "ухудшилось окон | без изменений |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for key, item in summary.items():
        comparison = comparisons.get(key, {})
        lines.append(
            "| {title} | {Rp} | {RMSE:.6f} | {mean_bias:.6f} | {n_points} | "
            "{improved} | {worsened} | {unchanged} |".format(
                title=item["title"],
                Rp=item["Rp"],
                RMSE=item["RMSE"],
                mean_bias=item["mean_bias"],
                n_points=item["n_points"],
                improved=comparison.get("n_improved", "—"),
                worsened=comparison.get("n_worsened", "—"),
                unchanged=comparison.get("n_unchanged", "—"),
            )
        )
    with open(os.path.join(OUT_DIR, "comparison.md"), "w", encoding="utf-8") as stream:
        stream.write("\n".join(lines) + "\n")
    shutil.rmtree(reports_dir, ignore_errors=True)

    for key, item in summary.items():
        print(
            "{title}: Rp={Rp}, RMSE={RMSE}, точек {n_points}".format(**item)
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
