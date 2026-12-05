#!/usr/bin/env python3
"""Воспроизведение четырёх расчётов уточнения SrW N5 (моно/дублет × фиксированные/уточняемые ячейки).

Скрипт ничего не «подгоняет»: он запускает четыре прогона ядра с ОДНИМИ И ТЕМИ ЖЕ
условиями (одно измерение, одна маска, одна модель фона, одни веса, один метод)
и собирает в таблицу по каждому прогону:

* Rwp, Rp, SSE, RMSE;
* спектр излучения (λ и отношение Iα₂/Iα₁);
* маска (диапазон 2θ и число точек);
* фон (метод, степень, входит ли в модель);
* схему весов;
* число независимых параметров, число итераций, условие остановки;
* по каждой фазе: число отражений, число уточнённых параметров решётки и
  подробности по каждому параметру (начало → конец, статус, причина фиксации).

Запуск:
    python3 acceptance/lattice/reproduce_srw_runs.py --binary build/core/xrd-core
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MEASUREMENT = os.path.join(
    ROOT, "data", "measurements",
    "SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi")
PHASES = os.path.join(ROOT, "acceptance", "srw_n5_final", "phases.json")


def run_refine(binary, out_path, doublet, refine_cell, phases_path=PHASES):
    """Запуск уточнения ядра; возвращает (команда, код возврата, отчёт)."""
    command = [
        binary, "refine",
        "--input", MEASUREMENT,
        "--phases", phases_path,
        "--method", "le_bail",
        "--weights", "unit",
        "--background-method", "polynomial",
        "--background-degree", "8",
        "--out", out_path,
    ]
    if doublet:
        command += ["--doublet", "--ratio", "0.5"]
    if refine_cell:
        command += ["--refine-cell"]
    completed = subprocess.run(command, capture_output=True, text=True)
    report = {}
    if os.path.exists(out_path):
        with open(out_path, encoding="utf-8") as stream:
            report = json.load(stream)
    return " ".join(command), completed.returncode, report


def residual_by_range(report, edges=(5, 20, 40, 60, 80, 95)):
    """Средний |остаток| по диапазонам 2θ (тот же приём, что в отчёте о радиации)."""
    angles = report.get("two_theta_deg") or []
    residual = report.get("residual") or []
    out = []
    for index in range(len(edges) - 1):
        low, high = edges[index], edges[index + 1]
        values = [abs(r) for a, r in zip(angles, residual) if low <= a <= high]
        out.append((f"{low}–{high}°", sum(values) / len(values) if values else 0.0))
    return out


def summarise(name, command, code, report):
    metrics = report.get("metrics") or {}
    optimizer = report.get("optimizer") or {}
    phases = []
    for cell in report.get("cells") or []:
        phases.append({
            "phase_id": cell.get("phase_id"),
            "n_reflections": cell.get("n_reflections"),
            "n_refined_parameters": cell.get("n_refined_parameters"),
            "cell_status": cell.get("status"),
            "cell": {k: cell.get(k) for k in ("a", "b", "c", "alpha", "beta", "gamma")},
            "cell_parameter_details": cell.get("cell_parameter_details"),
            "cell_parameter_status": cell.get("cell_parameter_status"),
        })
    return {
        "name": name,
        "command": command,
        "returncode": code,
        "Rwp": metrics.get("Rwp"),
        "Rp": metrics.get("Rp"),
        "SSE": metrics.get("SSE"),
        "RMSE": metrics.get("RMSE"),
        "n_observations": metrics.get("n_observations"),
        "n_independent_parameters": metrics.get("n_independent_parameters"),
        "n_degrees_of_freedom": metrics.get("n_degrees_of_freedom"),
        "weights_scheme": metrics.get("weights_scheme"),
        "weights_scheme_label": metrics.get("weights_scheme_label"),
        "spectrum": report.get("spectrum"),
        "input": report.get("input"),
        "point_set": report.get("point_set"),
        "optimizer": {
            "status": optimizer.get("status"),
            "n_iterations": optimizer.get("n_iterations"),
            "n_function_evals": optimizer.get("n_function_evals"),
            "stop_reason": optimizer.get("stop_reason"),
            "stop_reason_label": optimizer.get("stop_reason_label"),
            "stop_criterion": optimizer.get("stop_criterion"),
            "parameters_at_bounds": optimizer.get("parameters_at_bounds"),
        },
        "phases": phases,
        "residual_by_range": residual_by_range(report),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--binary", default=os.path.join(ROOT, "build", "core", "xrd-core"))
    parser.add_argument("--out-dir", default=os.path.join(ROOT, "acceptance", "lattice",
                                                          "srw_runs"))
    args = parser.parse_args(argv)

    os.makedirs(args.out_dir, exist_ok=True)
    variants = [
        ("mono_fixed", False, False),
        ("mono_refined_cell", False, True),
        ("doublet_fixed", True, False),
        ("doublet_refined_cell", True, True),
    ]
    summary = []
    for name, doublet, refine_cell in variants:
        out_path = os.path.join(args.out_dir, "refine_%s.json" % name)
        command, code, report = run_refine(args.binary, out_path, doublet, refine_cell)
        summary.append(summarise(name, command, code, report))
        print("%-20s Rwp = %s" % (name, summary[-1]["Rwp"]))

    out_path = os.path.join(args.out_dir, "srw_runs_summary.json")
    with open(out_path, "w", encoding="utf-8") as stream:
        json.dump({"measurement": MEASUREMENT, "phases": PHASES, "runs": summary},
                  stream, ensure_ascii=False, indent=1)
    print("Отчёт: %s" % out_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
