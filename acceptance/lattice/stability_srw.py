#!/usr/bin/env python3
"""Устойчивость уточнения решёток SrW N5: разброс при сдвиге начальной ячейки.

Стартовые ячейки сдвигаются на несколько воспроизводимых малых величин
(±0,1 %, ±0,3 % по длинам ячеек фаз). Для каждого старта считается один и тот
же набор условий (одно измерение, одна маска, один фон, одни веса) и
сравниваются: конечная ячейка, целевая функция (SSE), Rwp, положение нуля и
число итераций.

ВАЖНО: разброс стартов НЕ является статистической погрешностью измерения.
Он показывает только насколько устойчиво оптимизатор находит минимум при
разных начальных точках; погрешность параметра определяется точностью
измерения (шаг сетки, ширина линий, статистика счёта), а не разбросом стартов.

Запуск:
    python3 acceptance/lattice/stability_srw.py --binary build/core/xrd-core
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MEASUREMENT = os.path.join(
    ROOT, "data", "measurements",
    "SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi")
PHASES = os.path.join(ROOT, "acceptance", "srw_n5_final", "phases.json")

# Сдвиги начальных ячеек: (метка, множитель a, b, c фазы SrW, множитель a, c
# фазы COD-1526955). Все сдвиги воспроизводимы и заданы ДО прогона.
PERTURBATIONS = [
    ("base", 1.0000, 1.0000, 1.0000, 1.0000, 1.0000),
    ("plus_0.1", 1.0010, 1.0010, 1.0010, 1.0010, 1.0010),
    ("minus_0.1", 0.9990, 0.9990, 0.9990, 0.9990, 0.9990),
    ("plus_0.3", 1.0030, 1.0030, 1.0030, 1.0030, 1.0030),
    ("minus_0.3", 0.9970, 0.9970, 0.9970, 0.9970, 0.9970),
    ("mix_a_c", 1.0010, 0.9990, 1.0010, 0.9990, 1.0010),
]


def load_phases():
    with open(PHASES, encoding="utf-8") as stream:
        return json.load(stream)["phases"]


def perturbed_phases(phases, factors):
    out = json.loads(json.dumps(phases))
    # фаза 0 — ортромбическая SrW (a, b, c), фаза 1 — гексагональная (a, c).
    w = factors[0]
    h = factors[1]
    out[0]["cell"]["a"] *= w[0]
    out[0]["cell"]["b"] *= w[1]
    out[0]["cell"]["c"] *= w[2]
    out[1]["cell"]["a"] *= h[0]
    out[1]["cell"]["c"] *= h[1]
    return out


def run(binary, out_dir, tag, phases, doublet, refine_zero):
    phases_path = os.path.join(out_dir, "phases_%s.json" % tag)
    out_path = os.path.join(out_dir, "refine_%s.json" % tag)
    with open(phases_path, "w", encoding="utf-8") as stream:
        json.dump({"phases": phases}, stream, ensure_ascii=False, indent=1)
    command = [binary, "refine", "--input", MEASUREMENT, "--phases", phases_path,
               "--method", "le_bail", "--weights", "unit",
               "--background-method", "polynomial", "--background-degree", "8",
               "--out", out_path]
    if doublet:
        command += ["--doublet", "--ratio", "0.5"]
    command += ["--refine-cell"]
    if refine_zero:
        command += ["--refine-zero"]
    subprocess.run(command, capture_output=True, text=True)
    with open(out_path, encoding="utf-8") as stream:
        return json.load(stream)


def collect(report):
    metrics = report.get("metrics") or {}
    optimizer = report.get("optimizer") or {}
    parameters = {p["name"]: p["value"] for p in report.get("parameters") or []}
    cells = {}
    for cell in report.get("cells") or []:
        cells[cell["phase_id"]] = {
            key: cell.get(key) for key in ("a", "b", "c", "alpha", "beta", "gamma")
        }
    return {
        "Rwp": metrics.get("Rwp"),
        "SSE": metrics.get("SSE"),
        "n_independent_parameters": metrics.get("n_independent_parameters"),
        "n_iterations": optimizer.get("n_iterations"),
        "stop_reason": optimizer.get("stop_reason"),
        "zero_shift_deg": parameters.get("zero_shift_deg"),
        "cells": cells,
    }


def spread(values):
    values = [v for v in values if v is not None]
    if not values:
        return None
    return {"min": min(values), "max": max(values),
            "range": max(values) - min(values),
            "mean": sum(values) / len(values)}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--binary", default=os.path.join(ROOT, "build", "core", "xrd-core"))
    parser.add_argument("--out-dir", default=os.path.join(ROOT, "acceptance", "lattice",
                                                          "stability"))
    args = parser.parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)

    base = load_phases()
    report = {"measurement": MEASUREMENT, "note": "разброс стартов НЕ является "
                                                "статистической погрешностью измерения",
              "runs": {}}
    for mode, doublet, refine_zero in (("mono", False, False),
                                       ("doublet", True, False),
                                       ("mono_zero", False, True)):
        runs = []
        for label, *factors in PERTURBATIONS:
            phases = perturbed_phases(base, (factors[:3], factors[3:]))
            tag = "%s_%s" % (mode, label)
            data = run(args.binary, args.out_dir, tag, phases, doublet, refine_zero)
            item = collect(data)
            item["label"] = label
            item["start_factors"] = factors
            runs.append(item)
        summary = {"runs": runs}
        for key in ("Rwp", "SSE", "n_iterations", "zero_shift_deg"):
            summary["spread_" + key] = spread([r.get(key) for r in runs])
        for phase_id in runs[0]["cells"]:
            for key in ("a", "b", "c"):
                summary.setdefault("spread_cell", {}).setdefault(phase_id, {})[key] = spread(
                    [r["cells"][phase_id].get(key) for r in runs])
        report["runs"][mode] = summary

    out_path = os.path.join(args.out_dir, "stability_summary.json")
    with open(out_path, "w", encoding="utf-8") as stream:
        json.dump(report, stream, ensure_ascii=False, indent=1)
    print("Сводка устойчивости: %s" % out_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
