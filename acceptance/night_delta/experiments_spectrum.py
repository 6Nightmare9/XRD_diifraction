#!/usr/bin/env python3
"""Шаг 3 (продолжение): эксперименты со спектром излучения (дублет Kα).

Гипотеза: лишняя наблюдаемая линия около 63,24° — это вторая (Kα2)
компонента дублета сильной линии W-фазы (4,0,0) около 63,08°.

Проверяются разные соглашения о длинах волн и разное отношение
интенсивностей I(Kα2)/I(Kα1).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import harness
from experiments import BASE_CONFIG, WINDOWS, window_metrics

ROOT = harness.ROOT
WORK = harness.WORK
BINARY = ROOT / "build" / "core" / "engine" / "xrd_refine_cli"


def main() -> int:
    x, y, _ = harness.read_profile_csv(WORK / "profile.csv")
    _, bg, _ = harness.read_background_json(WORK / "background_poly8.json")
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    bg = np.asarray(bg, float)

    variants = [
        ("D0_mono", [(1.54184, 1.0)], "монохроматический λ из заголовка"),
        ("D1_doublet_repo", [(1.5405767, 1.0), (1.5443666, 0.5)],
         "дублет, выведенный из эффективной λ заголовка (как в репозитории)"),
        ("D2_doublet_cu_absolute", [(1.5406, 1.0), (1.54439, 0.5)],
         "абсолютные линии Cu Kα1/Kα2"),
        ("D3_doublet_header_anchor", [(1.54184, 1.0), (1.545358, 0.5)],
         "λ1 = эффективная λ заголовка, λ2 из наблюдаемой пары 63,08°/63,24°"),
        ("D4_doublet_cu_separation", [(1.54184, 1.0), (1.545632, 0.5)],
         "λ1 = эффективная λ заголовка, λ2 с относительным разделением Cu"),
        ("D5_doublet_ratio_030", [(1.54184, 1.0), (1.545358, 0.3)],
         "как D3, но I(Kα2)/I(Kα1) = 0,3"),
        ("D6_doublet_ratio_070", [(1.54184, 1.0), (1.545358, 0.7)],
         "как D3, но I(Kα2)/I(Kα1) = 0,7"),
    ]

    results = []
    for name, components, description in variants:
        spectrum = [{"wavelength_A": wl, "intensity_ratio": ratio, "role": "primary"}
                    for wl, ratio in components]
        result = harness.run_experiment(BINARY, BASE_CONFIG, x, y, bg, spectrum, name)
        model = np.asarray(result["model"], float)
        residual = np.asarray(result["residual"], float)
        rwp = float(np.sqrt(np.sum(residual**2) / np.sum(y**2)))
        summary = {
            "name": name,
            "description": description,
            "spectrum": components,
            "rwp": rwp,
            "SSE": float(np.sum(residual**2)),
            "n_iterations": result["scalars"].get("n_iterations"),
            "parameters": result["parameters"],
            "phases": result["phases"],
            "windows": window_metrics(x, y, model, bg, residual),
        }
        results.append(summary)
        w = summary["windows"]
        line = ("%-26s Rwp=%.6f | W32_36 RMSE=%6.2f max=%6.1f | W55_58 RMSE=%6.2f max=%6.1f"
                " | W62_64 RMSE=%6.2f max=%6.1f") % (
            name, rwp,
            w["W32_36"]["rmse"], w["W32_36"]["max_abs_dI"],
            w["W55_58"]["rmse"], w["W55_58"]["max_abs_dI"],
            w["W62_64"]["rmse"], w["W62_64"]["max_abs_dI"])
        print(line, flush=True)

    payload = {"experiments": results}
    harness.REPORTS.mkdir(parents=True, exist_ok=True)
    (harness.REPORTS / "step3_spectrum.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("\nотчёт: %s" % (harness.REPORTS / "step3_spectrum.json").relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
