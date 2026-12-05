#!/usr/bin/env python3
"""Шаг 3 (комбинации): совместная проверка принятых правок модели.

Варианты:
  C0 — базовая модель (монохроматический Kα из заголовка);
  C1 — спектр: дублет Cu Kα1/Kα2 (I(Kα2)/I(Kα1) = 0,5);
  C2 — ширина: угловая зависимость по Уильямсону–Холлу (уточняются размер и
       деформация), спектр монохроматический;
  C3 — дублет + Уильямсон–Холл;
  C4 — дублет + Уильямсон–Холл + уточнение сдвига нуля;
  C5 — дублет + уточнение сдвига нуля (без Уильямсона–Холла).

Каждая комбинация — тот же движок ядра, только другие ключи RefineConfig.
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

MONO = [{"wavelength_A": 1.54184, "intensity_ratio": 1.0, "role": "primary"}]
DOUBLET = [{"wavelength_A": 1.5405767, "intensity_ratio": 1.0, "role": "primary"},
           {"wavelength_A": 1.5443666, "intensity_ratio": 0.5, "role": "secondary"}]

WH = {"width_model": "williamson_hall", "refine_size": "1", "refine_strain": "1"}
ZERO = {"refine_zero_shift": "1"}

VARIANTS = [
    ("C0_baseline", BASE_CONFIG, MONO),
    ("C1_doublet", BASE_CONFIG, DOUBLET),
    ("C2_williamson_hall", dict(BASE_CONFIG, **WH), MONO),
    ("C3_doublet_wh", dict(BASE_CONFIG, **WH), DOUBLET),
    ("C4_doublet_wh_zero", dict(BASE_CONFIG, **WH, **ZERO), DOUBLET),
    ("C5_doublet_zero", dict(BASE_CONFIG, **ZERO), DOUBLET),
]


def main() -> int:
    x, y, _ = harness.read_profile_csv(WORK / "profile.csv")
    _, bg, _ = harness.read_background_json(WORK / "background_poly8.json")
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    bg = np.asarray(bg, float)

    results = []
    for name, config, spectrum in VARIANTS:
        result = harness.run_experiment(BINARY, config, x, y, bg, spectrum, name)
        model = np.asarray(result["model"], float)
        residual = np.asarray(result["residual"], float)
        rwp = float(np.sqrt(np.sum(residual**2) / np.sum(y**2)))
        summary = {
            "name": name,
            "config": config,
            "spectrum": spectrum,
            "rwp": rwp,
            "SSE": float(np.sum(residual**2)),
            "n_iterations": result["scalars"].get("n_iterations"),
            "parameters": result["parameters"],
            "phases": result["phases"],
            "windows": window_metrics(x, y, model, bg, residual),
        }
        results.append(summary)
        w = summary["windows"]
        line = ("%-22s Rwp=%.6f | W32_36 rmse=%6.2f max=%6.1f | W55_58 rmse=%6.2f max=%6.1f"
                " | W62_64 rmse=%6.2f max=%6.1f") % (
            name, rwp,
            w["W32_36"]["rmse"], w["W32_36"]["max_abs_dI"],
            w["W55_58"]["rmse"], w["W55_58"]["max_abs_dI"],
            w["W62_64"]["rmse"], w["W62_64"]["max_abs_dI"])
        print(line, flush=True)
        np.save(WORK / ("model_%s.npy" % name), model)

    harness.REPORTS.mkdir(parents=True, exist_ok=True)
    (harness.REPORTS / "step3_combinations.json").write_text(
        json.dumps({"experiments": results}, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    print("\nотчёт: %s" % (harness.REPORTS / "step3_combinations.json").relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
