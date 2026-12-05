#!/usr/bin/env python3
"""Шаг 3: контролируемые эксперименты с моделью SrW N5.

Каждый эксперимент — ОДНО изменение относительно базовой модели
(монохроматический Kα из заголовка, Le Bail, две принятые фазы, уточнение
решёток, фон — полином 8-й степени в модели, единичные веса).

Считает общий Rwp и локальные числа в трёх проблемных окнах:
    32–36°, 55–58°, 62–64° (около 63°).

Запуск:
    python3 acceptance/night_delta/experiments.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import harness

ROOT = harness.ROOT
WORK = harness.WORK
BINARY = ROOT / "build" / "core" / "engine" / "xrd_refine_cli"

WINDOWS = [
    ("W32_36", 32.0, 36.0),
    ("W55_58", 55.0, 58.0),
    ("W62_64", 62.0, 64.0),
]

BASE_CONFIG = {
    "method": "le_bail",
    "weights_scheme": "unit",
    "refine_cell": "1",
}


def window_metrics(x, observed, model, background, residual):
    """Локальные числа по каждому проблемному окну."""
    sse_total = float(np.sum(residual**2))
    out = {}
    for name, lo, hi in WINDOWS:
        mask = (x >= lo) & (x <= hi)
        r = residual[mask]
        k = int(np.argmax(np.abs(r)))
        out[name] = {
            "from_deg": lo, "to_deg": hi, "n_points": int(r.size),
            "max_abs_dI": float(abs(r[k])),
            "max_abs_dI_at_deg": float(x[mask][k]),
            "min_dI": float(r.min()), "max_dI": float(r.max()),
            "rmse": float(np.sqrt(np.mean(r**2))),
            "sse_window": float(np.sum(r**2)),
            "share_of_sse": float(np.sum(r**2) / sse_total),
        }
    return out


def run(name, extra_config, x, y, bg, spectrum, base=None):
    """Один эксперимент: конфигурация = базовая + изменения."""
    config = dict(base if base is not None else BASE_CONFIG)
    config.update(extra_config)
    result = harness.run_experiment(BINARY, config, x, y, bg, spectrum, name)
    model = np.asarray(result["model"], float)
    residual = np.asarray(result["residual"], float)
    observed = np.asarray(y, float)
    rwp = float(np.sqrt(np.sum(residual**2) / np.sum(observed**2)))
    summary = {
        "name": name,
        "config": config,
        "rwp_engine": result["scalars"].get("Rwp"),
        "rwp_recomputed": rwp,
        "SSE": float(np.sum(residual**2)),
        "n_iterations": result["scalars"].get("n_iterations"),
        "n_independent_parameters": result["scalars"].get("n_independent_parameters"),
        "parameters": result["parameters"],
        "phases": result["phases"],
        "windows": window_metrics(np.asarray(x, float), observed, model,
                                  np.asarray(bg, float), residual),
    }
    return result, summary


def main() -> int:
    x, y, _ = harness.read_profile_csv(WORK / "profile.csv")
    _, bg, _ = harness.read_background_json(WORK / "background_poly8.json")
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    bg = np.asarray(bg, float)
    spectrum = [{"wavelength_A": 1.54184, "intensity_ratio": 1.0, "role": "primary"}]

    experiments = []

    # --- E0: базовая модель (эталон ночной смены) ---------------------------
    experiments.append(("E0_baseline", {}, None))
    # --- E1: нулевой сдвиг --------------------------------------------------
    experiments.append(("E1_zero_shift", {"refine_zero_shift": "1"}, None))
    # --- E2: угловая зависимость ширины (Уильямсон–Холл) --------------------
    experiments.append(("E2_williamson_hall", {
        "width_model": "williamson_hall", "refine_size": "1",
        "refine_strain": "1"}, None))
    experiments.append(("E3_wh_fixed_30nm", {
        "width_model": "williamson_hall", "size_nm": "30", "strain": "0.0005"}, None))
    experiments.append(("E4_wh_fixed_60nm", {
        "width_model": "williamson_hall", "size_nm": "60", "strain": "0.0005"}, None))
    # --- E5: профиль Томпсона–Кокса–Хастингса -------------------------------
    experiments.append(("E5_profile_tch", {"profile_model": "thompson_cox_hastings"}, None))
    # --- E6: доля гауссовой компоненты --------------------------------------
    experiments.append(("E6_mixing_refined", {"refine_mixing": "1"}, None))
    for value in ("0.2", "0.35", "0.65", "0.8"):
        experiments.append(("E7_mixing_fixed_%s" % value.replace(".", "_"),
                            {"mixing": value, "refine_mixing": "0"}, None))
    # --- E8: фиксированная ширина (угловой зависимости нет) ------------------
    for value in ("0.10", "0.13", "0.15", "0.20"):
        experiments.append(("E8_fwhm_fixed_%s" % value.replace(".", "_"),
                            {"fwhm_deg": value, "refine_fwhm": "0"}, None))
    # --- E9: фон в модели как остаточный полином ----------------------------
    experiments.append(("E9_background_residual", {
        "background_mode": "residual", "residual_degree": "5"}, None))

    results = []
    for name, extra, base in experiments:
        result, summary = run(name, extra, x, y, bg, spectrum, base)
        results.append(summary)
        w = summary["windows"]
        line = ("%-26s Rwp=%.6f | W32_36 RMSE=%6.2f max=%6.1f | W55_58 RMSE=%6.2f max=%6.1f"
                " | W62_64 RMSE=%6.2f max=%6.1f") % (
            name, summary["rwp_recomputed"],
            w["W32_36"]["rmse"], w["W32_36"]["max_abs_dI"],
            w["W55_58"]["rmse"], w["W55_58"]["max_abs_dI"],
            w["W62_64"]["rmse"], w["W62_64"]["max_abs_dI"])
        print(line, flush=True)

    payload = {
        "baseline_config": BASE_CONFIG,
        "windows": [{"name": n, "from_deg": lo, "to_deg": hi} for n, lo, hi in WINDOWS],
        "experiments": results,
    }
    harness.REPORTS.mkdir(parents=True, exist_ok=True)
    (harness.REPORTS / "step3_experiments.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("\nотчёт: %s" % (harness.REPORTS / "step3_experiments.json").relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
