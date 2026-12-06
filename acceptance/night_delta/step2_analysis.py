#!/usr/bin/env python3
"""Шаг 2: локальный разбор расхождения ΔI = Iнабл − Iрасч в эталонном расчёте SrW N5.

Эталонный расчёт: acceptance/srw_n5_final/refine_mono_refined_cell.json
(монохроматический Kα 1,54184 Å, Le Bail, две фазы, решётки уточнены).

Что фиксируется ДО любых изменений модели:
  * что именно стоит в графике как Iнабл и Iрасч;
  * входит ли фон в модель;
  * какие точки входят в метрики (маска).

Результаты:
  acceptance/night_delta/srw_n5_delta.csv — 2θ, Iисходное, фон, Iрасч, ΔI, признак
      включения в метрики;
  acceptance/night_delta/reports/step2_local.json — все числа этого шага.

Запуск:
    python3 acceptance/night_delta/step2_analysis.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import harness
import residual_tools as rt
from harness import REPORTS

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
REFERENCE = ROOT / "acceptance" / "srw_n5_final"
REFERENCE_RUN = REFERENCE / "refine_mono_refined_cell.json"

WINDOWS = [
    ("W32_36", 32.0, 36.0),
    ("W55_58", 55.0, 58.0),
    ("W62_64", 62.0, 64.0),
]

# Пики, для которых считаются параметры (центр, FWHM, высота, площадь)
# по одному и тому же фону — отдельно для эксперимента и для модели.
RESOLVED_PEAKS = [
    ("P32_46", 32.10, 32.75),
    ("P32_82", 32.75, 33.10),
    ("P35_50", 35.20, 35.90),
    ("P56_14", 55.95, 56.24),
    ("P56_30", 56.24, 56.55),
    ("P62_68", 62.40, 62.98),
    ("P63_08", 62.98, 63.19),
    ("P63_24", 63.19, 63.45),
]


def nearest_reflections(reflections, two_theta, tolerance=0.08):
    """Ближайшие отражения модели к заданному углу."""
    near = [r for r in reflections if abs(r["two_theta_deg"] - two_theta) <= tolerance]
    near.sort(key=lambda r: abs(r["two_theta_deg"] - two_theta))
    return [{"phase_id": r["phase_id"], "hkl": list(r["hkl"]),
             "two_theta_deg": r["two_theta_deg"], "intensity": r["intensity"],
             "multiplicity": r["multiplicity"], "overlap_group": r["overlap_group"],
             "overlap_size": r["overlap_size"],
             "delta_deg": r["two_theta_deg"] - two_theta} for r in near]


def main() -> int:
    run = rt.load_refine(REFERENCE_RUN)
    raw = run.raw

    # --- что именно в графике ------------------------------------------------
    facts = {
        "reference_run": str(REFERENCE_RUN.relative_to(ROOT)),
        "I_observed": ("observed_intensity — исходный профиль из файла .mdi без "
                       "сглаживания и нормировки (точки профиля 1:1)."),
        "I_calculated": ("calculated_intensity — модель: фон + сумма отражений; "
                         "фон НЕ вычитается из наблюдаемого профиля."),
        "background": ("background_intensity — полином 8-й степени, посчитанный "
                       "программой (xrd-core background), входит в I_расч."),
        "residual_identity": ("residual[i] == observed_intensity[i] − "
                               "calculated_intensity[i]"),
        "residual_identity_max_error": float(np.max(np.abs(
            run.residual - (run.observed - run.calculated)))),
        "background_in_calculated": raw["input"]["background_in_calculated"],
        "background_method": raw["input"]["background_method"],
        "background_degree": raw["input"]["background_degree"],
        "point_set": raw["point_set"],
        "weights_scheme": raw["weights_scheme"],
        "spectrum": raw["spectrum"],
        "n_observations": raw["n_observations"],
        "n_independent_parameters": raw["n_independent_parameters"],
        "Rwp": raw["metrics"]["Rwp"],
        "SSE": raw["metrics"]["SSE"],
        "all_points_in_metrics": bool(
            raw["point_set"]["n_selected"] == raw["point_set"]["n_total"]
            and raw["point_set"]["mask_from_deg"] is None
            and raw["point_set"]["mask_to_deg"] is None),
    }

    # --- отражения модели (для атрибуции пиков) ------------------------------
    reflections = []
    baseline_out = WORK / "exp_baseline_check.out"
    if baseline_out.exists():
        reflections = harness.parse_output(baseline_out)["reflections"]

    # --- окна -----------------------------------------------------------------
    windows = {}
    for name, lo, hi in WINDOWS:
        stats = rt.window_stats(run, lo, hi)
        stats["window_note"] = (
            "границы окна 2θ: [%.2f, %.2f]°; max|ΔI| в окне и его угол; min/max ΔI; "
            "локальный RMSE; доля окна в общей сумме квадратов" % (lo, hi))
        windows[name] = stats

    # --- группы остатка ------------------------------------------------------
    groups = rt.contiguous_outlier_runs(run, 40.0)
    groups.sort(key=lambda g: -g["sse"])

    # --- параметры пиков ------------------------------------------------------
    peaks = {}
    for name, lo, hi in RESOLVED_PEAKS:
        obs = rt.peak_above_background(run.two_theta, run.observed,
                                       run.background, lo, hi)
        mod = rt.peak_above_background(run.two_theta, run.calculated,
                                       run.background, lo, hi)
        peaks[name] = {
            "window": [lo, hi],
            "experiment": {k: v for k, v in obs.items() if k not in ("net", "x")},
            "model": {k: v for k, v in mod.items() if k not in ("net", "x")},
            "center_shift_deg": mod["center_deg"] - obs["center_deg"],
            "height_difference": mod["height"] - obs["height"],
            "area_difference": mod["area"] - obs["area"],
            "model_reflections": nearest_reflections(reflections, obs["center_deg"], 0.09),
        }

    # --- одиночный выброс или протяжённая невязка -----------------------------
    neighbour_check = []
    for name, lo, hi in WINDOWS:
        mask = (run.two_theta >= lo) & (run.two_theta <= hi)
        r = run.residual[mask]
        xw = run.two_theta[mask]
        obsw = run.observed[mask]
        calcw = run.calculated[mask]
        k = int(np.argmax(np.abs(r)))
        span = []
        for offset in range(-6, 7):
            j = k + offset
            if 0 <= j < r.size:
                span.append({"delta_deg": float(xw[j] - xw[k]), "dI": float(r[j]),
                             "obs": float(obsw[j]), "calc": float(calcw[j])})
        neighbour_check.append({"window": name, "max_abs_dI_at_deg": float(xw[k]),
                                "neighbourhood": span})

    # --- CSV ------------------------------------------------------------------
    # Столбцы «до» — исходный монохроматический расчёт (эталон ночной смены),
    # столбцы «после» — принятая модель (дублет Cu Kα1/Kα2).
    after = rt.load_refine(WORK / "refine_doublet_refined_cell.json")
    csv_path = HERE / "srw_n5_delta.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["two_theta_deg", "I_исходное_counts", "фон_counts",
                         "I_расч_counts", "dI_counts", "в_метрики", "окно_проблемы",
                         "I_расч_после_counts", "dI_после_counts"])
        for i in range(run.two_theta.size):
            window_names = [name for name, lo, hi in WINDOWS
                            if lo <= run.two_theta[i] <= hi]
            writer.writerow(["%.6f" % run.two_theta[i], "%.6f" % run.observed[i],
                             "%.6f" % run.background[i], "%.6f" % run.calculated[i],
                             "%.6f" % run.residual[i], "да",
                             ";".join(window_names),
                             "%.6f" % after.calculated[i],
                             "%.6f" % after.residual[i]])

    payload = {"facts": facts, "windows": windows,
               "residual_groups_over_40_counts": groups,
               "peaks": peaks, "neighbour_check": neighbour_check,
               "csv": str(csv_path.relative_to(ROOT))}
    REPORTS.mkdir(parents=True, exist_ok=True)
    (REPORTS / "step2_local.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    print("остаток == I_набл − I_расч, макс. ошибка %.1e"
          % facts["residual_identity_max_error"])
    print("фон входит в I_расч: %s (%s, степень %d)"
          % (facts["background_in_calculated"], facts["background_method"],
             facts["background_degree"]))
    print("все %d точек входят в метрики: %s"
          % (facts["n_observations"], facts["all_points_in_metrics"]))
    for name, lo, hi in WINDOWS:
        s = windows[name]
        print("%s [%.1f–%.1f]: max|ΔI|=%.2f @ %.3f°, min=%.2f, max=%.2f, RMSE=%.3f, "
              "доля в ΣΔI²=%.3f%%"
              % (name, s["from_deg"], s["to_deg"], s["max_abs_dI"],
                 s["max_abs_dI_at_deg"], s["min_dI"], s["max_dI"], s["rmse"],
                 100 * s["share_of_sse"]))
    print("CSV: %s" % csv_path.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
