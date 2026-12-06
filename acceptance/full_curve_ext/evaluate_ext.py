#!/usr/bin/env python3
"""Оценка ядра на расширенном синтетическом наборе с известной истиной.

Скрипт только ЗАПУСКАЕТ ядро и читает его отчёты. Все истинные величины и
все сравнения считаются здесь, независимо от ядра:

  * площадь — численный интеграл (трапеции) собственного профиля компоненты;
  * ширина  — пересечения уровня половины высоты (линейная интерполяция);
  * общее качество кривой — остаток между аналитической истиной и I_fit ядра.

Ни одна функция ядра для сравнения не вызывается: из отчёта ядра берутся
только числа (центры, ширины, площади, массивы), а мерить их — здесь.

Режимы запуска ядра (--config):

  base   — умолчания команды curve (то, что получает пользователь);
  tuned  — диагностика: пороги расстояния/высоты/значимости подстроены ПО
           ИСТИНЕ (знание истины недоступно боевому режиму; конфигурация
           показывает верхнюю границу того, что даёт настройка порогов).

Запуск:
    python3 acceptance/full_curve_ext/evaluate_ext.py \
        --binary build/core/xrd-core --label base
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "tools"))

import make_synthetic_set_ext as gen  # noqa: E402  (переиспользование генератора)


# ---------------------------------------------------------------------------
# Вспомогательные расчёты
# ---------------------------------------------------------------------------

def truth_grid(case: dict) -> np.ndarray:
    """Угловая сетка случая без точек пропуска измерения."""
    grid = gen.grid_of(case)
    if case.get("gap") is None:
        return grid
    gap_from, gap_to = case["gap"]
    keep = [x for x in grid if not (gap_from <= x <= gap_to)]
    return np.asarray(keep, dtype=float)


def trapezoid(y: np.ndarray, x: np.ndarray) -> float:
    """Площадь под кривой (метод трапеций) — независимая реализация."""
    return float(np.trapezoid(y, x))


def half_max_width(x: np.ndarray, y: np.ndarray, center: float) -> float:
    """Ширина на половине высоты вокруг центра (пересечения уровня)."""
    if len(y) == 0:
        return 0.0
    index = int(np.argmin(np.abs(x - center)))
    half = 0.5 * float(y[index])
    if half <= 0.0:
        return 0.0
    left = right = None
    for i in range(index, 0, -1):
        if y[i - 1] <= half <= y[i]:
            y0, y1 = y[i - 1], y[i]
            left = x[i - 1] + (half - y0) * (x[i] - x[i - 1]) / (y1 - y0)
            break
    for i in range(index, len(x) - 1):
        if y[i] >= half >= y[i + 1]:
            y0, y1 = y[i], y[i + 1]
            right = x[i] + (half - y0) * (x[i + 1] - x[i]) / (y1 - y0)
            break
    if left is None or right is None:
        return 0.0
    return float(right - left)


def component_area_by_integration(component: dict, x: np.ndarray) -> float:
    """Площадь компоненты по её параметрам — численным интегралом.

    Параметры: центр, FWHM, площадь, доля гауссовой части (как в отчёте
    ядра). Интеграл нормированного псевдо-Войга на конечном окне даёт
    независимую проверку заявленной площади.
    """
    area = float(component["area"])
    unit = gen.pseudo_voigt(x, component["two_theta_deg"], component["fwhm_deg"],
                            component.get("mixing", gen.MIXING))
    return trapezoid(area * unit, x)


def match_truth_found(truth: list, found: list, tolerance: float):
    """Сопоставление истинных компонент и найденных.

    Возвращает (назначения, лишние найденные, число пропусков, число
    ложных разделений) на уровне компонент.
    """
    used = set()
    assignments = {}
    if truth and found:
        cost = np.zeros((len(truth), len(found)))
        for i, t in enumerate(truth):
            for j, f in enumerate(found):
                cost[i, j] = abs(f["two_theta_deg"] - t["two_theta"])
        # Жадное сопоставление по возрастанию расстояния: близкие пары
        # получают своих партнёров первыми.
        pairs = sorted(((cost[i, j], i, j)
                        for i in range(len(truth))
                        for j in range(len(found))))
        for distance, i, j in pairs:
            if distance > tolerance:
                break
            if i in assignments or j in used:
                continue
            assignments[i] = j
            used.add(j)
    return assignments, used


def evaluate_case(case: dict, report: dict, tolerance_factor: float = 0.45):
    """Сравнение отчёта ядра с истиной по одному случаю."""
    grid = truth_grid(case)
    truth_peaks = case["peaks"]
    found = report.get("components", [])
    step = case["step_deg"]

    # --- проверка угловой сетки: ядро должно читать ту же сетку -----------
    core_grid = np.asarray(report.get("two_theta_deg", []), dtype=float)
    grid_max_dev = 0.0
    grid_match = bool(len(core_grid) == len(grid))
    if grid_match:
        grid_max_dev = float(np.max(np.abs(core_grid - grid))) if len(grid) else 0.0
        grid_match = grid_max_dev < 1e-6

    raw = np.asarray(report.get("raw", []), dtype=float)
    background = np.asarray(report.get("background", []), dtype=float)
    fit = np.asarray(report.get("fit", []), dtype=float)
    residual_raw = np.asarray(report.get("residual_raw", []), dtype=float)

    # --- независимая проверка тождества остатка ----------------------------
    identity_error = 0.0
    if len(raw) == len(background) == len(fit) == len(residual_raw):
        mine = raw - (background + fit)
        identity_error = float(np.max(np.abs(mine - residual_raw)))

    # --- независимый пересчёт Rp/RMSE по массивам ядра --------------------
    rp_raw = None
    rmse_raw = None
    if len(raw) == len(fit):
        denominator = float(np.sum(np.abs(raw)))
        rp_raw = float(np.sum(np.abs(raw - (background + fit))) / denominator) \
            if denominator > 0 else None
        rmse_raw = float(np.sqrt(np.mean((raw - (background + fit)) ** 2)))

    # --- качество полного профиля: аналитическая истина против I_fit -------
    # Истина строится независимо, на той же сетке, что и измерение.
    profile_metrics = {}
    if grid_match:
        truth_signal = gen.analytic_profile(grid, case)
        truth_background = gen.background_value(grid, case["background"])
        residual = truth_signal - fit
        denominator = float(np.sum(np.abs(truth_signal - truth_background)))
        profile_metrics = {
            "Rp_truth": float(np.sum(np.abs(residual)) / denominator)
            if denominator > 0 else None,
            "RMSE_truth": float(np.sqrt(np.mean(residual ** 2))),
            "SSE_truth": float(np.sum(residual ** 2)),
            "Rp_raw_independent": rp_raw,
            "RMSE_raw_independent": rmse_raw,
        }
        core_quality = report.get("quality_raw", {})
        core_rp = core_quality.get("Rp")
        profile_metrics["Rp_core"] = core_rp
        profile_metrics["Rp_core_minus_independent"] = (
            abs(core_rp - rp_raw) if (core_rp is not None and rp_raw is not None)
            else None)
        core_rmse = core_quality.get("RMSE")
        profile_metrics["RMSE_core_minus_independent"] = (
            abs(core_rmse - rmse_raw)
            if (core_rmse is not None and rmse_raw is not None) else None)

    # --- сопоставление компонент -------------------------------------------
    tolerance = max(tolerance_factor * max(
        [p["fwhm_truth"] for p in truth_peaks] or [0.1]), 2.0 * step)
    assignments, used = match_truth_found(truth_peaks, found, tolerance)

    per_component = []
    for i, t in enumerate(truth_peaks):
        entry = {
            "two_theta": t["two_theta"],
            "area_truth": t["area"],
            "fwhm_truth": t["fwhm_truth"],
            "group_id": case["group_id"][i],
        }
        if i in assignments:
            f = found[assignments[i]]
            entry["matched"] = True
            entry["two_theta_found"] = f["two_theta_deg"]
            entry["center_error_deg"] = f["two_theta_deg"] - t["two_theta"]
            entry["fwhm_found"] = f["fwhm_deg"]
            entry["fwhm_error_deg"] = f["fwhm_deg"] - t["fwhm_truth"]
            entry["area_found"] = f["area"]
            entry["area_error_rel"] = ((f["area"] - t["area"]) / t["area"]
                                       if t["area"] else 0.0)
            entry["ambiguous"] = bool(f.get("ambiguous", False))
            entry["ambiguity_reason"] = f.get("ambiguity_reason")
            entry["center_sigma"] = f.get("center_sigma")
            entry["area_sigma"] = f.get("area_sigma")
        else:
            entry["matched"] = False
            # Компонента пропущена, но её сигнал мог быть поглощён другой
            # найденной компонентой: различаем «слито» и «не найдено вовсе».
            near = [j for j, f in enumerate(found)
                    if abs(f["two_theta_deg"] - t["two_theta"]) <= 0.8 * tolerance]
            entry["merged_into"] = near[0] if near else None
            entry["merge_kind"] = ("merged" if near else "missing")
        per_component.append(entry)

    false_positives = [found[j] for j in range(len(found)) if j not in used]

    # Полный список найденных компонент (как есть, без сопоставления с
    # истиной): он нужен для независимой проверки воспроизводимости —
    # повторный прогон ядра должен дать тот же список.
    raw_found = []
    for f in found:
        entry = {"two_theta_deg": float(f["two_theta_deg"]),
                 "fwhm_deg": float(f["fwhm_deg"]),
                 "area": float(f["area"]),
                 "ambiguous": bool(f.get("ambiguous", False)),
                 "center_error_deg": None,
                 "fwhm_error_deg": None,
                 "area_error_rel": None,
                 "matched": False}
        # Ошибки относительно ближайшей истинной компоненты (если есть).
        best = None
        best_distance = None
        for t in truth_peaks:
            distance = abs(f["two_theta_deg"] - t["two_theta"])
            if best_distance is None or distance < best_distance:
                best = t
                best_distance = distance
        if best is not None and best_distance <= tolerance:
            entry["matched"] = True
            entry["center_error_deg"] = f["two_theta_deg"] - best["two_theta"]
            entry["fwhm_error_deg"] = f["fwhm_deg"] - best["fwhm_truth"]
            entry["area_error_rel"] = ((f["area"] - best["area"]) / best["area"]
                                        if best["area"] else None)
        raw_found.append(entry)

    # --- оценка по группам (наблюдаемым максимумам) -------------------------
    groups = {}
    for i, t in enumerate(truth_peaks):
        groups.setdefault(case["group_id"][i], []).append(i)
    group_rows = []
    n_false_split = 0
    n_missed_component = 0
    n_merged_component = 0
    for group_id, indices in sorted(groups.items()):
        truth_centers = [truth_peaks[i]["two_theta"] for i in indices]
        truth_area = sum(truth_peaks[i]["area"] for i in indices)
        attached = []
        for j, f in enumerate(found):
            if any(abs(f["two_theta_deg"] - c) <= tolerance
                   for c in truth_centers):
                attached.append(j)
        n_truth = len(indices)
        n_found_in_group = len(attached)
        excess = max(0, n_found_in_group - n_truth)
        deficit = max(0, n_truth - n_found_in_group)
        if excess:
            n_false_split += 1
        if deficit:
            n_missed_component += deficit
            for i in indices:
                entry = per_component[i]
                if not entry["matched"] and entry["merge_kind"] == "merged":
                    n_merged_component += 1
        # Независимая суммарная площадь группы: интеграл (I_fit − B) над
        # окном группы сравнивается с истинной площадью группы.
        group_area_error = None
        if grid_match and len(fit) == len(grid):
            low = min(truth_centers) - 0.75
            high = max(truth_centers) + 0.75
            window = (grid >= low) & (grid <= high)
            if np.any(window):
                measured = trapezoid((fit - background)[window], grid[window])
                group_area_error = ((measured - truth_area) / truth_area
                                    if truth_area else None)
        group_rows.append({
            "group_id": group_id,
            "n_truth": n_truth,
            "n_found": n_found_in_group,
            "excess": excess,
            "deficit": deficit,
            "truth_area": truth_area,
            "group_area_error_rel": group_area_error,
            "truth_centers": truth_centers,
        })

    # Неоднозначность считается по ВСЕМ найденным компонентам, а не только
    # по сопоставленным с истиной: на профилях без пиков ядро помечает
    # найденные шумовые компоненты как неоднозначные, и их нельзя терять
    # из счёта.
    n_ambiguous_all = sum(1 for entry in raw_found if entry["ambiguous"])

    matched_entries = [e for e in per_component if e["matched"]]
    centers = [abs(e["center_error_deg"]) for e in matched_entries]
    fwhms = [abs(e["fwhm_error_deg"]) for e in matched_entries]
    areas = [abs(e["area_error_rel"]) for e in matched_entries]
    ambiguous = [e for e in matched_entries if e.get("ambiguous")]

    result = {
        "name": case["name"],
        "description": case["description"],
        "regime": case["regime"],
        "signal_type": case["signal_type"],
        "split": case["split"],
        "group": case["group"],
        "separation_ratio": case["separation_ratio"],
        "area_ratio": case["area_ratio"],
        "noise": case["noise"],
        "noise_sigma": case["noise_sigma"],
        "step_deg": step,
        "n_points_truth": int(len(grid)),
        "n_points_core": int(len(core_grid)),
        "grid_match": grid_match,
        "grid_max_dev_deg": grid_max_dev,
        "residual_identity_error": identity_error,
        "n_truth_components": len(truth_peaks),
        "n_found_components": len(found),
        "n_groups": len(groups),
        "n_false_split_groups": n_false_split,
        "n_missed_components": n_missed_component,
        "n_merged_components": n_merged_component,
        "n_false_positives": len(false_positives),
        "false_positive_centers": [f["two_theta_deg"] for f in false_positives],
        "found_components": raw_found,
        "n_ambiguous_found": len(ambiguous),
        "n_ambiguous_all_found": n_ambiguous_all,
        "center_error_max_deg": max(centers) if centers else None,
        "center_error_median_deg": float(np.median(centers)) if centers else None,
        "fwhm_error_max_deg": max(fwhms) if fwhms else None,
        "fwhm_error_median_deg": float(np.median(fwhms)) if fwhms else None,
        "area_error_max_rel": max(areas) if areas else None,
        "area_error_median_rel": float(np.median(areas)) if areas else None,
        "tolerance_deg": tolerance,
        "components": per_component,
        "groups": group_rows,
    }
    result.update(profile_metrics)
    return result


# ---------------------------------------------------------------------------
# Запуск ядра
# ---------------------------------------------------------------------------

def build_command(binary: str, profile: str, out_json: str, out_csv: str,
                  case: dict, config: str, extra: list = None) -> list:
    """Команда запуска ядра для случая в выбранной конфигурации."""
    command = [binary, "curve", "--input", profile, "--mode", "empirical",
               "--out", out_json, "--csv", out_csv]
    cli = case.get("cli") or {}
    if "mask_from" in cli:
        command += ["--mask-from", "%.6f" % cli["mask_from"]]
    if "mask_to" in cli:
        command += ["--mask-to", "%.6f" % cli["mask_to"]]
    if config == "tuned":
        widths = [p["fwhm_truth"] for p in case["peaks"]] or [0.1]
        command += ["--min-distance", "%.6f" % (0.2 * min(widths))]
        command += ["--min-height", "0.002"]
        command += ["--min-prominence", "0.002"]
    return command


def run_core(binary: str, profile: str, out_json: str, out_csv: str,
             case: dict, config: str, extra: list = None):
    """Прогон ядра и чтение отчёта. Возвращает (отчёт, время, команда)."""
    command = build_command(binary, profile, out_json, out_csv, case, config,
                                extra)
    if extra:
        command += extra
    started = time.perf_counter()
    completed = subprocess.run(command, capture_output=True, text=True)
    elapsed = time.perf_counter() - started
    if completed.returncode != 0:
        return None, elapsed, command, completed.stderr.strip()
    with open(out_json, encoding="utf-8") as stream:
        return json.load(stream), elapsed, command, ""


# ---------------------------------------------------------------------------
# Стабильность
# ---------------------------------------------------------------------------

def stability_variants(case: dict, work_dir: str):
    """Варианты прогона для проверки устойчивости параметров.

    Три группы возмущений:
      seed1..seed3 — другой шумовой реализации при том же уровне шума;
      dist         — другое минимальное расстояние между пиками (другой
                     отбор кандидатов, значит другая начальная оценка);
      smooth       — другое окно сглаживания (другая начальная оценка).
    """
    variants = []
    for index in range(1, 4):
        variant = dict(case)
        variant["peaks"] = case["peaks"]
        variant["noise_seed"] = case["noise_seed"] + 100 * index
        variant["offset_frac"] = 0.0
        path = os.path.join(work_dir, case["name"] + "_seed%d.txt" % index)
        gen.write_profile(path, variant)
        variants.append({"name": "seed%d" % index, "profile": path,
                         "extra": []})
    variants.append({"name": "dist", "profile": None,
                     "extra": ["--min-distance", "0.2"]})
    variants.append({"name": "smooth", "profile": None,
                     "extra": ["--smooth-window", "13"]})
    return variants


def stability_of(case: dict, variants: list, binary: str, work_dir: str,
                 config: str):
    """Разброс найденных параметров по вариантам одного случая."""
    rows = []
    for variant in variants:
        profile = variant["profile"] or os.path.join(
            work_dir, case["name"] + ".txt")
        out_json = os.path.join(work_dir, "_stability_%s_%s.json" %
                                (case["name"], variant["name"]))
        out_csv = os.path.join(work_dir, "_stability_%s_%s.csv" %
                               (case["name"], variant["name"]))
        report, elapsed, command, error = run_core(
            binary, profile, out_json, out_csv, case, config, variant["extra"])
        if report is None:
            rows.append({"variant": variant["name"], "error": error})
            continue
        evaluated = evaluate_case(case, report)
        rows.append({"variant": variant["name"], "seconds": elapsed,
                     "n_found": evaluated["n_found_components"],
                     "components": evaluated["components"],
                     "groups": evaluated["groups"],
                     "Rp_truth": evaluated.get("Rp_truth"),
                     "RMSE_truth": evaluated.get("RMSE_truth")})
    summary = {"name": case["name"], "regime": case["regime"],
               "split": case["split"], "variants": rows}
    counts = [r.get("n_found") for r in rows if "n_found" in r]
    summary["n_found_variants"] = counts
    summary["composition_unstable"] = bool(counts) and len(set(counts)) > 1
    spreads = []
    for index, t in enumerate(case["peaks"]):
        centers, fwhms, areas = [], [], []
        for row in rows:
            if "components" not in row:
                continue
            entry = row["components"][index]
            if entry.get("matched"):
                centers.append(entry["two_theta_found"])
                fwhms.append(entry["fwhm_found"])
                areas.append(entry["area_found"])
        spread = {"two_theta": t["two_theta"], "n_variants": len(centers)}
        if len(centers) >= 2:
            spread["center_range_deg"] = max(centers) - min(centers)
            spread["fwhm_range_deg"] = max(fwhms) - min(fwhms)
            spread["area_range_rel"] = ((max(areas) - min(areas)) / t["area"]
                                        if t["area"] else None)
            spreads.append(spread)
        elif centers:
            spread["center_range_deg"] = 0.0
            spread["fwhm_range_deg"] = 0.0
            spread["area_range_rel"] = 0.0
            spreads.append(spread)
    summary["spreads"] = spreads
    return summary


# ---------------------------------------------------------------------------
# Сводка
# ---------------------------------------------------------------------------

def aggregate(rows: list, key: str):
    """Свод по одному признаку (режим разрешения, тип сигнала, часть набора)."""
    buckets = {}
    for row in rows:
        buckets.setdefault(row.get(key), []).append(row)
    table = []
    for name in sorted(buckets, key=lambda value: (value is None, str(value))):
        group = buckets[name]
        groups = sum(r["n_groups"] for r in group)
        matched = [c for r in group for c in r["components"] if c["matched"]]
        centers = [abs(c["center_error_deg"]) for c in matched]
        fwhms = [abs(c["fwhm_error_deg"]) for c in matched]
        areas = [abs(c["area_error_rel"]) for c in matched]
        group_areas = [abs(g["group_area_error_rel"]) for r in group
                       for g in r["groups"] if g["group_area_error_rel"] is not None]
        rp = [r["Rp_truth"] for r in group if r.get("Rp_truth") is not None]
        rmse = [r["RMSE_truth"] for r in group if r.get("RMSE_truth") is not None]
        table.append({
            key: name,
            "n_cases": len(group),
            "n_groups": groups,
            "n_false_split_groups": sum(r["n_false_split_groups"] for r in group),
            "false_split_rate": (sum(r["n_false_split_groups"] for r in group) / groups
                                 if groups else None),
            "n_missed_components": sum(r["n_missed_components"] for r in group),
            "miss_rate": (sum(r["n_missed_components"] for r in group) / groups
                          if groups else None),
            "n_merged_components": sum(r["n_merged_components"] for r in group),
            "n_false_positives": sum(r["n_false_positives"] for r in group),
            "n_ambiguous_found": sum(r["n_ambiguous_found"] for r in group),
            "n_ambiguous_all_found": sum(r["n_ambiguous_all_found"] for r in group),
            "n_truth_components": sum(r["n_truth_components"] for r in group),
            "n_found_components": sum(r["n_found_components"] for r in group),
            "center_error_max_deg": max(centers) if centers else None,
            "center_error_median_deg": float(np.median(centers)) if centers else None,
            "fwhm_error_max_deg": max(fwhms) if fwhms else None,
            "fwhm_error_median_deg": float(np.median(fwhms)) if fwhms else None,
            "area_error_max_rel": max(areas) if areas else None,
            "area_error_median_rel": float(np.median(areas)) if areas else None,
            "group_area_error_max_rel": max(group_areas) if group_areas else None,
            "group_area_error_median_rel": (float(np.median(group_areas))
                                            if group_areas else None),
            "Rp_truth_median": float(np.median(rp)) if rp else None,
            "RMSE_truth_median": float(np.median(rmse)) if rmse else None,
            "grid_mismatches": sum(0 if r["grid_match"] else 1 for r in group),
            "residual_identity_max": max(r["residual_identity_error"] for r in group),
            "total_seconds": sum(r.get("seconds", 0.0) for r in group),
        })
    return table


def table_to_markdown(table: list, key: str, title: str) -> str:
    """Сводная таблица в Markdown."""
    columns = [
        (key, "признак"),
        ("n_cases", "случаев"),
        ("n_groups", "групп"),
        ("n_false_split_groups", "ложн. разделений"),
        ("n_missed_components", "пропущено компонент"),
        ("n_merged_components", "слито компонент"),
        ("n_false_positives", "ложных обнаружений"),
        ("n_ambiguous_found", "неоднозначных (сопоставл.)"),
        ("n_ambiguous_all_found", "неоднозначных (все найд.)"),
        ("center_error_median_deg", "центр, медиана, °"),
        ("center_error_max_deg", "центр, макс, °"),
        ("fwhm_error_median_deg", "FWHM, медиана, °"),
        ("fwhm_error_max_deg", "FWHM, макс, °"),
        ("area_error_median_rel", "площадь, медиана, %"),
        ("area_error_max_rel", "площадь, макс, %"),
        ("group_area_error_median_rel", "сумм. площадь, медиана, %"),
        ("Rp_truth_median", "Rp(истина)"),
        ("RMSE_truth_median", "RMSE(истина)"),
        ("total_seconds", "с, всего"),
    ]
    lines = ["### " + title, "",
             "| " + " | ".join(c[1] for c in columns) + " |",
             "|" + "---|" * len(columns)]
    for row in table:
        cells = []
        for name, _ in columns:
            value = row.get(name)
            if value is None:
                cells.append("—")
            elif isinstance(value, float):
                cells.append(("%.6g" % value) if abs(value) < 1e-3
                             else ("%.4g" % value))
            else:
                cells.append(str(value))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Минимальные примеры
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Главный сценарий
# ---------------------------------------------------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=os.path.join(ROOT, "build", "core",
                                                          "xrd-core"))
    parser.add_argument("--set-dir", default=os.path.join(ROOT, "acceptance",
                                                           "full_curve_ext"))
    parser.add_argument("--label", default="base")
    parser.add_argument("--config", default="base", choices=["base", "tuned"])
    parser.add_argument("--cases", default="", help="подмножество имён через запятую")
    parser.add_argument("--stability", default="ci",
                        help="подмножество для проверки устойчивости "
                             "(префикс через запятую либо all)")
    parser.add_argument("--no-stability", action="store_true")
    parser.add_argument("--extra-arg", action="append", default=[],
                        help="дополнительный флаг ядра (можно указать несколько раз)")
    parser.add_argument("--keep-arrays", action="store_true",
                        help="сохранять полные отчёты ядра и CSV массивов "
                             "в каталоге результатов")
    parser.add_argument("--out", default="")
    arguments = parser.parse_args()

    if not os.path.exists(arguments.binary):
        raise SystemExit("не найден исполняемый файл ядра: " + arguments.binary)

    set_dir = os.path.abspath(arguments.set_dir)
    profiles_dir = os.path.join(set_dir, "profiles")
    out_dir = os.path.abspath(arguments.out or os.path.join(
        set_dir, "results", "%s_%s" % (arguments.label, arguments.config)))
    cases_dir = os.path.join(out_dir, "cases")
    work_dir = os.path.join(out_dir, "_work")
    for path in (out_dir, cases_dir, work_dir):
        os.makedirs(path, exist_ok=True)

    wanted = set(name.strip() for name in arguments.cases.split(",")
                 if name.strip())
    rows = []
    commands = {}
    total_start = time.perf_counter()
    names = sorted(name[:-len("_truth.json")] for name in
                   os.listdir(profiles_dir) if name.endswith("_truth.json"))
    for name in names:
        if wanted and name not in wanted:
            continue
        with open(os.path.join(profiles_dir, name + "_truth.json"),
                  encoding="utf-8") as stream:
            case = json.load(stream)
        profile = os.path.join(profiles_dir, name + ".txt")
        # Полный отчёт ядра (с массивами) и CSV массивов — во временный
        # каталог: в репозитории они не нужны, а объём велик. Компактная
        # сводка по случаю остаётся в cases/.
        out_json = os.path.join(work_dir, name + ".json")
        out_csv = os.path.join(work_dir, name + "_arrays.csv")
        report, elapsed, command, error = run_core(
            arguments.binary, profile, out_json, out_csv, case, arguments.config,
            arguments.extra_arg)
        commands[name] = {"command": " ".join(command), "seconds": elapsed}
        if report is None:
            print("ошибка прогона %s: %s" % (name, error), file=sys.stderr)
            continue
        evaluated = evaluate_case(case, report)
        evaluated["seconds"] = elapsed
        evaluated["command"] = " ".join(command)
        rows.append(evaluated)
        with open(os.path.join(cases_dir, name + "_metrics.json"), "w",
                  encoding="utf-8") as stream:
            json.dump(evaluated, stream, ensure_ascii=False, indent=2)
        if arguments.keep_arrays:
            import shutil
            shutil.copyfile(out_json, os.path.join(cases_dir, name + ".json"))
            shutil.copyfile(out_csv,
                            os.path.join(cases_dir, name + "_arrays.csv"))
        print("  %-28s найдено %d (истина %d), пропущено %d, ложных разд. %d" % (
            name, evaluated["n_found_components"],
            evaluated["n_truth_components"], evaluated["n_missed_components"],
            evaluated["n_false_split_groups"]))
    total_seconds = time.perf_counter() - total_start

    stability = []
    if not arguments.no_stability:
        subset = arguments.stability
        for name in names:
            if wanted and name not in wanted:
                continue
            if subset != "all" and not any(name.startswith(prefix)
                                           for prefix in subset.split(",")):
                continue
            with open(os.path.join(profiles_dir, name + "_truth.json"),
                      encoding="utf-8") as stream:
                case = json.load(stream)
            profile = os.path.join(profiles_dir, name + ".txt")
            variants = stability_variants(case, work_dir)
            variants[0]["profile"] = profile
            stability.append(stability_of(case, variants, arguments.binary,
                                          work_dir, arguments.config))
            print("  устойчивость: %s, состав %s" % (
                name, stability[-1].get("n_found_variants")))

    summary = {
        "label": arguments.label,
        "config": arguments.config,
        "binary": os.path.relpath(arguments.binary, ROOT),
        "n_cases": len(rows),
        "total_seconds": total_seconds,
        "mean_seconds": total_seconds / len(rows) if rows else None,
        "by_regime": aggregate(rows, "regime"),
        "by_signal_type": aggregate(rows, "signal_type"),
        "by_split": aggregate(rows, "split"),
    }
    groups = sum(r["n_groups"] for r in rows)
    matched = [c for r in rows for c in r["components"] if c["matched"]]
    centers = [abs(c["center_error_deg"]) for c in matched]
    fwhms = [abs(c["fwhm_error_deg"]) for c in matched]
    areas = [abs(c["area_error_rel"]) for c in matched]
    group_areas = [abs(g["group_area_error_rel"]) for r in rows
                   for g in r["groups"] if g["group_area_error_rel"] is not None]
    rp = [r["Rp_truth"] for r in rows if r.get("Rp_truth") is not None]
    overall = {
        "n_cases": len(rows),
        "n_groups": groups,
        "n_truth_components": sum(r["n_truth_components"] for r in rows),
        "n_found_components": sum(r["n_found_components"] for r in rows),
        "n_false_split_groups": sum(r["n_false_split_groups"] for r in rows),
        "n_missed_components": sum(r["n_missed_components"] for r in rows),
        "n_merged_components": sum(r["n_merged_components"] for r in rows),
        "n_false_positives": sum(r["n_false_positives"] for r in rows),
        "n_ambiguous_found": sum(r["n_ambiguous_found"] for r in rows),
        "n_ambiguous_all_found": sum(r["n_ambiguous_all_found"] for r in rows),
        "center_error_max_deg": max(centers) if centers else None,
        "center_error_median_deg": float(np.median(centers)) if centers else None,
        "fwhm_error_max_deg": max(fwhms) if fwhms else None,
        "fwhm_error_median_deg": float(np.median(fwhms)) if fwhms else None,
        "area_error_max_rel": max(areas) if areas else None,
        "area_error_median_rel": float(np.median(areas)) if areas else None,
        "group_area_error_max_rel": max(group_areas) if group_areas else None,
        "group_area_error_median_rel": (float(np.median(group_areas))
                                        if group_areas else None),
        "Rp_truth_median": float(np.median(rp)) if rp else None,
        "grid_mismatches": sum(0 if r["grid_match"] else 1 for r in rows),
        "residual_identity_max": max(r["residual_identity_error"] for r in rows),
        "total_seconds": total_seconds,
        "mean_seconds": total_seconds / len(rows) if rows else None,
    }
    summary["overall"] = overall

    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8") as stream:
        json.dump(summary, stream, ensure_ascii=False, indent=2)
    if stability:
        with open(os.path.join(out_dir, "stability.json"), "w",
                  encoding="utf-8") as stream:
            json.dump(stability, stream, ensure_ascii=False, indent=2)

    with open(os.path.join(out_dir, "summary.csv"), "w", encoding="utf-8") as stream:
        stream.write("scope,name,n_cases,n_groups,n_truth_components,"
                     "n_found_components,n_false_split_groups,"
                     "n_missed_components,n_merged_components,"
                     "n_false_positives,n_ambiguous_found,n_ambiguous_all_found,"
                     "center_error_median_deg,center_error_max_deg,"
                     "fwhm_error_median_deg,fwhm_error_max_deg,"
                     "area_error_median_rel,area_error_max_rel,"
                     "group_area_error_median_rel,Rp_truth_median,"
                     "total_seconds\n")
        for scope, table in (("regime", summary["by_regime"]),
                             ("signal_type", summary["by_signal_type"]),
                             ("split", summary["by_split"])):
            for row in table:
                key = list(row.keys())[0]
                stream.write("%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n" % (
                    scope, row[key], row["n_cases"], row["n_groups"],
                    row["n_truth_components"], row["n_found_components"],
                    row["n_false_split_groups"], row["n_missed_components"],
                    row["n_merged_components"], row["n_false_positives"],
                    row["n_ambiguous_found"], row["n_ambiguous_all_found"],
                    row["center_error_median_deg"],
                    row["center_error_max_deg"], row["fwhm_error_median_deg"],
                    row["fwhm_error_max_deg"], row["area_error_median_rel"],
                    row["area_error_max_rel"], row["group_area_error_median_rel"],
                    row["Rp_truth_median"], row["total_seconds"]))

    markdown = ["# Свод оценки: %s (%s)" % (arguments.label, arguments.config), "",
                "Случаев: %d, время %.2f с (в среднем %.3f с на случай)." % (
                    len(rows), total_seconds,
                    total_seconds / len(rows) if rows else 0.0), "",
                table_to_markdown([overall], "n_cases", "Итого"),
                table_to_markdown(summary["by_regime"], "regime",
                                  "По режимам разрешения"),
                table_to_markdown(summary["by_signal_type"], "signal_type",
                                  "По типам сигнала"),
                table_to_markdown(summary["by_split"], "split",
                                  "По частям набора (tune / holdout)")]
    with open(os.path.join(out_dir, "summary.md"), "w", encoding="utf-8") as stream:
        stream.write("\n".join(markdown))

    # Минимальные примеры для исполнителя B собираются отдельным
    # скриптом: он дополнительно проверяет воспроизводимость каждого
    # примера повторным прогоном ядра.
    print("минимальные примеры: запустите make_minimal_examples.py --label %s --config %s"
          % (arguments.label, arguments.config))
    print("итого: %d случаев, %.2f с" % (len(rows), total_seconds))
    return 0


if __name__ == "__main__":
    sys.exit(main())
