#!/usr/bin/env python3
"""Последовательный подбор фаз на SrW N5 по полной коллекции CIF.

Скрипт собирает пул кандидатов из ВСЕХ файлов data/cif/*.cif (нечитаемые
файлы отмечаются с причиной, а не молча пропускаются), прогоняет
tools/run_sequential_search.py и собирает сводку:

* таблица последовательности выбора (шаг → принятая фаза → ΔRwp → Rwp);
* сильнейшая альтернатива второй фазе;
* оставшиеся необъяснённые линии (пики остатка активной модели);
* время первого и повторного ранжирования.

Запуск:
    python3 acceptance/lattice/run_srw_search.py --binary build/core/xrd-core
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TOOL = os.path.join(ROOT, "tools", "run_sequential_search.py")
MEASUREMENT = os.path.join(
    ROOT, "data", "measurements",
    "SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi")


def build_pool(binary, cif_dir, out_dir):
    """Пул кандидатов из всей коллекции CIF; нечитаемые файлы — с причиной."""
    pool = []
    problems = []
    for name in sorted(os.listdir(cif_dir)):
        if not name.endswith(".cif"):
            continue
        cif_path = os.path.join(cif_dir, name)
        out_path = os.path.join(out_dir, "cif_%s.json" % name[:-4])
        command = [binary, "cif", "--input", cif_path, "--phases-out", out_path,
                   "--wavelength", "1.54184"]
        completed = subprocess.run(command, capture_output=True, text=True)
        if completed.returncode != 0 or not os.path.exists(out_path):
            problems.append({"file": name,
                             "reason": (completed.stderr or completed.stdout).strip()[-300:]})
            continue
        with open(out_path, encoding="utf-8") as stream:
            phases = json.load(stream).get("phases") or []
        if not phases:
            problems.append({"file": name, "reason": "ядро не вернуло ни одной фазы"})
            continue
        pool.extend(phases)
    return pool, problems


def residual_peaks(report, min_intensity_ratio=0.20, min_distance_deg=0.3):
    """Пики остатка активной модели: то, что модель не объяснила.

    Критерий: локальный максимум остатка, высота не меньше 10 % от максимума
    остатка, и не ближе чем min_distance_deg к соседнему пику. Порог 10 % —
    в несколько раз выше шума остатка, поэтому в список попадают реально
    необъяснённые линии, а не шум.
    """
    angles = report.get("two_theta_deg") or []
    residual = report.get("residual") or []
    if not angles:
        return []
    peak = max(abs(value) for value in residual) or 1.0
    # Порог — и доля от максимального остатка, и не менее пяти «тихих»
    # значений остатка: так в список не попадает шум подгонки.
    ordered = sorted(abs(value) for value in residual)
    median = ordered[len(ordered) // 2] if ordered else 0.0
    threshold = max(min_intensity_ratio * peak, 5.0 * median)
    found = []
    for index in range(1, len(residual) - 1):
        value = residual[index]
        if abs(value) < threshold:
            continue
        if abs(value) < abs(residual[index - 1]) or abs(value) < abs(residual[index + 1]):
            continue
        if found and angles[index] - found[-1]["two_theta_deg"] < min_distance_deg:
            if abs(value) > abs(found[-1]["residual"]):
                found[-1] = {"two_theta_deg": angles[index], "residual": value}
            continue
        found.append({"two_theta_deg": angles[index], "residual": value})
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--binary", default=os.path.join(ROOT, "build", "core", "xrd-core"))
    parser.add_argument("--out-dir", default=os.path.join(ROOT, "acceptance", "lattice",
                                                          "srw_search"))
    parser.add_argument("--doublet", action="store_true")
    parser.add_argument("--max-steps", type=int, default=5)
    args = parser.parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)

    pool, problems = build_pool(args.binary, os.path.join(ROOT, "data", "cif"), args.out_dir)
    pool_path = os.path.join(args.out_dir, "pool_all_cif.json")
    with open(pool_path, "w", encoding="utf-8") as stream:
        json.dump({"phases": pool}, stream, ensure_ascii=False, indent=1)

    command = [sys.executable, TOOL, "--binary", args.binary, "--input", MEASUREMENT,
               "--candidates", pool_path, "--out-dir", os.path.join(args.out_dir, "steps"),
               "--max-steps", str(args.max_steps)]
    if args.doublet:
        command += ["--doublet", "--ratio", "0.5"]
    completed = subprocess.run(command, capture_output=True, text=True)

    report_path = os.path.join(args.out_dir, "steps", "sequential_search.json")
    report = {}
    if os.path.exists(report_path):
        with open(report_path, encoding="utf-8") as stream:
            report = json.load(stream)

    steps = []
    for step in report.get("steps", []):
        trial = step.get("trial") or {}
        steps.append({
            "step": step.get("step"),
            "chosen_phase": step.get("chosen_phase"),
            "decision": step.get("decision"),
            "delta_rwp_percent_points": trial.get("delta_rwp_percent_points"),
            "n_exclusive": trial.get("n_exclusive"),
            "n_unmatched_ref": trial.get("n_unmatched_ref"),
            "n_unmatched_obs": trial.get("n_unmatched_obs"),
            "rwp_after": step.get("rwp_after"),
            "stop_reason": step.get("stop_reason"),
            "alternatives": step.get("alternatives"),
            "rank_duration_s": step.get("rank_duration_s"),
            "refine_duration_s": step.get("refine_duration_s"),
        })

    # Остаточные необъяснённые линии — по финальному уточнению активного набора.
    unexplained = []
    final_refine = os.path.join(args.out_dir, "steps", "refine_step%d.json" % len(steps))
    if not os.path.exists(final_refine):
        candidates = sorted(f for f in os.listdir(os.path.join(args.out_dir, "steps"))
                            if f.startswith("refine_step"))
        if candidates:
            final_refine = os.path.join(args.out_dir, "steps", candidates[-1])
    if os.path.exists(final_refine):
        with open(final_refine, encoding="utf-8") as stream:
            data = json.load(stream)
        unexplained = residual_peaks(data)

    summary = {
        "measurement": MEASUREMENT,
        "n_candidates": len(pool),
        "candidates_not_read": problems,
        "command": " ".join(command),
        "returncode": completed.returncode,
        "stdout": completed.stdout[-2000:],
        "timings": report.get("timings"),
        "active_phase_ids": report.get("active_phase_ids"),
        "steps": steps,
        "remaining_unexplained_peaks": unexplained,
        "final_refine_file": final_refine,
    }
    out_path = os.path.join(args.out_dir, "srw_search_summary.json")
    with open(out_path, "w", encoding="utf-8") as stream:
        json.dump(summary, stream, ensure_ascii=False, indent=1)
    print("Кандидатов: %d, не прочитано: %d" % (len(pool), len(problems)))
    print("Активный набор: %s" % report.get("active_phase_ids"))
    print("Сводка: %s" % out_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
