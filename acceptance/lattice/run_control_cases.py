#!/usr/bin/env python3
"""Прогон трёх контрольных случаев последовательного подбора фаз.

Для каждого случая собирается пул кандидатов из коллекции CIF, запускается
tools/run_sequential_search.py и собирается сводка: принятые фазы, их порядок,
решения по кандидатам, причины остановки и время ранжирования.

Запуск:
    python3 acceptance/lattice/run_control_cases.py --binary build/core/xrd-core
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TOOL = os.path.join(ROOT, "tools", "run_sequential_search.py")

POOLS = {
    # Однофазный образец с похожим ложным кандидатом: в пуле почти
    # неотличимая копия той же структуры (дубликат CIF). Две дистанции
    # сдвига заданы ЗАРАНЕЕ: «дальняя» копия различима по данным,
    # «ближняя» — нет (на неё срабатывает порог неразличимости).
    "single_with_twin": ["05_CoFe2O4_spinel", "TWIN:05_CoFe2O4_spinel:0.0008",
                          "44_MgO_periclase", "15_Co3O4_spinel"],
    "single_with_twin_near": ["05_CoFe2O4_spinel", "TWIN:05_CoFe2O4_spinel:0.0002",
                               "44_MgO_periclase", "15_Co3O4_spinel"],
    # Тот же образец без дубликата.
    "single_clean": ["05_CoFe2O4_spinel", "44_MgO_periclase", "15_Co3O4_spinel"],
    # Смесь с известной второй фазой.
    "mix_known_second": ["05_CoFe2O4_spinel", "44_MgO_periclase", "15_Co3O4_spinel"],
    # Смесь со слабой фазой и перекрытием линий.
    "mix_weak_overlap": ["05_CoFe2O4_spinel", "15_Co3O4_spinel", "44_MgO_periclase"],
}

TWIN_SHIFT_A = 0.0008   # почти неразличимая ячейка (0,01 % по a)

# Какой образец измеряется в каждом случае (по умолчанию — одноимённый).
MEASUREMENT_OF = {"single_with_twin_near": "single_with_twin"}


def phase_from_cif(binary, phase_id):
    cif_path = os.path.join(ROOT, "data", "cif", "%s.cif" % phase_id)
    out_path = cif_path + ".pool.json"
    command = [binary, "cif", "--input", cif_path, "--phases-out", out_path,
               "--wavelength", "1.5406"]
    completed = subprocess.run(command, capture_output=True, text=True)
    if completed.returncode != 0 or not os.path.exists(out_path):
        raise RuntimeError("не удалось прочитать CIF %s: %s" % (cif_path, completed.stderr[-200:]))
    with open(out_path, encoding="utf-8") as stream:
        phases = json.load(stream)["phases"]
    os.remove(out_path)
    if not phases:
        raise RuntimeError("ядро не вернуло ни одной фазы для %s" % cif_path)
    return phases[0]


def build_pool(binary, entries):
    """Собирает пул кандидатов; «TWIN:ID» — почти неотличимая копия фазы."""
    pool = []
    for entry in entries:
        if entry.startswith("TWIN:"):
            parts = entry.split(":")
            source = phase_from_cif(binary, parts[1])
            shift = float(parts[2]) if len(parts) > 2 else TWIN_SHIFT_A
            twin = json.loads(json.dumps(source))
            twin["phase_id"] = source["phase_id"] + "_TWIN"
            twin["name"] = (source.get("name") or source["phase_id"]) + \
                " (копия, a + %.4f Å)" % shift
            twin["cell"]["a"] = twin["cell"]["a"] + shift
            twin["cell"]["b"] = twin["cell"]["a"]
            twin["cell"]["c"] = twin["cell"]["a"]
            twin["source"] = source.get("source", "") + "#twin"
            pool.append(twin)
        else:
            pool.append(phase_from_cif(binary, entry))
    return pool


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--binary", default=os.path.join(ROOT, "build", "core", "xrd-core"))
    parser.add_argument("--cases-dir", default=os.path.join(ROOT, "acceptance", "lattice",
                                                           "control_cases"))
    parser.add_argument("--out-dir", default=os.path.join(ROOT, "acceptance", "lattice",
                                                          "control_runs"))
    args = parser.parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)

    summary = {}
    for case, entries in POOLS.items():
        pool = build_pool(args.binary, entries)
        pool_path = os.path.join(args.out_dir, "pool_%s.json" % case)
        with open(pool_path, "w", encoding="utf-8") as stream:
            json.dump({"phases": pool}, stream, ensure_ascii=False, indent=1)
        case_dir = os.path.join(args.out_dir, case)
        # Случай «ближнего» дубликата измеряет тот же образец, что и «дальний».
        measurement = MEASUREMENT_OF.get(case, case)
        command = [sys.executable, TOOL,
                   "--binary", args.binary,
                   "--input", os.path.join(args.cases_dir, "%s.xy" % measurement),
                   "--candidates", pool_path,
                   "--out-dir", case_dir,
                   "--max-steps", "4"]
        completed = subprocess.run(command, capture_output=True, text=True)
        report_path = os.path.join(case_dir, "sequential_search.json")
        report = {}
        if os.path.exists(report_path):
            with open(report_path, encoding="utf-8") as stream:
                report = json.load(stream)
        steps = []
        for step in report.get("steps", []):
            steps.append({
                "step": step.get("step"),
                "title": step.get("title"),
                "chosen_phase": step.get("chosen_phase"),
                "decision": step.get("decision"),
                "decision_reason": step.get("decision_reason"),
                "delta_rwp_percent_points": (step.get("trial") or {}).get("delta_rwp_percent_points"),
                "n_exclusive": (step.get("trial") or {}).get("n_exclusive"),
                "rwp_after": step.get("rwp_after"),
                "stop_reason": step.get("stop_reason"),
                "alternatives": step.get("alternatives"),
                "rank_duration_s": step.get("rank_duration_s"),
                "refine_duration_s": step.get("refine_duration_s"),
            })
        summary[case] = {
            "command": " ".join(command),
            "returncode": completed.returncode,
            "stdout": completed.stdout[-1500:],
            "stderr": completed.stderr[-600:],
            "timings": report.get("timings"),
            "active_phase_ids": report.get("active_phase_ids"),
            "steps": steps,
        }
        print("%-18s активный набор: %s" % (case, report.get("active_phase_ids")))

    out_path = os.path.join(args.out_dir, "control_cases_summary.json")
    with open(out_path, "w", encoding="utf-8") as stream:
        json.dump(summary, stream, ensure_ascii=False, indent=1)
    print("Сводка: %s" % out_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
