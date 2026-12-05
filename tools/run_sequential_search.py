#!/usr/bin/env python3
"""Последовательный подбор фаз по правилу остановки ядра.

Скрипт повторяет маршрут окна: на каждом шаге ядро оценивает оставшихся
кандидатов при текущем активном наборе (команда xrd-core rank), решение
принимает ядро же (поле decision), принятая фаза добавляется в активный
набор, все принятые фазы уточняются совместно (команда xrd-core refine),
остальные кандидаты оцениваются заново.

Запуск:

    python3 tools/run_sequential_search.py --binary build/core/xrd-core \\
        --input data/measurements/<файл>.mdi --candidates work/pool.json \\
        --out-dir work/srw

Каждый шаг и заключительное состояние записываются в JSON-отчёт
<out-dir>/sequential_search.json; в stdout печатается таблица шагов.
"""

import argparse
import json
import os
import subprocess
import sys


def run(command):
    """Выполняет команду и возвращает её запись (код возврата и вывод)."""
    completed = subprocess.run(command, capture_output=True, text=True)
    return {
        "command": " ".join(command),
        "returncode": completed.returncode,
        "stdout_tail": completed.stdout[-2000:],
        "stderr_tail": completed.stderr[-2000:],
    }


def load_phases(path):
    """Читает список фаз из JSON модели."""
    with open(path, encoding="utf-8") as stream:
        return json.load(stream).get("phases") or []


def write_phases(path, phases):
    """Записывает список фаз в JSON модели."""
    with open(path, "w", encoding="utf-8") as stream:
        json.dump({"phases": phases}, stream, ensure_ascii=False, indent=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--binary", required=True, help="путь к xrd-core")
    parser.add_argument("--input", required=True, help="файл измерения")
    parser.add_argument("--candidates", required=True, help="JSON со списком кандидатов")
    parser.add_argument("--out-dir", required=True, help="каталог для отчётов")
    parser.add_argument("--max-steps", type=int, default=5,
                        help="максимум шагов подбора")
    parser.add_argument("--background-method", default="polynomial")
    parser.add_argument("--background-mode", default="model",
                        help="режим фона при пробной подгонке: model (как в окне) "
                             "или subtract")
    parser.add_argument("--background-degree", type=int, default=8)
    parser.add_argument("--weights", default="unit")
    parser.add_argument("--method", default="le_bail")
    parser.add_argument("--doublet", action="store_true",
                        help="оценивать и уточнять в режиме дублета")
    parser.add_argument("--ratio", type=float, default=0.5)
    parser.add_argument("--mask-from", type=float, default=None)
    parser.add_argument("--mask-to", type=float, default=None)
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    pool = load_phases(args.candidates)
    active = []
    remaining = list(pool)
    steps = []

    common = ["--background-method", args.background_method,
              "--background-degree", str(args.background_degree),
              "--weights", args.weights]
    # Режим фона при ПРОБНОЙ подгонке задаётся отдельно: команда refine всегда
    # считает с фоном в модели, и чтобы Rwp пробной подгонки и Rwp уточнения
    # были в одной шкале (как в окне), нужен режим model.
    rank_common = common + ["--background-mode", args.background_mode]
    if args.doublet:
        common += ["--doublet", "--ratio", str(args.ratio)]
    if args.mask_from is not None:
        common += ["--mask-from", str(args.mask_from)]
    if args.mask_to is not None:
        common += ["--mask-to", str(args.mask_to)]

    def refine(tag):
        """Совместное уточнение активного набора."""
        phases_path = os.path.join(args.out_dir, "active_%s.json" % tag)
        out_path = os.path.join(args.out_dir, "refine_%s.json" % tag)
        write_phases(phases_path, active)
        command = [args.binary, "refine", "--input", args.input,
                   "--phases", phases_path, "--out", out_path,
                   "--method", args.method] + common
        record = run(command)
        data = {}
        if os.path.exists(out_path):
            with open(out_path, encoding="utf-8") as stream:
                data = json.load(stream)
        return record, data

    def rank(tag):
        """Оценка оставшихся кандидатов при текущем активном наборе."""
        candidates_path = os.path.join(args.out_dir, "candidates_%s.json" % tag)
        active_path = os.path.join(args.out_dir, "active_set_%s.json" % tag)
        out_path = os.path.join(args.out_dir, "rank_%s.json" % tag)
        write_phases(candidates_path, remaining)
        command = [args.binary, "rank", "--input", args.input,
                   "--candidates", candidates_path, "--out", out_path]
        if active:
            write_phases(active_path, active)
            command += ["--active", active_path]
        command += rank_common
        record = run(command)
        data = {}
        if os.path.exists(out_path):
            with open(out_path, encoding="utf-8") as stream:
                data = json.load(stream)
        return record, data

    # --- шаг 0: исходная модель и оценка всех кандидатов ---
    record, data = rank("step0")
    steps.append({
        "step": 0,
        "title": "Шаг 0: исходная модель (фон без фаз) и оценка всех кандидатов",
        "active_before": [],
        "command": record["command"],
        "stop_rule": data.get("stop_rule"),
        "spectrum": data.get("spectrum"),
        "candidates": data.get("candidates"),
    })

    # --- шаги 1..N: добавление фазы, совместное уточнение, переоценка ---
    #
    # Порядок шага: решение принимается по оценке кандидатов ПРИ ТЕКУЩЕМ
    # активном наборе; принятая фаза добавляется, все принятые фазы
    # уточняются совместно, а оставшиеся кандидаты оцениваются заново —
    # уже под новым набором (это и есть переоценка шага N+1).
    rank_record, rank_data = record, data
    for index in range(1, args.max_steps + 1):
        candidates = rank_data.get("candidates") or []
        recommended = [item for item in candidates if item.get("decision") == "recommended"]
        if not recommended:
            steps.append({
                "step": index,
                "title": "Шаг %d: подбор остановлен" % index,
                "active_before": [phase["phase_id"] for phase in active],
                "command": rank_record["command"],
                "stop_rule": rank_data.get("stop_rule"),
                "candidates": candidates,
                "chosen_phase": None,
                "stop_reason": (rank_data.get("stop_rule") or {}).get("reason"),
            })
            break
        best = max(recommended, key=lambda item: item["trial"]["delta_rwp_percent_points"])
        ambiguous = [item for item in candidates
                     if item.get("ambiguous_with") == best["phase_id"]]
        chosen = next(phase for phase in remaining
                      if phase["phase_id"] == best["phase_id"])
        active.append(chosen)
        remaining.remove(chosen)
        refine_record, refine_data = refine("step%d" % index)
        metrics = refine_data.get("metrics") or {}
        steps.append({
            "step": index,
            "title": "Шаг %d: добавление фазы %s" % (index, best["phase_id"]),
            "active_before": [phase["phase_id"] for phase in active[:-1]],
            "active_after": [phase["phase_id"] for phase in active],
            "rank_command": rank_record["command"],
            "refine_command": refine_record["command"],
            "chosen_phase": best["phase_id"],
            "chosen_name": best.get("name"),
            "chosen_source": best.get("source"),
            "decision": best.get("decision"),
            "decision_reason": best.get("decision_reason"),
            "ambiguous_with": [item["phase_id"] for item in ambiguous],
            "trial": best.get("trial"),
            "counters": {
                "n_expected_lines": best["trial"].get("n_expected_lines"),
                "n_expected_strong_lines": best["trial"].get("n_expected_strong_lines"),
                "n_matched": best["trial"].get("n_matched"),
                "n_exclusive": best["trial"].get("n_exclusive"),
                "n_unmatched_ref": best["trial"].get("n_unmatched_ref"),
                "n_unmatched_obs": best["trial"].get("n_unmatched_obs"),
            },
            "rwp_after": metrics.get("Rwp"),
            "metrics": metrics,
            "cells": refine_data.get("cells"),
            "stop_rule": rank_data.get("stop_rule"),
            "candidates": candidates,
        })
        # Переоценка оставшихся кандидатов под новым активным набором.
        rank_record, rank_data = rank("step%d" % index)

    report = {
        "input": args.input,
        "candidates": args.candidates,
        "doublet": args.doublet,
        "ratio": args.ratio,
        "steps": steps,
        "active_phase_ids": [phase["phase_id"] for phase in active],
        "active_phases": active,
    }
    out_path = os.path.join(args.out_dir, "sequential_search.json")
    with open(out_path, "w", encoding="utf-8") as stream:
        json.dump(report, stream, ensure_ascii=False, indent=1)

    print("Шаги последовательного подбора:")
    for step in steps:
        if step.get("chosen_phase"):
            trial = step.get("trial") or {}
            print("  шаг %d: +%s  ΔRwp = %.3f п.п.  Rwp после = %.5f  "
                  "уникальных линий = %d" % (
                      step["step"], step["chosen_phase"],
                      trial.get("delta_rwp_percent_points", 0.0),
                      step.get("rwp_after") or 0.0,
                      trial.get("n_exclusive", 0)))
        elif step.get("stop_reason"):
            print("  шаг %d: подбор остановлен — %s" % (step["step"], step["stop_reason"]))
    print("Активный набор: %s" % ", ".join(report["active_phase_ids"]))
    print("Отчёт: %s" % out_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
