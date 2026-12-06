#!/usr/bin/env python3
"""Уровень ГРУПП: разделяются ли слипшиеся пики и не делится ли одиночный.

Глобальная подгонка кривой по умолчанию не меняется (безопасное поведение),
поэтому разложение проверяется на уровне наблюдаемых групп: сколько групп
описано двумя компонентами, где истина говорит об одной, и наоборот.

Использование:
    python3 tools/group_level_check.py --binary build/core/xrd-core
"""

import argparse
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SET = os.path.join(ROOT, "acceptance", "full_curve_ext")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=os.path.join(ROOT, "build", "core", "xrd-core"))
    parser.add_argument("--set-dir", default=SET)
    parser.add_argument("--out", default="")
    parser.add_argument("--min-snr", type=float, default=0.0,
                        help="порог сигнал/шум для детекции группы (0 — как в ядре)")
    parser.add_argument("--tag", default="")
    args = parser.parse_args()

    profiles = os.path.join(args.set_dir, "profiles")
    out_path = args.out or os.path.join(
        args.set_dir, "group_level_summary%s.json" % (("_snr%s" % args.tag) if args.tag else ""))
    rows = []
    names = sorted(n[:-len("_truth.json")] for n in os.listdir(profiles) if n.endswith("_truth.json"))
    for name in names:
        with open(os.path.join(profiles, name + "_truth.json"), encoding="utf-8") as stream:
            truth = json.load(stream)
        report_path = "/tmp/_gl_%s.json" % name
        command = "%s curve --input %s --mode empirical --group-details --out %s" % (
            args.binary, os.path.join(profiles, name + ".txt"), report_path)
        if args.min_snr > 0.0:
            command += " --model-min-snr %.6f" % args.min_snr
        os.system(command + " > /dev/null 2>&1")
        if not os.path.exists(report_path):
            rows.append({"case": name, "error": "ядро не дало отчёт"})
            continue
        with open(report_path, encoding="utf-8") as stream:
            report = json.load(stream)
        groups = report.get("groups", []) or []
        peaks = truth.get("peaks", []) or []
        ids = truth.get("group_id") or []
        truth_groups = {}
        for index, peak in enumerate(peaks):
            key = ids[index] if index < len(ids) else index
            truth_groups.setdefault(key, []).append(peak)
        n_truth = len(truth_groups)
        n_components = sum(len(g.get("components") or []) for g in groups)
        n_extended = sum(1 for g in groups if g.get("chosen_model") == "extended")
        n_ambiguous = sum(1 for g in groups if g.get("ambiguous"))
        n_single = sum(1 for g in groups if len(g.get("components") or []) == 1)
        n_double = sum(1 for g in groups if len(g.get("components") or []) == 2)
        # Сопоставление по истинным группам: сколько компонент ядро дало
        # на каждую истинную группу.
        correct_split = 0
        missed_split = 0
        false_split = 0
        for key, members in truth_groups.items():
            centers = [float(p["two_theta"]) for p in members]
            lo = min(centers) - 0.08
            hi = max(centers) + 0.08
            inside = [g for g in groups if lo <= float(g["two_theta_deg"]) <= hi]
            found = sum(len(g.get("components") or []) for g in inside)
            if len(members) >= 2 and found >= 2:
                correct_split += 1
            elif len(members) >= 2 and found == 1:
                missed_split += 1
            elif len(members) == 1 and found >= 2:
                false_split += 1
        rows.append({"case": name, "n_truth_groups": n_truth,
                     "n_groups": len(groups), "n_components": n_components,
                     "n_single": n_single, "n_double": n_double,
                     "n_extended": n_extended, "n_ambiguous": n_ambiguous,
                     "correct_split": correct_split, "missed_split": missed_split,
                     "false_split": false_split})

    total = {
        "cases": len(rows),
        "truth_components": sum(r.get("n_truth_groups", 0) for r in rows),
        "found_components": sum(r.get("n_components", 0) for r in rows),
        "groups": sum(r.get("n_groups", 0) for r in rows),
        "groups_with_two_components": sum(r.get("n_double", 0) for r in rows),
        "groups_with_one_component": sum(r.get("n_single", 0) for r in rows),
        "extended_models": sum(r.get("n_extended", 0) for r in rows),
        "ambiguous_groups": sum(r.get("n_ambiguous", 0) for r in rows),
        "correct_splits": sum(r.get("correct_split", 0) for r in rows),
        "missed_splits": sum(r.get("missed_split", 0) for r in rows),
        "false_splits": sum(r.get("false_split", 0) for r in rows),
    }
    summary = {"total": total, "cases": rows}
    with open(out_path, "w", encoding="utf-8") as stream:
        json.dump(summary, stream, ensure_ascii=False, indent=1)
    print(json.dumps(total, ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
