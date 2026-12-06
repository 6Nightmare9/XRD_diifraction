#!/usr/bin/env python3
"""Необъяснённые линии активной модели: повторный разбор остатка.

Скрипт читает отчёт уточнения (refine_*.json) и перечисляет линии, которые
остаток активной модели не объяснил: локальные максимумы остатка выше 10 %
максимума остатка, не ближе 0,3° друг к другу.

Запуск:
    python3 acceptance/lattice/analyze_residual.py \
        --refine acceptance/lattice/srw_search/steps/refine_step2.json
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from run_srw_search import residual_peaks  # noqa: E402


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--refine", required=True, help="отчёт уточнения (JSON)")
    parser.add_argument("--out", default="", help="куда записать результат (JSON)")
    args = parser.parse_args(argv)
    with open(args.refine, encoding="utf-8") as stream:
        report = json.load(stream)
    peaks = residual_peaks(report)
    residual = report.get("residual") or []
    ordered = sorted(abs(value) for value in residual)
    median = ordered[len(ordered) // 2] if ordered else 0.0
    result = {
        "refine_file": args.refine,
        "criterion": "локальный максимум остатка не меньше max(20 % от максимума "
                     "остатка, 5 × медианный |остаток|); шаг по 2θ ≥ 0,3°",
        "median_abs_residual": median,
        "rwp": (report.get("metrics") or {}).get("Rwp"),
        "n_unexplained": len(peaks),
        "peaks": peaks,
    }
    if args.out:
        with open(args.out, "w", encoding="utf-8") as stream:
            json.dump(result, stream, ensure_ascii=False, indent=1)
    print("Rwp = %s" % result["rwp"])
    print("Необъяснённых линий: %d" % len(peaks))
    for peak in peaks:
        print("  2θ = %8.3f   остаток = %+8.1f" % (peak["two_theta_deg"], peak["residual"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
