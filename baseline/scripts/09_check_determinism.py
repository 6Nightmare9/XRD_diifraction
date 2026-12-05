#!/usr/bin/env python3
"""Проверка повторяемости (детерминированности) Python-конвейера.

Сравниваются эталонный результат уточнения
(baseline/runs/demo_mix_70_30/refine) и результат того же расчёта,
выполненного во время замеров времени (baseline/probes/determinism/) —
это независимый повторный запуск того же CLI на тех же данных, сохранённый
как свидетельство.
    .venv/bin/python baseline/scripts/09_check_determinism.py
"""

from __future__ import annotations

import glob
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

KEYS = ["status", "converged", "method", "n_iterations", "n_function_evaluations",
        "objective_chi2", "zero_shift_deg", "weights_scheme",
        "n_observations", "n_independent_parameters"]
FACTORS = ["Rwp", "Rp", "Rexp", "GOF", "chi2", "chi2_red"]


def load(pattern: str) -> dict:
    paths = sorted(glob.glob(str(ROOT / pattern), recursive=True))
    if not paths:
        raise FileNotFoundError(f"не найдено: {pattern}")
    return json.loads(Path(paths[0]).read_text(encoding="utf-8"))


def main() -> int:
    reference = load("baseline/runs/demo_mix_70_30/refine/*/refinement.json")
    repeat = load("baseline/probes/determinism/refine_run1_refinement.json")

    problems = []
    lines = []
    lines.append("Повторяемость Python-конвейера xrdtoolkit")
    lines.append("=" * 72)
    lines.append("эталон : baseline/runs/demo_mix_70_30/refine/*/refinement.json")
    lines.append("повтор : baseline/probes/determinism/refine_run1_refinement.json")
    lines.append("")
    for key in KEYS:
        same = reference.get(key) == repeat.get(key)
        lines.append(f"  {key:26s} {reference.get(key)!r}  ->  {'совпадает' if same else 'РАСХОЖДЕНИЕ'}")
        if not same:
            problems.append(key)
    for key in FACTORS:
        a = reference["r_factors"].get(key)
        b = repeat["r_factors"].get(key)
        same = (a is None and b is None) or (
            a is not None and b is not None and abs(a - b) <= 1e-12 * max(1.0, abs(a)))
        lines.append(f"  r_factors.{key:18s} {a!r}  ->  {'совпадает' if same else 'РАСХОЖДЕНИЕ'}")
        if not same:
            problems.append(key)

    cells_ref = {p["phase_id"]: p["cell"]["a"] for p in reference["phases"]}
    cells_rep = {p["phase_id"]: p["cell"]["a"] for p in repeat["phases"]}
    same = cells_ref == cells_rep
    lines.append(f"  уточнённые ячейки a        {cells_ref}  ->  {'совпадает' if same else 'РАСХОЖДЕНИЕ'}")
    if not same:
        problems.append("cells")

    lines.append("")
    lines.append("ИТОГ: " + ("расчёты воспроизводимы до последнего разряда"
                           if not problems else f"расхождения: {problems}"))
    text = chr(10).join(lines)
    print(text)
    log = ROOT / "baseline" / "logs" / "determinism.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_text(text + chr(10), encoding="utf-8")
    return 0 if not problems else 1


if __name__ == "__main__":
    sys.exit(main())
