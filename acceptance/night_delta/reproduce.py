#!/usr/bin/env python3
"""Шаг 1: воспроизведение исходного расчёта SrW N5 и сверка с эталоном.

Что делает:
  1. Считает SHA-256 исходного файла измерения (файл только читается).
  2. Пересобирает список фаз из acceptance/radiation_sequential/sequential_search_mono.json
     (тот же источник, что и tools/make_srw_summary.py) в work/phases.json.
  3. Прогоняет ядром четыре уточнения, как в эталоне:
         mono_fixed, mono_refined_cell, doublet_fixed, doublet_refined_cell.
  4. Сравнивает каждый прогон с acceptance/srw_n5_final/*.json: Rwp, SSE, массивы
     (наблюдение, фон, расчёт, остаток), число свободных параметров, решётки.

Запуск:
    python3 acceptance/night_delta/reproduce.py [--binary build/core/xrd-core]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
WORK = HERE / "work"          # промежуточные файлы прогонов (в репозиторий не попадают)
REPORTS = HERE / "reports"    # сводные отчёты в JSON (в репозитории)
REFERENCE = ROOT / "acceptance" / "srw_n5_final"
MEASUREMENT = ROOT / "data" / "measurements" / "SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi"
SEQUENTIAL = ROOT / "acceptance" / "radiation_sequential" / "sequential_search_mono.json"

RUNS = [
    ("mono_fixed", []),
    ("mono_refined_cell", ["--refine-cell"]),
    ("doublet_fixed", ["--doublet"]),
    ("doublet_refined_cell", ["--doublet", "--refine-cell"]),
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def build_phases() -> Path:
    """Пересобирает phases.json в work/ (эталонный файл не меняется)."""
    sequence = json.loads(SEQUENTIAL.read_text(encoding="utf-8"))
    phases = sequence.get("active_phases", [])
    payload = {"phases": [{
        "phase_id": p["phase_id"],
        "name": p.get("name", p["phase_id"]),
        "source": p.get("source", ""),
        "system": p.get("system", "cubic"),
        "cell": p["cell"],
        "hkl": p["hkl"],
        "reference_intensities": p.get("reference_intensities", []),
    } for p in phases]}
    path = WORK / "phases.json"
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    return path


def run_core(binary: Path, arguments: list[str], out_json: Path) -> None:
    command = [str(binary)] + arguments + ["--out", str(out_json)]
    subprocess.run(command, check=True, capture_output=True, text=True)


def load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def compare(reference: Path, produced: Path) -> dict:
    """Сверка эталона и текущего прогона: числа и максимальные расхождения массивов."""
    a, b = load(reference), load(produced)
    def arr(raw, key):
        return np.asarray(raw[key], dtype=float)
    diffs = {
        "observed": float(np.max(np.abs(arr(a, "observed_intensity") - arr(b, "observed_intensity")))),
        "background": float(np.max(np.abs(arr(a, "background_intensity") - arr(b, "background_intensity")))),
        "calculated": float(np.max(np.abs(arr(a, "calculated_intensity") - arr(b, "calculated_intensity")))),
        "residual": float(np.max(np.abs(arr(a, "residual") - arr(b, "residual")))),
        "two_theta": float(np.max(np.abs(arr(a, "two_theta_deg") - arr(b, "two_theta_deg")))),
    }
    return {
        "reference": str(reference.relative_to(ROOT)),
        "produced": str(produced.relative_to(ROOT)),
        "Rwp_reference": a["metrics"]["Rwp"],
        "Rwp_produced": b["metrics"]["Rwp"],
        "Rp_reference": a["metrics"]["Rp"],
        "Rp_produced": b["metrics"]["Rp"],
        "SSE_reference": a["metrics"]["SSE"],
        "SSE_produced": b["metrics"]["SSE"],
        "n_observations_reference": a["n_observations"],
        "n_observations_produced": b["n_observations"],
        "n_independent_parameters_reference": a["n_independent_parameters"],
        "n_independent_parameters_produced": b["n_independent_parameters"],
        "optimizer_reference": {
            "status": a["optimizer"]["status"],
            "n_iterations": a["optimizer"]["n_iterations"],
            "n_function_evals": a["optimizer"]["n_function_evals"],
            "stop_reason": a["optimizer"]["stop_reason"],
        },
        "optimizer_produced": {
            "status": b["optimizer"]["status"],
            "n_iterations": b["optimizer"]["n_iterations"],
            "n_function_evals": b["optimizer"]["n_function_evals"],
            "stop_reason": b["optimizer"]["stop_reason"],
        },
        "cells_reference": [{k: c[k] for k in ("phase_id", "a", "b", "c", "status",
                                       "n_reflections", "n_refined_parameters")}
                           for c in a.get("cells", [])],
        "cells_produced": [{k: c[k] for k in ("phase_id", "a", "b", "c", "status",
                                       "n_reflections", "n_refined_parameters")}
                           for c in b.get("cells", [])],
        "max_abs_array_difference": diffs,
        "identical": bool(max(diffs.values()) == 0.0
                         and a["metrics"]["Rwp"] == b["metrics"]["Rwp"]),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=str(ROOT / "build" / "core" / "xrd-core"))
    args = parser.parse_args()
    binary = Path(args.binary).resolve()
    if not binary.is_file():
        print("не найден исполняемый файл ядра: %s" % binary, file=sys.stderr)
        return 2
    WORK.mkdir(parents=True, exist_ok=True)
    REPORTS.mkdir(parents=True, exist_ok=True)

    phases_path = build_phases()
    report = {
        "measurement": {
            "path": str(MEASUREMENT.relative_to(ROOT)),
            "sha256": sha256(MEASUREMENT),
            "size_bytes": MEASUREMENT.stat().st_size,
        },
        "binary": str(binary),
        "phases_source": str(SEQUENTIAL.relative_to(ROOT)),
        "phases_file": str(phases_path.relative_to(ROOT)),
        "phase_ids": [p["phase_id"] for p in load(phases_path)["phases"]],
        "commands": {},
        "runs": {},
    }

    for label, flags in RUNS:
        arguments = ["refine", "--input", str(MEASUREMENT), "--phases", str(phases_path),
                     "--method", "le_bail", "--weights", "unit"] + flags
        out_json = WORK / ("refine_%s.json" % label)
        run_core(binary, arguments, out_json)
        report["commands"][label] = " ".join(arguments)
        report["runs"][label] = compare(REFERENCE / ("refine_%s.json" % label), out_json)

    (REPORTS / "step1_reproduction.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    print("SHA-256 измерения: %s" % report["measurement"]["sha256"])
    for label, _ in RUNS:
        r = report["runs"][label]
        print("%-22s Rwp эталон=%.9f получено=%.9f идентично=%s" % (
            label, r["Rwp_reference"], r["Rwp_produced"], r["identical"]))
    print("отчёт: %s" % (REPORTS / "step1_reproduction.json").relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
