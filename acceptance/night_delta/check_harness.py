#!/usr/bin/env python3
"""Проверка оснастки: xrd_refine_cli должен дать тот же результат, что xrd-core refine."""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import harness
import numpy as np

x, y, _ = harness.read_profile_csv(harness.WORK / "profile.csv")
_, bg, _ = harness.read_background_json(harness.WORK / "background_poly8.json")
ref = json.loads((harness.REFERENCE / "refine_mono_refined_cell.json").read_text(encoding="utf-8"))
print("bg maxdiff vs refine json: %.3e" % np.max(np.abs(np.array(bg) - np.array(ref["background_intensity"]))))

cfg = {"method": "le_bail", "weights_scheme": "unit", "refine_cell": "1"}
spectrum = [{"wavelength_A": 1.54184, "intensity_ratio": 1.0, "role": "primary"}]
res = harness.run_experiment(harness.ROOT / "build" / "core" / "engine" / "xrd_refine_cli",
                             cfg, x, y, bg, spectrum, "baseline_check")
print("Rwp xrd_refine_cli =", res["scalars"].get("Rwp"), " vs xrd-core refine =", ref["metrics"]["Rwp"])
print("parameters:", res["parameters"])
for ph in res["phases"]:
    print("phase", ph)
model = np.array(res["model"]); resid = np.array(res["residual"])
print("model maxdiff vs json: %.3e" % np.max(np.abs(model - np.array(ref["calculated_intensity"]))))
print("residual maxdiff vs json: %.3e" % np.max(np.abs(resid - np.array(ref["residual"]))))
print("n reflections:", len(res["reflections"]))
