#!/usr/bin/env python3
"""Проверка гипотезы о дублете: остаток моно vs дублет в проблемных окнах."""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / "acceptance" / "srw_n5_final"

def load(name):
    return json.loads((REF / name).read_text(encoding="utf-8"))

mono = load("refine_mono_refined_cell.json")
doub = load("refine_doublet_refined_cell.json")
x = np.asarray(mono["two_theta_deg"], float)

for label, raw in (("моно", mono), ("дублет", doub)):
    res = np.asarray(raw["residual"], float)
    obs = np.asarray(raw["observed_intensity"], float)
    cal = np.asarray(raw["calculated_intensity"], float)
    print("=== %s: Rwp=%.6f SSE=%.1f" % (label, raw["metrics"]["Rwp"], raw["metrics"]["SSE"]))
    for lo, hi in ((32, 36), (55, 58), (62, 64), (60, 66)):
        m = (x >= lo) & (x <= hi)
        r = res[m]
        print("   %4.1f-%4.1f: max|dI|=%7.2f @ %6.3f  RMSE=%7.3f  доля в SSE=%6.3f%%" % (
            lo, hi, np.abs(r).max(), x[m][np.argmax(np.abs(r))],
            np.sqrt(np.mean(r**2)), 100*np.sum(r**2)/np.sum(res**2)))
    m = (x >= 62.9) & (x <= 63.5)
    print("   вырезка 62.90-63.50 (наблюдение / моно-расчёт / дублет-расчёт):")
    for i in np.where(m)[0]:
        print("     %6.3f  obs=%5.0f  mono=%7.2f (d=%7.2f)  doub=%7.2f (d=%7.2f)" % (
            x[i], obs[i], mono["calculated_intensity"][i], mono["residual"][i],
            doub["calculated_intensity"][i], doub["residual"][i]))
