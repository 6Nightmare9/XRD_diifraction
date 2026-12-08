#!/usr/bin/env python3
"""Остаток принятой модели («после»): что осталось необъяснённым."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import residual_tools as rt

WORK = Path(__file__).resolve().parent / "work"
after = rt.load_refine(WORK / "refine_doublet_refined_cell.json")

print("Rwp после = %.6f, SSE = %.1f" % (after.rwp, after.sse))
for lo, hi in ((32, 36), (55, 58), (62, 64), (60, 66), (88, 92)):
    s = rt.window_stats(after, lo, hi)
    print("  %4.1f–%4.1f: max|dI|=%7.2f @ %6.3f  min=%7.2f max=%7.2f  RMSE=%6.3f  доля=%.3f%%"
          % (lo, hi, s["max_abs_dI"], s["max_abs_dI_at_deg"], s["min_dI"], s["max_dI"],
             s["rmse"], 100 * s["share_of_sse"]))

print()
print("крупнейшие группы остатка после принятой модели (|dI|>40):")
groups = rt.contiguous_outlier_runs(after, 40.0)
groups.sort(key=lambda g: -g["sse"])
for g in groups[:12]:
    print("  %7.3f–%7.3f n=%2d max|dI|=%6.1f SSE=%8.0f (%.3f%%) сумма dI=%+8.1f"
          % (g["from_deg"], g["to_deg"], g["n_points"], g["max_abs_dI"], g["sse"],
             100 * g["share_of_sse"], g["integral_dI"]))

print()
print("вырезки после принятой модели:")
for lo, hi in ((32.60, 33.00), (56.00, 56.45), (63.10, 63.40)):
    m = (after.two_theta >= lo) & (after.two_theta <= hi)
    print(" окно %.2f–%.2f" % (lo, hi))
    for i in np.where(m)[0]:
        print("   %6.3f obs=%5.0f расчёт=%7.2f  dI=%+7.2f"
              % (after.two_theta[i], after.observed[i], after.calculated[i],
                 after.residual[i]))
