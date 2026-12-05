#!/usr/bin/env python3
"""Параметры пиков в принятой модели («после») — для отчёта."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import residual_tools as rt

WORK = Path(__file__).resolve().parent / "work"
before = rt.load_refine(Path(__file__).resolve().parents[2] / "acceptance" / "srw_n5_final" /
                         "refine_mono_refined_cell.json")
after = rt.load_refine(WORK / "refine_doublet_refined_cell.json")

PEAKS = [
    ("P32_46", 32.10, 32.75),
    ("P32_82", 32.75, 33.10),
    ("P35_50", 35.20, 35.90),
    ("P56_14", 55.95, 56.24),
    ("P56_30", 56.24, 56.55),
    ("P62_68", 62.40, 62.98),
    ("P63_08", 62.98, 63.19),
    ("P63_24", 63.19, 63.45),
    ("P34_58", 34.40, 34.80),
]
print("%-8s %-34s %-34s" % ("пик", "эксперимент (до)", "модель «после»"))
for name, lo, hi in PEAKS:
    e = rt.peak_above_background(before.two_theta, before.observed, before.background, lo, hi)
    m = rt.peak_above_background(after.two_theta, after.calculated, after.background, lo, hi)
    print("%-8s ц %7.3f FWHM %6.4f h %7.1f A %6.1f   |  ц %7.3f FWHM %6.4f h %7.1f A %6.1f"
          % (name, e["center_deg"], e["fwhm_deg"], e["height"], e["area"],
             m["center_deg"], m["fwhm_deg"], m["height"], m["area"]))
