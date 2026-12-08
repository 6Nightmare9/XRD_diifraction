#!/usr/bin/env python3
"""Сопоставление наблюдаемых пиков с отражениями модели: поиск лишних линий."""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import harness
import numpy as np
from scipy.signal import find_peaks

x, y, _ = harness.read_profile_csv(harness.WORK / "profile.csv")
_, bg, _ = harness.read_background_json(harness.WORK / "background_poly8.json")
x = np.asarray(x); net = np.asarray(y) - np.asarray(bg)

res = harness.parse_output(harness.WORK / "exp_baseline_check.out")
refl = res["reflections"]
print("отражений в модели: %d" % len(refl))
print("фазы:", [(p["phase_id"], p.get("fwhm"), p.get("mixing")) for p in res["phases"]])

peaks, props = find_peaks(net, prominence=50.0, distance=8, width=0.0)
print()
print("%8s %8s %9s %9s %s" % ("2θ", "высота", "ширина", "до", "ближайшее отражение модели"))
unmatched = []
for k, (i, prom) in enumerate(zip(peaks, props["prominences"])):
    best = None
    for r in refl:
        d = abs(r["two_theta_deg"] - x[i])
        if best is None or d < best[0]:
            best = (d, r)
    d, r = best
    mark = ""
    if d > 0.07:
        mark = "  <-- НЕТ БЛИЗКОЙ ЛИНИИ (d=%.3f°)" % d
        unmatched.append((float(x[i]), float(net[i]), float(prom), d))
    print("%8.3f %8.1f %9.4f %9.3f  %s hkl=%s I=%.1f%s" % (
        x[i], net[i], props["widths"][k] * (x[1] - x[0]), d,
        r["phase_id"], r["hkl"], r["intensity"], mark))

print()
print("наблюдаемые пики без линии модели в пределах 0.07°: %d" % len(unmatched))
for u in unmatched:
    print("   2θ=%.3f высота=%.1f значимость=%.1f расстояние до ближайшей=%.3f" % u)
