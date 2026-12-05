#!/usr/bin/env python3
"""Разрешённые пары максимумов в наблюдаемом профиле и их отношение.

Для каждой пары соседних локальных максимумов, между которыми есть локальный
минимум, считается отношение sinθ2/sinθ1. Если пара — компоненты Kα1/Kα2,
это отношение должно быть 1,002459 (Cu). Сравнение с ожидаемым значением и
с разбросом по всем парам.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / "acceptance" / "srw_n5_final"
REFINE = json.loads((REF / "refine_mono_refined_cell.json").read_text(encoding="utf-8"))

x = np.asarray(REFINE["two_theta_deg"], float)
obs = np.asarray(REFINE["observed_intensity"], float)
bg = np.asarray(REFINE["background_intensity"], float)
net = obs - bg

CU_RATIO = 1.54439 / 1.5406

peaks, _ = find_peaks(net, prominence=25.0, distance=4, width=0.0)
pairs = []
for a, b in zip(peaks[:-1], peaks[1:]):
    between = net[a:b + 1]
    if between.size < 3:
        continue
    if between.min() >= min(net[a], net[b]):
        continue  # между максимумами нет провала
    s1 = math.sin(math.radians(x[a] / 2.0))
    s2 = math.sin(math.radians(x[b] / 2.0))
    if s1 <= 0 or s2 <= s1:
        continue
    ratio = s2 / s1
    pairs.append((float(x[a]), float(x[b]), ratio, float(net[a]), float(net[b]),
                  float(net[a:b + 1].min())))

print("пар соседних максимумов с провалом между ними: %d" % len(pairs))
print()
print("%8s %8s %12s %8s %8s %9s %s"
      % ("2θ1", "2θ2", "sinθ2/sinθ1", "h1", "h2", "минимум", "Δ до Cu"))
for t1, t2, ratio, h1, h2, hmin in pairs:
    mark = "  <-- Cu Kα" if abs(ratio - CU_RATIO) < 0.0002 else ""
    print("%8.3f %8.3f %12.6f %8.1f %8.1f %9.1f %+.6f%s"
          % (t1, t2, ratio, h1, h2, hmin, ratio - CU_RATIO, mark))

ratios = np.array([p[2] for p in pairs])
close = np.abs(ratios - CU_RATIO) < 0.0002
print()
print("отношений, совпадающих с расщеплением Cu Kα (1,002459) с точностью 0,0002: %d из %d"
      % (int(close.sum()), len(pairs)))
