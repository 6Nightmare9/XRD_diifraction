#!/usr/bin/env python3
"""Ширина наблюдаемых пиков по углу 2θ (гипотеза об угловой зависимости ширины)."""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from scipy.signal import find_peaks

ref = json.loads((Path(__file__).resolve().parents[2] / "acceptance" / "srw_n5_final" /
                  "refine_mono_refined_cell.json").read_text(encoding="utf-8"))
x = np.asarray(ref["two_theta_deg"], float)
obs = np.asarray(ref["observed_intensity"], float)
bg = np.asarray(ref["background_intensity"], float)
net = obs - bg

peaks, props = find_peaks(net, prominence=60.0, distance=12)
rows = []
for i in peaks:
    h = net[i]
    half = h / 2.0
    a = i
    while a > 0 and net[a] > half:
        a -= 1
    b = i
    while b < len(net) - 1 and net[b] > half:
        b += 1
    if net[a] > half:
        left = x[a]
    else:
        left = x[a] + (net[a] - half) * (x[a + 1] - x[a]) / (net[a + 1] - net[a])
    if net[b] > half:
        right = x[b]
    else:
        right = x[b] + (net[b] - half) * (x[b] - x[b - 1]) / (net[b - 1] - net[b])
    # «чистый» пик: основание не перекрывается соседями (净>0 с обеих сторон)
    rows.append((x[i], h, right - left, left, right, i - a, b - i))

rows.sort()
print("наблюдаемые пики (высота над фоном > 60 counts), FWHM по 2θ:")
print("%8s %8s %9s %9s %9s" % ("2θ", "высота", "FWHM", "лев.", "прав."))
for r in rows:
    print("%8.3f %8.1f %9.4f %9.3f %9.3f" % r[:5])

t = np.array([r[0] for r in rows]); f = np.array([r[2] for r in rows]); h = np.array([r[1] for r in rows])
sel = (h > 150)
print("пики с высотой > 150: n=%d" % sel.sum())
if sel.sum() > 3:
    A = np.polyfit(t[sel], f[sel], 1)
    print("линейная аппроксимация FWHM = %.6f*2θ + %.6f" % (A[0], A[1]))
    pred = np.polyval(A, t[sel])
    print("средняя |ошибка| = %.4f °, R² = %.4f" % (np.mean(np.abs(f[sel] - pred)),
          1 - np.sum((f[sel] - pred) ** 2) / np.sum((f[sel] - f[sel].mean()) ** 2)))
