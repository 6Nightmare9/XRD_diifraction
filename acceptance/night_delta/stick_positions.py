#!/usr/bin/env python3
"""Расчёт положений отражений принятых фаз (для разбора остатка)."""
import json, math, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

def dspacing(hkl, cell):
    a, b, c = cell["a"], cell["b"], cell["c"]
    al, be, ga = [math.radians(cell.get(k, 90.0)) for k in ("alpha", "beta", "gamma")]
    g = [[a*a, a*b*math.cos(ga), a*c*math.cos(be)],
         [a*b*math.cos(ga), b*b, b*c*math.cos(al)],
         [a*c*math.cos(be), b*c*math.cos(al), c*c]]
    det = (g[0][0]*(g[1][1]*g[2][2]-g[1][2]*g[2][1])
           - g[0][1]*(g[1][0]*g[2][2]-g[1][2]*g[2][0])
           + g[0][2]*(g[1][0]*g[2][1]-g[1][1]*g[2][0]))
    inv = [[(g[1][1]*g[2][2]-g[1][2]*g[2][1])/det, (g[0][2]*g[2][1]-g[0][1]*g[2][2])/det, (g[0][1]*g[1][2]-g[0][2]*g[1][1])/det],
           [(g[1][2]*g[0][0]-g[1][0]*g[2][2])/det, (g[0][0]*g[2][2]-g[0][2]*g[2][0])/det, (g[0][1]*g[2][0]-g[0][0]*g[1][2])/det],
           [(g[1][0]*g[2][1]-g[1][1]*g[2][0])/det, (g[0][1]*g[1][0]-g[0][0]*g[1][1])/det, (g[0][0]*g[1][1]-g[1][0]*g[0][1])/det]]
    h, k, l = hkl
    v = h*h*inv[0][0] + k*k*inv[1][1] + l*l*inv[2][2] + 2*h*k*inv[0][1] + 2*h*l*inv[0][2] + 2*k*l*inv[1][2]
    return 1.0/math.sqrt(v) if v > 0 else 0.0

def reflection_lines(phases_json, cells_json, wavelength=1.54184, tmin=0.0, tmax=200.0):
    """Список (2theta, hkl, phase_id, d) для отражений обеих фаз."""
    phases = json.loads(Path(phases_json).read_text(encoding="utf-8"))["phases"]
    cells = {c["phase_id"]: c for c in json.loads(Path(cells_json).read_text(encoding="utf-8"))["cells"]}
    out = []
    for p in phases:
        cell = cells[p["phase_id"]]
        for hkl in p.get("hkl") or []:
            d = dspacing(hkl, cell)
            if d <= 0:
                continue
            s = wavelength/(2.0*d)
            if s >= 1.0:
                continue
            tt = 2.0*math.degrees(math.asin(s))
            if tt < tmin or tt > tmax:
                continue
            out.append((tt, tuple(hkl), p["phase_id"], d))
    return sorted(out)

if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    lines = reflection_lines(str(root / "acceptance" / "srw_n5_final" / "phases.json"),
                             str(root / "acceptance" / "srw_n5_final" /
                                 "refine_mono_refined_cell.json"))
    for tt, hkl, pid, d in lines:
        flag = ""
        for a, b, nm in [(32, 36, "W32_36"), (55, 58, "W55_58"), (60, 66, "W63")]:
            if a <= tt <= b:
                flag += " " + nm
        if flag:
            print("2th=%.3f hkl=%s phase=%s d=%.4f%s" % (tt, hkl, pid, d, flag))
