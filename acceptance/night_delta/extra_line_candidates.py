#!/usr/bin/env python3
"""Кандидаты на лишнюю линию: перебор всех CIF в data/cif и поиск отражений около 63.24°."""
import json, math, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CIF = ROOT / "data" / "cif"
WORK = ROOT / "acceptance" / "night_delta" / "work"
TARGET = 63.24
TOL = 0.25
WL = 1.54184

def d_spacing(hkl, cell):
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

def two_theta(d, wl=WL):
    s = wl/(2.0*d)
    if s >= 1.0:
        return None
    return 2.0*math.degrees(math.asin(s))

def main():
    WORK.mkdir(parents=True, exist_ok=True)
    out_dir = WORK / "cif_refs"
    out_dir.mkdir(exist_ok=True)
    hits = []
    for cif in sorted(CIF.glob("*.cif")):
        out_json = out_dir / (cif.stem + ".json")
        if not out_json.exists():
            subprocess.run([str(ROOT / "build" / "core" / "xrd-core"), "cif",
                            "--input", str(cif), "--out", str(out_json),
                            "--wavelength", str(WL)],
                           check=True, capture_output=True, text=True)
        raw = json.loads(out_json.read_text(encoding="utf-8"))
        for phase in raw.get("phases", []):
            cell = phase.get("cell") or {}
            for hkl in phase.get("hkl") or []:
                d = d_spacing(hkl, cell)
                if d <= 0:
                    continue
                tt = two_theta(d)
                if tt is None or abs(tt - TARGET) > TOL:
                    continue
                hits.append({
                    "cif": cif.name,
                    "phase_id": phase.get("phase_id"),
                    "name": phase.get("name"),
                    "hkl": list(hkl),
                    "two_theta_deg": tt,
                    "d": d,
                    "delta_deg": tt - TARGET,
                })
    hits.sort(key=lambda h: abs(h["delta_deg"]))
    print("отражений из data/cif в интервале %.2f±%.2f°: %d" % (TARGET, TOL, len(hits)))
    for h in hits:
        print("  %-44s %-16s hkl=%-12s 2θ=%.3f d=%.4f Δ=%.3f" % (
            h["cif"], str(h["name"])[:16], h["hkl"], h["two_theta_deg"], h["d"], h["delta_deg"]))
    (WORK / "extra_line_candidates.json").write_text(
        json.dumps(hits, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
