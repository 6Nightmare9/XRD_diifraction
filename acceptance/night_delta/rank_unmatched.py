#!/usr/bin/env python3
"""Поиск необъяснённых наблюдаемых линий: режим rank движка с активными фазами."""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import harness

x, y, _ = harness.read_profile_csv(harness.WORK / "profile.csv")
_, bg, _ = harness.read_background_json(harness.WORK / "background_poly8.json")

config = {
    "method": "le_bail",
    "weights_scheme": "unit",
    "background_mode": "subtracted",
    "mode": "rank",
    "rank_active": "34_SrCo2Fe16O27_W,COD-1526955",
}
spectrum = [{"wavelength_A": 1.54184, "intensity_ratio": 1.0, "role": "primary"}]

# В режиме rank активные фазы и кандидаты берутся из секций [phase ...];
# чтобы активные были единственными фазами, добавляем одну пустую кандидатную.
path = harness.WORK / "rank_input.in"
parts = ["[config]"]
for k, v in config.items():
    parts.append("%s %s" % (k, v))
parts.append("[data]")
parts.append("x"); parts.append(harness.format_array(x))
parts.append("y"); parts.append(harness.format_array(y))
parts.append("background"); parts.append(harness.format_array(bg))
phases = harness.load_phases()
for phase in phases:
    parts.append("[phase %s]" % phase["phase_id"])
    parts.append("system %s" % phase.get("system", "cubic"))
    cell = phase["cell"]
    parts.append("cell %.17g %.17g %.17g %.17g %.17g %.17g" % (cell["a"], cell["b"], cell["c"],
                  cell.get("alpha", 90.0), cell.get("beta", 90.0), cell.get("gamma", 90.0)))
    intensities = phase.get("reference_intensities") or []
    for index, hkl in enumerate(phase.get("hkl") or []):
        ref = 1.0
        if index < len(intensities):
            item = intensities[index]
            ref = float(item.get("value", item.get("intensity", 1.0)) if isinstance(item, dict) else (item or 1.0))
        parts.append("hkl %d %d %d %.17g" % (hkl[0], hkl[1], hkl[2], ref))
# третья фаза — пустая кандидатная (в ней нет отражений)
parts.append("[phase CANDIDATE_EMPTY]")
parts.append("system cubic")
parts.append("cell 5 5 5 90 90 90")
parts.append("[spectrum]")
parts.append("component 1.54184 1.0 primary")
path.write_text("\n".join(parts) + "\n", encoding="utf-8")

import subprocess
out = harness.WORK / "rank_out.txt"
subprocess.run([str(harness.ROOT / "build" / "core" / "engine" / "xrd_refine_cli"), str(path), str(out)],
               check=True, capture_output=True, text=True)
text = out.read_text(encoding="utf-8")
head, _, tail = text.partition("[unmatched_ref]")
refl_text, _, obs_text = tail.partition("[unmatched_obs]")
print(head)
print("=== необъяснённые отражения модели ===")
for line in refl_text.splitlines():
    parts = line.split()
    if len(parts) >= 4:
        print("  фаза=%s hkl=%s 2θ=%.3f I=%.3f" % (parts[0], tuple(parts[1:4]), float(parts[4]), float(parts[5])))
print("=== необъяснённые наблюдаемые пики ===")
for line in obs_text.splitlines():
    parts = line.split()
    if len(parts) >= 3:
        print("  2θ=%.3f I=%.1f" % (float(parts[1]), float(parts[2])))
