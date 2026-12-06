"""Итоговая сверка артефактов: CSV против эталонного расчёта."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
ref = json.loads((ROOT / "acceptance" / "srw_n5_final" /
                  "refine_mono_refined_cell.json").read_text(encoding="utf-8"))
rows = list(csv.DictReader(open(ROOT / "acceptance" / "night_delta" /
                                "srw_n5_delta.csv", encoding="utf-8")))
print("строк в CSV:", len(rows), " в эталоне:", len(ref["two_theta_deg"]))
x = np.array([float(r["two_theta_deg"]) for r in rows])
obs = np.array([float(r["I_исходное_counts"]) for r in rows])
bg = np.array([float(r["фон_counts"]) for r in rows])
cal = np.array([float(r["I_расч_counts"]) for r in rows])
d = np.array([float(r["dI_counts"]) for r in rows])
print("max |2θ − эталон| = %.3e" % np.max(np.abs(x - np.array(ref["two_theta_deg"]))))
print("max |I_набл − эталон| = %.3e" % np.max(np.abs(obs - np.array(ref["observed_intensity"]))))
print("max |фон − эталон| = %.3e" % np.max(np.abs(bg - np.array(ref["background_intensity"]))))
print("max |I_расч − эталон| = %.3e" % np.max(np.abs(cal - np.array(ref["calculated_intensity"]))))
print("max |ΔI − (I_набл − I_расч)| = %.3e" % np.max(np.abs(d - (obs - cal))))
print("признак включения в метрики:", sorted(set(r["в_метрики"] for r in rows)))
print("строк с меткой окна:", sum(1 for r in rows if r["окно_проблемы"]))
after = json.loads((ROOT / "acceptance" / "night_delta" / "work" /
                    "refine_doublet_refined_cell.json").read_text(encoding="utf-8"))
cal2 = np.array([float(r["I_расч_после_counts"]) for r in rows])
d2 = np.array([float(r["dI_после_counts"]) for r in rows])
print("max |I_расч_после − расчёт после| = %.3e"
      % np.max(np.abs(cal2 - np.array(after["calculated_intensity"]))))
print("max |ΔI_после − (I_набл − I_расч_после)| = %.3e" % np.max(np.abs(d2 - (obs - cal2))))
