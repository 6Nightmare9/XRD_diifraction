#!/usr/bin/env python3
"""Шаг 4: графики «до/после» для SrW N5 (ночная смена, проект xrdtoolkit).

Строит:
  * общий график всего диапазона с расчётом «до» и «после» и остатками;
  * увеличенные фрагменты трёх проблемных областей (32–36°, 55–58°, около 63°)
    с ОДНИМИ И ТЕМИ ЖЕ осями, той же маской и тем же масштабом ΔI.

На фрагментах: исходные точки наблюдения (без сглаживания), расчёт «до»,
расчёт «после», НЕСГЛАЖЕННЫЙ остаток (точки) и нулевая линия.

Запуск:
    python3 acceptance/night_delta/make_plots.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import residual_tools as rt

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
WORK = HERE / "work"

BEFORE = ROOT / "acceptance" / "srw_n5_final" / "refine_mono_refined_cell.json"
AFTER = WORK / "refine_doublet_refined_cell.json"

REGIONS = [
    ("W32_36", 32.0, 36.0, "Окно 32–36° 2θ"),
    ("W55_58", 55.0, 58.0, "Окно 55–58° 2θ"),
    ("W62_64", 62.0, 64.0, "Окно 62–64° 2θ (около 63°)"),
]

COLOR_OBS = "#1f6fb4"
COLOR_BEFORE = "#c0392b"
COLOR_AFTER = "#1e8449"
COLOR_RES_BEFORE = "#7a4fa3"
COLOR_RES_AFTER = "#b9770e"


def overview(before, after, path: Path) -> None:
    x = before.two_theta
    fig, (top, bottom) = plt.subplots(
        2, 1, figsize=(12.0, 7.5), sharex=True,
        gridspec_kw={"height_ratios": [3, 1], "hspace": 0.07})
    top.plot(x, before.observed, color=COLOR_OBS, linewidth=0.6,
             label="измерение (I_набл, без сглаживания)")
    top.plot(x, before.calculated, color=COLOR_BEFORE, linewidth=1.0,
             label="расчёт «до»: монохроматический Kα 1,54184 Å, Rwp = %.6f" % before.rwp)
    top.plot(x, after.calculated, color=COLOR_AFTER, linewidth=1.0,
             label="расчёт «после»: дублет Cu Kα1/Kα2, Rwp = %.6f" % after.rwp)
    top.set_ylabel("интенсивность, counts")
    top.set_title("SrW N5 — расчёт до и после разбора остатка")
    top.legend(loc="upper right", fontsize=9)
    top.grid(alpha=0.25)

    bottom.plot(x, before.residual, color=COLOR_RES_BEFORE, linewidth=0.5,
                label="остаток «до» (I_набл − I_расч)")
    bottom.plot(x, after.residual, color=COLOR_RES_AFTER, linewidth=0.5,
                label="остаток «после»")
    bottom.axhline(0.0, color="#333333", linewidth=0.9, linestyle="--",
                   label="нулевая линия")
    bottom.set_xlabel("2θ, °")
    bottom.set_ylabel("ΔI, counts")
    bottom.legend(loc="upper right", fontsize=9)
    bottom.grid(alpha=0.25)
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def zoom(before, after, name, lo, hi, title, path: Path) -> None:
    mb = (before.two_theta >= lo) & (before.two_theta <= hi)
    ma = (after.two_theta >= lo) & (after.two_theta <= hi)
    xb, xa = before.two_theta[mb], after.two_theta[ma]

    y_top = max(float(np.max(before.observed[mb])), float(np.max(after.observed[ma])))
    y_low = min(float(np.min(before.observed[mb])), float(np.min(after.observed[ma])))
    pad = 0.08 * (y_top - y_low)
    y_limits = (y_low - pad, y_top + pad)

    d_max = max(float(np.max(np.abs(before.residual[mb]))),
                float(np.max(np.abs(after.residual[ma]))))
    d_limits = (-1.15 * d_max, 1.15 * d_max)

    fig, (top, bottom) = plt.subplots(
        2, 1, figsize=(11.0, 7.0), sharex=True,
        gridspec_kw={"height_ratios": [3, 2], "hspace": 0.07})
    top.plot(xb, before.observed[mb], "o", color=COLOR_OBS, markersize=3.2,
             markerfacecolor="none", linewidth=0.0,
             label="измерение (точки, без сглаживания)")
    top.plot(xb, before.calculated[mb], color=COLOR_BEFORE, linewidth=1.3,
             label="расчёт «до»")
    top.plot(xa, after.calculated[ma], color=COLOR_AFTER, linewidth=1.3,
             label="расчёт «после»")
    top.set_ylim(*y_limits)
    top.set_ylabel("интенсивность, counts")
    top.set_title("%s — исходные точки, расчёт до и после" % title)
    top.legend(loc="upper right", fontsize=9)
    top.grid(alpha=0.25)

    bottom.plot(xb, before.residual[mb], "o", color=COLOR_RES_BEFORE, markersize=3.0,
                markerfacecolor="none", linewidth=0.0, label="остаток «до»")
    bottom.plot(xa, after.residual[ma], "o", color=COLOR_RES_AFTER, markersize=3.0,
                markerfacecolor="none", linewidth=0.0, label="остаток «после»")
    bottom.axhline(0.0, color="#333333", linewidth=0.9, linestyle="--",
                   label="нулевая линия")
    bottom.set_ylim(*d_limits)
    bottom.set_xlabel("2θ, °")
    bottom.set_ylabel("ΔI, counts")
    bottom.legend(loc="upper right", fontsize=9)
    bottom.grid(alpha=0.25)
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    before = rt.load_refine(BEFORE)
    after = rt.load_refine(AFTER)
    ok, message = rt.grid_consistency(before, after)
    print("угловые сетки: %s (%s)" % (ok, message))

    overview(before, after, HERE / "srw_n5_before_after.png")
    print("общий график: %s" % (HERE / "srw_n5_before_after.png").relative_to(ROOT))
    for name, lo, hi, title in REGIONS:
        path = HERE / ("srw_n5_zoom_%s.png" % name.lower())
        zoom(before, after, name, lo, hi, title, path)
        print("фрагмент %s: %s" % (name, path.relative_to(ROOT)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
