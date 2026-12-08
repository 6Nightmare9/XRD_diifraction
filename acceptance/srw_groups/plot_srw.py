#!/usr/bin/env python3
"""Графики комплекта SrW: полный диапазон и увеличенные участки.

Вход: acceptance/srw_groups/srw_curve.csv (колонки two_theta_deg, raw,
background, corrected, smoothed, fit, residual_smooth, residual_raw, mask),
выданный командой xrd-core curve --group-details.

Выход: srw_full_range.png, srw_zoom_doublet.png, srw_zoom_groups.png.

Использование:
    python3 acceptance/srw_groups/plot_srw.py
"""

import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "srw_curve.csv")

COLORS = {"raw": "#9aa0a6", "background": "#c58f00", "corrected": "#1f77b4",
          "smoothed": "#17becf", "fit": "#d62728", "residual": "#7f3fbf"}


def load() -> list:
    rows = []
    with open(CSV, encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            rows.append({k: float(v) for k, v in row.items()})
    return rows


def full_range(rows: list, out: str) -> None:
    x = [r["two_theta_deg"] for r in rows]
    fig, axes = plt.subplots(2, 1, figsize=(13, 8), sharex=True,
                             gridspec_kw={"height_ratios": [3, 1]})
    axes[0].plot(x, [r["raw"] for r in rows], ".", ms=2, color=COLORS["raw"],
                 label="измерение (I_raw)")
    axes[0].plot(x, [r["background"] for r in rows], "-", lw=1.2,
                 color=COLORS["background"], label="фон B")
    axes[0].plot(x, [r["smoothed"] for r in rows], "-", lw=1.0,
                 color=COLORS["smoothed"], label="I_smooth")
    axes[0].plot(x, [r["fit"] for r in rows], "-", lw=1.2, color=COLORS["fit"],
                 label="I_fit (сумма компонент)")
    axes[0].set_ylabel("интенсивность, counts")
    axes[0].set_title("SrW N5, полный диапазон: фон → сглаживание → пики → подгонка")
    axes[0].legend(loc="upper right", fontsize=9)
    axes[0].grid(alpha=0.25)

    axes[1].axhline(0.0, color="k", lw=0.6)
    axes[1].plot(x, [r["residual_raw"] for r in rows], "-", lw=0.8,
                 color=COLORS["residual"], label="ΔI_raw = I_raw − (B + I_fit)")
    axes[1].plot(x, [r["residual_smooth"] for r in rows], "-", lw=0.8,
                 color="#2ca02c", alpha=0.8, label="ΔI_smooth")
    axes[1].set_xlabel("2θ, °")
    axes[1].set_ylabel("остаток, counts")
    axes[1].legend(loc="upper right", fontsize=9)
    axes[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)


def zoom(rows: list, out: str, lo: float, hi: float, title: str) -> None:
    sel = [r for r in rows if lo <= r["two_theta_deg"] <= hi]
    x = [r["two_theta_deg"] for r in sel]
    fig, axes = plt.subplots(2, 1, figsize=(11, 7), sharex=True,
                             gridspec_kw={"height_ratios": [3, 1]})
    axes[0].plot(x, [r["raw"] for r in sel], ".", ms=4, color=COLORS["raw"],
                 label="измерение")
    axes[0].plot(x, [r["background"] for r in sel], "-", lw=1.1,
                 color=COLORS["background"], label="фон")
    axes[0].plot(x, [r["smoothed"] for r in sel], "-", lw=1.1,
                 color=COLORS["smoothed"], label="I_smooth")
    axes[0].plot(x, [r["fit"] for r in sel], "-", lw=1.4, color=COLORS["fit"],
                 label="I_fit")
    axes[0].set_ylabel("counts")
    axes[0].set_title(title)
    axes[0].legend(loc="upper right", fontsize=9)
    axes[0].grid(alpha=0.25)
    axes[1].axhline(0.0, color="k", lw=0.6)
    axes[1].plot(x, [r["residual_raw"] for r in sel], "-", lw=0.9,
                 color=COLORS["residual"])
    axes[1].set_xlabel("2θ, °")
    axes[1].set_ylabel("ΔI_raw, counts")
    axes[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)


def main() -> int:
    rows = load()
    full_range(rows, os.path.join(HERE, "srw_full_range.png"))
    zoom(rows, os.path.join(HERE, "srw_zoom_doublet.png"), 61.5, 64.5,
         "SrW N5, участок около 63°: неразделенный дублет Cu Kα1/Kα2")
    zoom(rows, os.path.join(HERE, "srw_zoom_groups.png"), 30.0, 36.0,
         "SrW N5, участок 30–36°: группы с простой и расширенной моделью")
    print("готово: srw_full_range.png, srw_zoom_doublet.png, srw_zoom_groups.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
