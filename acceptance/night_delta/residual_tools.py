#!/usr/bin/env python3
"""Инструменты локального анализа остатка Iнабл − Iрасч (ночная смена, проект xrdtoolkit).

Работают с JSON-отчётом команды `xrd-core refine`: массивы two_theta_deg,
observed_intensity, background_intensity, calculated_intensity, residual.
Ничего не меняют в исходных файлах — только читают их и считают числа.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass
class RefineRun:
    """Разобранный отчёт уточнения."""
    path: Path
    two_theta: np.ndarray
    observed: np.ndarray
    background: np.ndarray
    calculated: np.ndarray
    residual: np.ndarray
    raw: dict

    @property
    def rwp(self) -> float:
        return float(np.sqrt(np.sum(self.residual**2) / np.sum(self.observed**2)))

    @property
    def sse(self) -> float:
        return float(np.sum(self.residual**2))

    def window(self, lo: float, hi: float):
        """Маска и подмассивы окна [lo, hi]."""
        mask = (self.two_theta >= lo) & (self.two_theta <= hi)
        return mask


def load_refine(path) -> RefineRun:
    """Читает JSON-отчёт уточнения."""
    path = Path(path)
    raw = json.loads(path.read_text(encoding="utf-8"))
    return RefineRun(
        path=path,
        two_theta=np.asarray(raw["two_theta_deg"], dtype=float),
        observed=np.asarray(raw["observed_intensity"], dtype=float),
        background=np.asarray(raw["background_intensity"], dtype=float),
        calculated=np.asarray(raw["calculated_intensity"], dtype=float),
        residual=np.asarray(raw["residual"], dtype=float),
        raw=raw,
    )


def window_stats(run: RefineRun, lo: float, hi: float) -> dict:
    """Числа по окну 2θ: границы, max|ΔI| и его угол, min/max, RMSE, доля в SSE."""
    mask = (run.two_theta >= lo) & (run.two_theta <= hi)
    x = run.two_theta[mask]
    r = run.residual[mask]
    if r.size == 0:
        raise ValueError("окно пустое: %s..%s" % (lo, hi))
    k = int(np.argmax(np.abs(r)))
    sse_win = float(np.sum(r**2))
    return {
        "from_deg": lo,
        "to_deg": hi,
        "n_points": int(r.size),
        "max_abs_dI": float(abs(r[k])),
        "max_abs_dI_at_deg": float(x[k]),
        "sign_at_max": int(np.sign(r[k])),
        "min_dI": float(r.min()),
        "max_dI": float(r.max()),
        "rmse": float(np.sqrt(np.mean(r**2))),
        "sse_window": sse_win,
        "sse_total": run.sse,
        "share_of_sse": sse_win / run.sse if run.sse > 0 else float("nan"),
        "mean_dI": float(r.mean()),
    }


def contiguous_outlier_runs(run: RefineRun, threshold: float):
    """Группы подряд идущих точек с |ΔI| > threshold.

    Нужны, чтобы отличить одиночный выброс от протяжённой невязки.
    """
    hit = np.abs(run.residual) > threshold
    groups = []
    start = None
    for i, flag in enumerate(hit):
        if flag and start is None:
            start = i
        elif not flag and start is not None:
            groups.append((start, i - 1))
            start = None
    if start is not None:
        groups.append((start, len(hit) - 1))
    out = []
    for a, b in groups:
        seg = run.residual[a:b + 1]
        xseg = run.two_theta[a:b + 1]
        out.append({
            "i0": a, "i1": b,
            "from_deg": float(xseg[0]), "to_deg": float(xseg[-1]),
            "width_deg": float(xseg[-1] - xseg[0]),
            "n_points": int(b - a + 1),
            "max_abs_dI": float(np.abs(seg).max()),
            "sse": float(np.sum(seg**2)),
            "share_of_sse": float(np.sum(seg**2) / run.sse),
            "integral_dI": float(np.sum(seg)),
        })
    return out


def peak_above_background(x, y, bg, lo, hi):
    """Центр, FWHM, высота и площадь пика над ФОНОМ в окне [lo, hi].

    Фон вычитается построчно (тот же массив фона для эксперимента и модели),
    высота — максимум (наблюдение − фон), площадь — интеграл (наблюдение − фон)
    по индексу, нормированный на шаг сетки, FWHM — полная ширина на половине
    максимума с линейной интерполяцией по краям.
    """
    mask = (x >= lo) & (x <= hi)
    xa, ya, ba = x[mask], y[mask], bg[mask]
    net = ya - ba
    if net.size == 0:
        raise ValueError("окно пустое")
    step = float(np.median(np.diff(xa))) if xa.size > 1 else 1.0
    k = int(np.argmax(net))
    height = float(net[k])
    peak_x = float(xa[k])
    if height <= 0:
        return {"center_deg": peak_x, "fwhm_deg": float("nan"),
                "height": height, "area": 0.0, "net": net,
                "x": xa, "n_points": int(net.size)}
    half = height / 2.0
    # левая граница
    i = k
    while i > 0 and net[i] > half:
        i -= 1
    if net[i] > half:
        left = xa[i]
    else:
        left = xa[i] + (net[i] - half) * (xa[i + 1] - xa[i]) / (net[i + 1] - net[i])
    j = k
    while j < net.size - 1 and net[j] > half:
        j += 1
    if net[j] > half:
        right = xa[j]
    else:
        right = xa[j] + (net[j] - half) * (xa[j] - xa[j - 1]) / (net[j - 1] - net[j])
    area = float(np.sum(net) * step)
    return {"center_deg": peak_x, "fwhm_deg": float(right - left),
            "height": height, "area": area,
            "left_half_deg": float(left), "right_half_deg": float(right),
            "net": net, "x": xa, "n_points": int(net.size)}


def area_above_background(y, bg, mask):
    """Площадь (наблюдение − фон) по маске, нормированная на шаг сетки."""
    x = None
    net = (y - bg)[mask]
    return float(np.sum(net))


def local_rmse(run: RefineRun, lo: float, hi: float) -> float:
    return window_stats(run, lo, hi)["rmse"]


def grid_consistency(a: RefineRun, b: RefineRun, tol: float = 1e-6):
    """Сверка угловых сеток двух прогонов."""
    if a.two_theta.size != b.two_theta.size:
        return False, "разное число точек: %d и %d" % (a.two_theta.size, b.two_theta.size)
    delta = float(np.max(np.abs(a.two_theta - b.two_theta)))
    return delta <= tol, "максимальное расхождение сетки: %.3e °" % delta
