"""Графики (PNG, без интерактивного режима — Agg)."""

from __future__ import annotations

import functools
import gc
import threading
from pathlib import Path
from typing import Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402
from scipy.signal import savgol_filter  # noqa: E402

COLORS = ["#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b"]

#: matplotlib не потокобезопасен: графики строятся в фоновом потоке сессии,
#: поэтому рисование сериализуется, а сборка мусора на это время выключается
#: (иначе GC может пройти внутри matplotlib и завершить процесс).
_PLOT_LOCK = threading.Lock()

#: Кэши matplotlib (шрифты, метрики) переносятся в постоянное поколение
#: сборщика: иначе сбор мусора в чужом потоке может освободить их в момент,
#: когда идёт обращение к C-объектам matplotlib, — интерпретатор падает с
#: «Fatal Python error: Aborted».
gc.freeze()


class _plot_guard:
    """Сериализует рисование и отключает сборку мусора на его время."""

    def __enter__(self):
        _PLOT_LOCK.acquire()
        self._gc_was_enabled = gc.isenabled()
        gc.disable()
        return self

    def __exit__(self, *exc_info):
        if self._gc_was_enabled:
            gc.enable()
        _PLOT_LOCK.release()
        return False


def _threadsafe(func):
    """Оборачивает функцию рисования в защиту от гонок между потоками."""

    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        with _plot_guard():
            return func(*args, **kwargs)

    return wrapper


def _save(fig, path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)
    return path


@_threadsafe
def plot_profile(
    path: Path,
    two_theta: Sequence[float],
    raw: Sequence[float],
    background: Sequence[float],
    corrected: Sequence[float],
    title: str = "",
) -> Path:
    """Исходный профиль, фон и сигнал после вычитания фона."""
    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    axes[0].plot(two_theta, raw, color="#444444", lw=0.9, label="измеренный сигнал")
    axes[0].plot(two_theta, background, color="#d62728", lw=1.4, label="фон")
    axes[0].set_ylabel("интенсивность, counts")
    axes[0].legend(loc="upper right", fontsize=9)
    axes[0].set_title(title or "Профиль и фон")
    axes[1].plot(two_theta, corrected, color="#1f77b4", lw=0.9)
    axes[1].axhline(0.0, color="black", lw=0.6)
    axes[1].set_xlabel("2θ, °")
    axes[1].set_ylabel("интенсивность − фон, counts")
    axes[1].xaxis.set_major_locator(MaxNLocator(9))
    return _save(fig, path)


@_threadsafe
def plot_peaks(
    path: Path,
    two_theta: Sequence[float],
    detection: Sequence[float],
    peaks: Sequence[dict],
    title: str = "",
) -> Path:
    """Сигнал детекции с отмеченными пиками."""
    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.plot(two_theta, detection, color="#1f77b4", lw=0.9, label="сигнал детекции")
    for peak in peaks:
        ax.plot(peak["two_theta_deg"], peak["intensity"], "o", ms=4,
                color="#d62728", zorder=3)
        ax.annotate(f"{peak['two_theta_deg']:.2f}",
                    (peak["two_theta_deg"], peak["intensity"]),
                    textcoords="offset points", xytext=(0, 6), ha="center", fontsize=7)
    ax.set_xlabel("2θ, °")
    ax.set_ylabel("интенсивность, counts")
    ax.set_title(title or "Обнаруженные пики")
    ax.legend(loc="upper right", fontsize=9)
    ax.xaxis.set_major_locator(MaxNLocator(9))
    return _save(fig, path)


@_threadsafe
def plot_refinement(
    path: Path,
    two_theta: Sequence[float],
    observed: Sequence[float],
    calculated: Sequence[float],
    residual: Sequence[float],
    reflections: Sequence[dict],
    phase_ids: Sequence[str] = (),
    title: str = "",
    smoothing_points: int = 21,
) -> Path:
    """Наблюдаемый и расчётный профили, остаток и метки отражений по фазам.

    В нижней панели остаток показан вместе со сглаженной версией — так видно
    систематическую часть отклонения модели, скрытую шумом.
    """
    residual_smooth = smooth_curve(residual, smoothing_points)
    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True,
                             gridspec_kw={"height_ratios": [3, 1]})
    axes[0].plot(two_theta, observed, color="#444444", lw=1.0, label="наблюдаемое")
    axes[0].plot(two_theta, calculated, color="#d62728", lw=1.0, label="расчётное")
    for index, phase_id in enumerate(dict.fromkeys(phase_ids)):
        color = COLORS[index % len(COLORS)]
        for refl in reflections:
            if refl.get("phase_id") != phase_id:
                continue
            tt = refl.get("two_theta_calc_deg")
            if tt is None:
                continue
            axes[0].axvline(tt, color=color, lw=0.4, alpha=0.35)
        axes[0].plot([], [], color=color, lw=1.0, label=f"отражения {phase_id}")
    axes[0].set_ylabel("интенсивность, counts")
    axes[0].legend(loc="upper right", fontsize=8)
    axes[0].set_title(title or "Полнопрофильное разложение")
    axes[1].plot(two_theta, residual, color="#9bb8d3", lw=0.6, label="остаток")
    axes[1].plot(two_theta, residual_smooth, color="#2ca02c", lw=1.0,
                 label=f"остаток (сглаженный, {int(smoothing_points)} точек)")
    axes[1].axhline(0.0, color="black", lw=0.6)
    axes[1].set_xlabel("2θ, °")
    axes[1].set_ylabel("остаток, counts")
    axes[1].legend(loc="upper right", fontsize=8)
    axes[1].xaxis.set_major_locator(MaxNLocator(9))
    return _save(fig, path)


def smooth_curve(values, points: int = 21) -> np.ndarray:
    """Сглаживает кривую Savitzky–Golay (для читаемости разностной кривой)."""
    y = np.asarray(values, dtype=float)
    window = int(points)
    if window < 5 or y.size < window:
        return y.copy()
    poly = min(3, window - 1)
    try:
        return np.asarray(savgol_filter(y, window, poly, mode="interp"), dtype=float)
    except Exception:  # pragma: no cover - scipy обязателен, но не роняем график
        kernel = np.ones(window) / window
        return np.convolve(y, kernel, mode="same")


@_threadsafe
def plot_jana_difference(
    path: Path,
    two_theta: Sequence[float],
    observed: Sequence[float],
    calculated: Sequence[float],
    reflections: Sequence[dict] = (),
    phase_ids: Sequence[str] = (),
    title: str = "",
    smoothing_points: int = 21,
) -> Path:
    """График в стиле Jana2006: эксперимент + расчёт и разностная кривая.

    Верхняя панель — наблюдаемый и расчётный профили с метками отражений
    по фазам. Нижняя панель — разностная кривая ``ΔI = Iнабл − Iрасч``
    с нулевой линией; ось 2θ общая (масштабирование синхронное),
    знак и единицы подписаны явно. Для читаемости рядом с «сырой» разностью
    проведена её сглаженная версия — по ней видно систематическую часть
    отклонения модели, скрытую шумом.
    """
    x = np.asarray(two_theta, dtype=float)
    y_obs = np.asarray(observed, dtype=float)
    y_calc = np.asarray(calculated, dtype=float)
    difference = y_obs - y_calc
    difference_smooth = smooth_curve(difference, smoothing_points)

    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True,
                             gridspec_kw={"height_ratios": [3, 1]})

    axes[0].plot(x, y_obs, color="#444444", lw=0.9, label="эксперимент (наблюдаемое)")
    axes[0].plot(x, y_calc, color="#d62728", lw=1.1, label="расчёт (модель)")
    for index, phase_id in enumerate(dict.fromkeys(phase_ids)):
        color = COLORS[index % len(COLORS)]
        for refl in reflections:
            if refl.get("phase_id") != phase_id:
                continue
            tt = refl.get("two_theta_calc_deg")
            if tt is None:
                continue
            axes[0].axvline(tt, color=color, lw=0.4, alpha=0.35)
        axes[0].plot([], [], color=color, lw=1.0, label=f"отражения {phase_id}")
    axes[0].set_ylabel("интенсивность, counts")
    axes[0].legend(loc="upper right", fontsize=8)
    axes[0].set_title(title or "Уточнение: разностная кривая")

    axes[1].plot(x, difference, color="#9bb8d3", lw=0.6, label="ΔI (без сглаживания)")
    axes[1].plot(x, difference_smooth, color="#2ca02c", lw=1.1,
                 label=f"ΔI (сглаженная, {int(smoothing_points)} точек)")
    axes[1].axhline(0.0, color="black", lw=0.7)
    axes[1].set_xlabel("2θ, °")
    axes[1].set_ylabel("ΔI, counts\n(Iнабл − Iрасч)", fontsize=9)
    axes[1].legend(loc="upper right", fontsize=8)

    # масштаб разностной кривой относительно верхней панели (как в Jana2006)
    span = float(np.max(np.abs(difference))) if difference.size else 0.0
    peak = float(np.max(np.abs(y_obs))) if y_obs.size else 0.0
    if span > 0:
        axes[1].text(
            0.99, 0.92,
            f"масштаб разности ×{peak / span:.0f}",
            transform=axes[1].transAxes, ha="right", va="top", fontsize=8,
            color="#2ca02c",
        )
    axes[1].xaxis.set_major_locator(MaxNLocator(9))
    return _save(fig, path)


@_threadsafe
def plot_analysis(
    path: Path,
    two_theta: Sequence[float],
    observed: Sequence[float],
    accepted: Sequence[dict],
    contributions: Sequence[dict] = (),
    title: str = "",
) -> Path:
    """Эксперимент, метки принятых фаз и их модельные вклады."""
    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True,
                             gridspec_kw={"height_ratios": [3, 1]})
    axes[0].plot(two_theta, observed, color="#444444", lw=1.0, label="эксперимент")
    for index, phase in enumerate(accepted):
        color = COLORS[index % len(COLORS)]
        for line in phase.get("lines", []):
            axes[0].axvline(line["two_theta_deg"], color=color, lw=0.5, alpha=0.4)
        axes[0].plot([], [], color=color, lw=1.2, label=phase.get("phase_id", ""))
    for index, contrib in enumerate(contributions):
        color = COLORS[index % len(COLORS)]
        axes[0].plot(two_theta, contrib, color=color, lw=0.9, ls="--",
                     label=f"вклад {contrib.get('phase_id', '')}")
    axes[0].set_ylabel("интенсивность, counts")
    axes[0].legend(loc="upper right", fontsize=8)
    axes[0].set_title(title or "Сопоставление фаз")

    # нижняя панель: метки принятых фаз (ряды по фазам)
    axes[1].set_yticks([])
    axes[1].set_ylabel("метки фаз")
    for index, phase in enumerate(accepted):
        color = COLORS[index % len(COLORS)]
        for line in phase.get("lines", []):
            axes[1].axvline(line["two_theta_deg"], color=color, lw=0.8, alpha=0.9)
        axes[1].text(0.005, 0.85 - 0.25 * index, phase.get("phase_id", ""),
                     transform=axes[1].transAxes, color=color, fontsize=8,
                     va="top")
    axes[1].xaxis.set_major_locator(MaxNLocator(9))
    axes[1].set_xlabel("2θ, °")
    return _save(fig, path)


@_threadsafe
def plot_match_layers(
    path: Path,
    x: Sequence[float],
    y: Sequence[float],
    phases: Sequence[dict] = (),
    calculated: Sequence[float] = (),
    title: str = "",
    show_grid: bool = True,
    show_labels: bool = True,
    show_calculated: bool = True,
) -> Path:
    """Слоёный вид в стиле Match!: измеренный профиль сверху, полосы фаз ниже.

    ``phases`` — список словарей ``{"phase_id", "name", "color", "weight",
    "lines"}``, где ``lines`` — последовательность ``(2θ, интенсивность)``.
    Каждая фаза рисуется отдельной полосой в своём цвете — так же, как в
    нативном окне.
    """
    xs = np.asarray(x, dtype=float)
    ys = np.asarray(y, dtype=float)
    visible = [phase for phase in phases if phase.get("lines")]
    rows = 1 + len(visible)
    fig, axes = plt.subplots(rows, 1, figsize=(10.5, 3.2 + 1.5 * rows),
                             sharex=True,
                             gridspec_kw={"height_ratios": [1.7] + [1.0] * len(visible)})
    if rows == 1:
        axes = [axes]

    top = axes[0]
    if show_calculated and len(calculated) == len(xs):
        top.plot(xs, calculated, color="#d62728", lw=0.9, ls="--",
                 label="расчёт (уточнение)")
    if len(xs):
        top.plot(xs, ys, color="#111111", lw=0.9, label="измеренный профиль")
    top.set_ylabel("интенсивность, counts")
    top.legend(loc="upper right", fontsize=8)
    if title:
        top.set_title(title, fontsize=10)

    for index, phase in enumerate(visible):
        ax = axes[index + 1]
        lines = [(line[0], line[1]) for line in phase.get("lines", [])]
        if not lines:
            continue
        positions = np.asarray([item[0] for item in lines], dtype=float)
        values = np.asarray([abs(item[1]) for item in lines], dtype=float)
        maximum = float(values.max()) or 1.0
        ax.vlines(positions, 0.0, values / maximum,
                  color=phase.get("color", "#1f77b4"), lw=1.0)
        ax.set_ylim(0.0, 1.08)
        ax.set_yticks([])
        label = str(phase.get("phase_id", ""))
        if show_labels:
            weight = phase.get("weight")
            if weight is not None:
                label += f"  {float(weight):.2f} %"
            ax.set_ylabel(label, rotation=0, ha="right", va="center",
                          fontsize=9, color=phase.get("color", "#1f77b4"),
                          labelpad=16)
        if show_grid:
            ax.grid(True, axis="x", color="#e4e4e4", lw=0.6)
    if show_grid:
        top.grid(True, color="#e4e4e4", lw=0.6)
    axes[-1].set_xlabel("2θ, °")
    axes[-1].xaxis.set_major_locator(MaxNLocator(9))
    return _save(fig, path)


@_threadsafe
def plot_theoretical_pattern(
    path: Path,
    lines: Sequence,
    x: Sequence[float],
    y: Sequence[float],
    title: str = "",
) -> Path:
    """Модельный порошковый паттерн: профиль и положения линий (stick).

    ``lines`` — список :class:`xrdtoolkit.theory.Reflection` (нужны
    ``two_theta_deg`` и ``intensity``), ``x``/``y`` — профиль, полученный
    из :func:`xrdtoolkit.theory.simulated_profile`.
    """
    fig, ax = plt.subplots(figsize=(9, 3.2))
    if len(x):
        ax.plot(x, y, color="#1f77b4", lw=1.0, label="модельный профиль")
    for line in lines:
        if line.two_theta_deg is None or not line.intensity:
            continue
        ax.plot([line.two_theta_deg, line.two_theta_deg], [0, line.intensity],
                color="#d62728", lw=0.8, alpha=0.75)
    ax.set_xlabel("2θ, °")
    ax.set_ylabel("интенсивность, отн. ед.")
    ax.set_title(title or "Теоретический паттерн по составу")
    ax.legend(loc="upper right", fontsize=9)
    if len(x):
        ax.set_xlim(float(min(x)), float(max(x)))
    ax.xaxis.set_major_locator(MaxNLocator(9))
    return _save(fig, path)
