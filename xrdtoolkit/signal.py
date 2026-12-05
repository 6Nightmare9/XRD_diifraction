"""Сглаживание, детекция пиков, оценка ширины и SNR."""

from __future__ import annotations

import math
from typing import Sequence

import numpy as np
from scipy.signal import savgol_filter

from .crystal import two_theta_bragg
from .utils import trapezoid

PEAK_COLUMNS = [
    "index",
    "two_theta_deg",
    "intensity",
    "prominence",
    "fwhm_deg",
    "width_method",
    "left_base_two_theta_deg",
    "right_base_two_theta_deg",
    "d_A",
    "snr_before",
    "snr_after",
    "intensity_raw",
    "background",
    "intensity_corrected",
]


def savgol_smooth(y: np.ndarray, window_points: int = 11, polyorder: int = 3) -> np.ndarray:
    """Сглаживание Savitzky–Golay с безопасной подгонкой параметров."""
    y = np.asarray(y, dtype=float)
    n = y.size
    if n < 5:
        return y.copy()
    window = int(window_points)
    if window % 2 == 0:
        window += 1
    window = max(5, min(window, n - (1 - n % 2)))
    poly = int(min(max(polyorder, 1), window - 1))
    return savgol_filter(y, window, poly, mode="interp")


def smooth_signal(
    x: np.ndarray,
    y: np.ndarray,
    smoothing_cfg: dict,
    uniform: bool = True,
) -> tuple[np.ndarray, list[str]]:
    """Сглаживает сигнал детекции. Возвращает (сигнал, предупреждения)."""
    warnings: list[str] = []
    cfg = smoothing_cfg or {}
    if not cfg.get("enabled", True):
        return np.asarray(y, dtype=float), warnings
    method = (cfg.get("method", "savgol") or "savgol").lower()
    if method != "savgol":
        raise ValueError(f"неизвестный метод сглаживания '{method}' (доступен savgol)")
    if not uniform:
        warnings.append(
            "сетка неравномерна: сглаживание Savitzky–Golay применено как есть, "
            "окно соответствует индексам, а не углу"
        )
    window = int(cfg.get("window_points", 11))
    poly = int(cfg.get("polyorder", 3))
    return savgol_smooth(y, window, poly), warnings


def noise_sigma_from_differences(y: np.ndarray) -> float:
    """Оценка шума точки по соседним разностям: σ ≈ MAD(Δy)/√2.

    Оценка устойчива к наклону и медленным составляющим сигнала: медленная
    часть почти не меняется между соседними точками, а шум меняется.
    """
    y = np.asarray(y, dtype=float)
    if y.size < 3:
        return 0.0
    diff = np.diff(y)
    mad = 1.4826 * float(np.median(np.abs(diff - np.median(diff))))
    return float(mad / math.sqrt(2.0))


def estimate_noise_gain(before: np.ndarray, after: np.ndarray) -> float:
    """Во сколько раз сглаживание подавило шум (коэффициент 0…1).

    Нужен, чтобы пересчитать неопределённости интенсивностей при переходе
    от исходного сигнала к сглаженному: у сглаженного сигнала шум меньше,
    и столбец σ без пересчёта занижал бы χ².
    """
    before_level = noise_sigma_from_differences(before)
    after_level = noise_sigma_from_differences(after)
    if before_level <= 0:
        return 1.0
    return float(min(max(after_level / before_level, 1e-3), 1.0))


def noise_sigma_mad(y: np.ndarray) -> float:
    """Робастная оценка шума: 1.4826·MAD."""
    y = np.asarray(y, dtype=float)
    if y.size == 0:
        return float("nan")
    med = float(np.median(y))
    mad = float(np.median(np.abs(y - med)))
    return 1.4826 * mad


def _valley_level(y: np.ndarray, idx: int, direction: int) -> float:
    """Дно по склону: спуск от вершины, пока сигнал убывает.

    Идём от вершины в сторону direction (-1 — влево, +1 — вправо) и
    запоминаем самую низкую точку спуска. Спуск заканчивается, как только
    сигнал начал расти или достигнут край массива.

    Правило значимости целиком описано в docs/CONTRACTS_RU.md; в Python и в
    ядре C++ оно реализовано одинаково.
    """
    top = float(y[idx])
    lowest = top
    j = idx
    n = y.size
    while True:
        nj = j + direction
        if nj < 0 or nj >= n:
            break
        value = float(y[nj])
        if value < lowest:
            lowest = value
            j = nj
            continue
        if value == lowest:
            j = nj
            continue
        break
    return lowest


def _prominence(y: np.ndarray, idx: int) -> float:
    """Значимость пика: высота минус большее из двух ден (по склонам)."""
    top = float(y[idx])
    left = _valley_level(y, idx, -1)
    right = _valley_level(y, idx, +1)
    return top - max(left, right)


def find_peaks_prominence(
    y: np.ndarray,
    height: float | None = None,
    prominence: float | None = None,
    distance: int = 0,
) -> tuple[np.ndarray, np.ndarray]:
    """Локальные максимумы сигнала со значимостью по собственному правилу.

    Отличие от scipy.signal.find_peaks: значимость считается по дну склона
    (спуск до локального минимума), а не по краям массива. Правило общее для
    Python-конвейера и ядра C++, поэтому окно и отчёт дают одинаковые числа.

    Параметры:
        height: минимальная высота вершины (в единицах сигнала);
        prominence: минимальная значимость;
        distance: минимальное расстояние между пиками (в точках); из близких
            пиков остаётся самый высокий.
    """
    y = np.asarray(y, dtype=float)
    n = y.size
    indices: list[int] = []
    if n >= 3:
        i = 1
        while i < n - 1:
            if y[i] > y[i - 1]:
                j = i
                while j + 1 < n - 1 and y[j + 1] == y[i]:
                    j += 1
                if y[j] > y[j + 1]:
                    indices.append((i + j) // 2)
                i = j + 1
                continue
            i += 1

    prominences = np.asarray([_prominence(y, idx) for idx in indices], dtype=float)

    keep: list[int] = []
    for idx, prom in zip(indices, prominences):
        if height is not None and y[idx] < height:
            continue
        if prominence is not None and prom < prominence:
            continue
        keep.append(idx)

    prom_by_index = dict(zip(indices, prominences.tolist()))
    selected = keep
    if distance and distance > 1 and keep:
        # Из близких пиков оставляем самый высокий (при равенстве — левый).
        ordered = sorted(keep, key=lambda idx: (-float(y[idx]), idx))
        picked: list[int] = []
        for idx in ordered:
            if all(abs(idx - other) >= distance for other in picked):
                picked.append(idx)
        selected = sorted(picked)

    return (
        np.asarray(selected, dtype=int),
        np.asarray([prom_by_index[int(i)] for i in selected], dtype=float),
    )


def _crossings_at_level(
    x: np.ndarray, y: np.ndarray, idx: int, level: float
) -> tuple[float, float, int, int, bool, bool]:
    """Пересечения уровня с сигналом слева и справа от вершины.

    Возвращает (x_слева, x_справа, индекс_слева, индекс_справа, найдено_слева,
    найдено_справа); если пересечения нет — координата равна nan.
    """
    n = y.size
    left_x = float("nan")
    right_x = float("nan")
    left_index = idx
    right_index = idx
    left_found = False
    right_found = False
    for i in range(idx, 0, -1):
        if y[i] <= level <= y[i + 1]:
            y0, y1 = float(y[i]), float(y[i + 1])
            left_x = float(x[i]) if y1 == y0 else float(
                x[i] + (level - y0) * (x[i + 1] - x[i]) / (y1 - y0)
            )
            left_index = i
            left_found = True
            break
    for i in range(idx, n - 1):
        if y[i] >= level >= y[i + 1]:
            y0, y1 = float(y[i]), float(y[i + 1])
            right_x = float(x[i]) if y1 == y0 else float(
                x[i] + (level - y0) * (x[i + 1] - x[i]) / (y1 - y0)
            )
            right_index = i
            right_found = True
            break
    return left_x, right_x, left_index, right_index, left_found, right_found


def _half_height_width(
    x: np.ndarray,
    y: np.ndarray,
    idx: int,
    base_level: float | None = None,
) -> tuple[float, float, float]:
    """Ширина на половине высоты относительно локального базиса.

    Возвращает (fwhm, левый край, правый край). Базис — уровень, от которого
    отсчитывается половина высоты: по умолчанию это дно по склонам (своё
    правило, одинаковое с ядром C++), при заданном base_level — он и
    используется.
    """
    if base_level is None:
        left = _valley_level(y, idx, -1)
        right = _valley_level(y, idx, +1)
        base_level = max(left, right)
    peak_value = float(y[idx])
    half = base_level + 0.5 * (peak_value - base_level)
    left_x, right_x, _, _, left_found, right_found = _crossings_at_level(x, y, idx, half)
    if not left_found or not right_found:
        return float("nan"), float("nan"), float("nan")
    return float(right_x - left_x), left_x, right_x


def _interp_cross(x0: float, y0: float, x1: float, y1: float, level: float) -> float:
    if y1 == y0:
        return float(x0)
    return float(x0 + (level - y0) * (x1 - x0) / (y1 - y0))


def detect_peaks(
    x: np.ndarray,
    y_detection: np.ndarray,
    y_raw: np.ndarray,
    background: np.ndarray,
    peaks_cfg: dict,
    wavelength_A: float | None = None,
    snr_cfg: dict | None = None,
) -> list[dict]:
    """Ищет пики в сигнале детекции и считает их характеристики.

    Порог высоты задаётся явно: ``threshold_mode = 'fraction'`` (доля от
    максимума сигнала детекции) или ``'absolute'`` (в единицах интенсивности).
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y_detection, dtype=float)
    cfg = peaks_cfg or {}

    mode = (cfg.get("threshold_mode", "fraction") or "fraction").lower()
    ymax = float(np.max(y)) if y.size else 0.0
    if mode == "fraction":
        frac = float(cfg.get("min_height_fraction", 0.02))
        height = frac * ymax
    elif mode == "absolute":
        height = float(cfg.get("min_height", 0.0))
    else:
        raise ValueError(
            f"неизвестный threshold_mode '{mode}'; доступны: fraction, absolute"
        )

    prominence_fraction = cfg.get("min_prominence_fraction")
    if prominence_fraction is not None:
        prominence = float(prominence_fraction) * ymax
    else:
        prominence = float(cfg.get("min_prominence", 0.0))

    min_distance_deg = float(cfg.get("min_distance_deg", 0.3))
    if x.size > 1:
        step = float(np.median(np.diff(x)))
    else:
        step = 1.0
    distance_pts = max(1, int(round(min_distance_deg / max(step, 1e-9))))

    indices, prominences = find_peaks_prominence(
        y, height=height, prominence=prominence, distance=distance_pts
    )

    # шум: по «сырому» сигналу (до сглаживания) и по сигналу детекции
    sigma_before = noise_sigma_mad(np.asarray(y_raw, dtype=float) - np.asarray(background, dtype=float))
    sigma_after = noise_sigma_mad(y - np.asarray(background, dtype=float))

    fwhm_method = (cfg.get("fwhm_method", "half_height_local_base") or "").lower()
    use_base = fwhm_method == "half_height_local_base"

    rows: list[dict] = []
    for order, idx in enumerate(indices):
        prom = float(prominences[order]) if order < len(prominences) else float("nan")
        if use_base:
            # локальный базис: минимум сигнала в окне, где ширина ищется
            base_level, left, right = _local_base(x, y, int(idx), prom)
            fwhm, left_x, right_x = _half_height_width(x, y, int(idx), base_level)
        else:
            fwhm, left_x, right_x = _half_height_width(x, y, int(idx))
        two_theta = float(x[idx])
        height = float(y[idx])
        raw_height = float(y_raw[idx])
        bg_value = float(background[idx])
        snr_before = _snr(raw_height - bg_value, sigma_before)
        snr_after = _snr(height, sigma_after)
        d_value = None
        if wavelength_A:
            theta = math.radians(two_theta / 2.0)
            sin_theta = math.sin(theta)
            if sin_theta > 0:
                d_value = wavelength_A / (2.0 * sin_theta)
        rows.append({
            "index": int(order),
            "two_theta_deg": two_theta,
            "intensity": height,
            "prominence": prom,
            "fwhm_deg": float(fwhm),
            "width_method": fwhm_method,
            "left_base_two_theta_deg": left_x,
            "right_base_two_theta_deg": right_x,
            "d_A": d_value,
            "snr_before": snr_before,
            "snr_after": snr_after,
            "intensity_raw": raw_height,
            "background": bg_value,
            "intensity_corrected": float(y_raw[idx] - bg_value),
        })
    return rows


def _local_base(
    x: np.ndarray,
    y: np.ndarray,
    idx: int,
    prominence: float,
) -> tuple[float, float, float]:
    """Оценка локального базиса пика (дно) и границ окна."""
    if not np.isfinite(prominence) or prominence <= 0:
        level = 0.0
    else:
        level = float(y[idx]) - prominence
    top = float(y[idx])
    valley = max(_valley_level(y, idx, -1), _valley_level(y, idx, +1))
    first_level = valley + 0.5 * (top - valley)
    _, _, left_index, right_index, left_found, right_found = _crossings_at_level(
        x, y, idx, first_level
    )
    if left_found and right_found:
        lo = max(0, left_index - 3)
        hi = min(y.size, right_index + 4)
    else:
        lo = max(0, idx - 5)
        hi = min(y.size, idx + 6)
    window = y[lo:hi]
    if window.size == 0:
        return level, float(x[lo]), float(x[hi - 1])
    base = float(np.min(window))
    # базис = минимум дна, но не выше уровня «пик − значимость»
    base = min(base, level) if np.isfinite(level) else base
    return base, float(x[lo]), float(x[hi - 1])


def _snr(signal: float, sigma: float) -> float:
    if not np.isfinite(sigma) or sigma <= 0:
        return float("nan")
    return float(signal / sigma)


def integrated_area(
    x: np.ndarray,
    y: np.ndarray,
    left_x: float,
    right_x: float,
) -> float:
    """Площадь пика (интеграл сигнала между границами)."""
    mask = (x >= left_x) & (x <= right_x)
    if np.sum(mask) < 3:
        return float("nan")
    return trapezoid(y[mask], x[mask])


def peak_area_from_profile(
    x: np.ndarray,
    y: np.ndarray,
    center: float,
    fwhm: float,
    n_fwhm: float = 4.0,
) -> float:
    """Площадь пика по интегралу профиля в окке ±n_fwhm (для проверок)."""
    half = max(n_fwhm * fwhm, 3 * float(np.median(np.diff(x))))
    mask = (x >= center - half) & (x <= center + half)
    if np.sum(mask) < 3:
        return float("nan")
    return trapezoid(y[mask], x[mask])


def signal_statistics(x: np.ndarray, y: np.ndarray) -> dict:
    """Сводка по сигналу (используется в отчётах)."""
    y = np.asarray(y, dtype=float)
    if y.size == 0:
        return {}
    return {
        "n_points": int(y.size),
        "max": float(np.max(y)),
        "min": float(np.min(y)),
        "mean": float(np.mean(y)),
        "median": float(np.median(y)),
        "integral": trapezoid(y, x),
        "noise_sigma_mad": noise_sigma_mad(y),
    }
