"""Вычитание фона: SNIP, FFT+Savitzky–Golay, полином Лежандра, ручные опоры.

Все методы возвращают вектор фона той же длины, что и профиль, и работают
с неравномерной сеткой (где это оговорено в описании метода).
"""

from __future__ import annotations

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.signal import savgol_filter

from .utils import trapezoid

BACKGROUND_METHODS = ("snip", "fft_savgol", "polynomial", "manual")

METHOD_INFO = {
    "snip": {
        "title": "SNIP (Ryan et al., 1988)",
        "description": (
            "Итеративное сглаживание профиля скользящим средним с одновременным "
            "ограничением снизу: фон — нижняя огибающая сглаженного сигнала. "
            "Пики «срезаются», дно остаётся."
        ),
        "applicability": (
            "Подходит для гладкого фона и изолированных пиков; на closely located "
            "линиях (Δ2θ < окна сглаживания) занижает фон между пиками."
        ),
        "params": "iterations (число итераций), window_deg (окно сглаживания, 2θ)",
    },
    "fft_savgol": {
        "title": "FFT + Savitzky–Golay (низкочастотная огибающая)",
        "description": (
            "Профиль переводится на равномерную сетку, из него БПФ оставляет только "
            "низкочастотную часть (ниже отсечки cutoff); пики при этом обрезаются "
            "до уровня огибающей, и операция повторяется несколько раз."
        ),
        "applicability": (
            "Требует (пере)интерполяции на равномерную сетку; хорош для сильно "
            "изменяющегося фона. Число окна FFT кратно длине сигнала."
        ),
        "params": (
            "cutoff (доля частоты Найквиста), iterations, savgol_window_points, "
            "savgol_polyorder"
        ),
    },
    "polynomial": {
        "title": "Полином Лежандра с итеративным исключением пиков",
        "description": (
            "Фон — полином степени degree по ортогональным базисным полиномам "
            "Лежандра на [-1, 1]; точки выше текущей аппроксимации (пики) "
            "исключаются, и аппроксимация повторяется iterations раз."
        ),
        "applicability": (
            "Фон должен быть гладким и медленно меняющимся; при резком изменении "
            "фона нужен большой degree (переопределение)."
        ),
        "params": "degree, iterations, exclude_sigma (порог отбрасывания пиков, в σ)",
    },
    "manual": {
        "title": "Ручные опорные точки",
        "description": (
            "Пользователь задаёт точки (2θ, интенсивность) на фоне; между ними "
            "фон восстанавливается интерполяцией (linear или pchip)."
        ),
        "applicability": (
            "Требует ручного подбора опор; интерполяция не «поймает» крутой фон "
            "между соседними опорами."
        ),
        "params": "anchors ([{two_theta_deg, intensity}]), interpolation (linear|pchip)",
    },
}


def _moving_average(y: np.ndarray, window: int) -> np.ndarray:
    """Скользящее среднее с уменьшенным окном по краям (границы не «размазаны»)."""
    if window < 3:
        return y.copy()
    if window % 2 == 0:
        window += 1
    half = window // 2
    n = y.size
    out = np.empty(n, dtype=float)
    cumsum = np.concatenate(([0.0], np.cumsum(y)))
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out[i] = (cumsum[hi] - cumsum[lo]) / (hi - lo)
    return out


def snip_background(
    x: np.ndarray,
    y: np.ndarray,
    iterations: int = 25,
    window_deg: float = 1.0,
) -> np.ndarray:
    """SNIP: фон — нижняя огибающая сглаженного профиля."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.size < 5:
        return y.copy()
    span = float(x[-1] - x[0])
    if span <= 0:
        return y.copy()
    step = float(np.mean(np.diff(x)))
    window_pts = int(max(3, round(window_deg / max(step, 1e-9))))
    window_pts = min(window_pts, x.size - 1 if x.size % 2 == 0 else x.size)
    if window_pts % 2 == 0:
        window_pts -= 1
    window_pts = max(3, window_pts)

    background = y.copy()
    for it in range(max(1, int(iterations))):
        # окно плавно расширяется от малого к заданному
        frac = (it + 1) / max(1, int(iterations))
        w = int(round(3 + (window_pts - 3) * min(1.0, frac)))
        if w % 2 == 0:
            w += 1
        smoothed = _moving_average(background, w)
        background = np.minimum(background, smoothed)
    return background


def _resample_uniform(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Равномерная сетка по диапазону x (интерполяция)."""
    n = x.size
    xu = np.linspace(x[0], x[-1], n)
    yu = np.interp(xu, x, y)
    return xu, yu


def fft_savgol_background(
    x: np.ndarray,
    y: np.ndarray,
    cutoff: float = 0.05,
    iterations: int = 8,
    savgol_window_points: int = 21,
    savgol_polyorder: int = 3,
) -> np.ndarray:
    """Фон как низкочастотная (БПФ) огибающая профиля с обрезанием пиков."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    xu, yu = _resample_uniform(x, y)

    n = yu.size
    win = int(savgol_window_points)
    if win % 2 == 0:
        win += 1
    win = max(5, min(win, n - (1 - n % 2)))
    poly = int(min(savgol_polyorder, win - 1))

    current = yu.copy()
    for _ in range(max(1, int(iterations))):
        spectrum = np.fft.rfft(current)
        freqs = np.fft.rfftfreq(n, d=1.0)
        keep = freqs <= max(cutoff, 1e-6) * 0.5
        spectrum = spectrum * keep
        smooth = np.fft.irfft(spectrum, n=n)
        # обрезаем пики: где сигнал выше огибающей — заменяем на огибающую
        current = np.minimum(current, smooth)
        if win >= 5:
            current = savgol_filter(current, win, poly, mode="interp")
    # возвращаем на исходную (возможно неравномерную) сетку
    return np.interp(x, xu, current)


def polynomial_background(
    x: np.ndarray,
    y: np.ndarray,
    degree: int = 6,
    iterations: int = 12,
    exclude_sigma: float = 2.5,
) -> np.ndarray:
    """Фон — полином Лежандра с итеративным исключением пиков."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = x.size
    deg = int(min(max(1, degree), max(1, n - 1)))

    span = float(x[-1] - x[0])
    u = 2.0 * (x - x[0]) / span - 1.0 if span > 0 else np.zeros(n)
    vander = _legendre_vander(u, deg)

    keep = np.ones(n, dtype=bool)
    coeffs = np.zeros(deg + 1)
    for _ in range(max(1, int(iterations))):
        coeffs, *_ = np.linalg.lstsq(vander[keep], y[keep], rcond=None)
        fit = vander @ coeffs
        resid = y - fit
        scale = 1.4826 * float(np.median(np.abs(resid - np.median(resid))))
        if scale <= 0:
            break
        new_keep = resid < exclude_sigma * scale
        if new_keep.sum() < deg + 2:
            break
        if np.array_equal(new_keep, keep):
            keep = new_keep
            break
        keep = new_keep
    coeffs, *_ = np.linalg.lstsq(vander[keep], y[keep], rcond=None)
    return vander @ coeffs


def _legendre_vander(u: np.ndarray, degree: int) -> np.ndarray:
    """Матрица базисных полиномов Лежандра (рекуррентное вычисление)."""
    u = np.asarray(u, dtype=float)
    out = np.empty((u.size, degree + 1), dtype=float)
    out[:, 0] = 1.0
    if degree >= 1:
        out[:, 1] = u
    for k in range(2, degree + 1):
        out[:, k] = ((2 * k - 1) * u * out[:, k - 1] - (k - 1) * out[:, k - 2]) / k
    return out


def manual_background(
    x: np.ndarray,
    y: np.ndarray,
    anchors: list[dict] | None = None,
    interpolation: str = "linear",
) -> np.ndarray:
    """Фон по ручным опорным точкам."""
    x = np.asarray(x, dtype=float)
    if not anchors:
        raise ValueError(
            "метод фона 'manual' требует список anchors: [{'two_theta_deg':…, "
            "'intensity':…}, …]"
        )
    pts = sorted(
        (float(a["two_theta_deg"]), float(a["intensity"])) for a in anchors
    )
    ax = np.array([p[0] for p in pts], dtype=float)
    ay = np.array([p[1] for p in pts], dtype=float)
    if ax.size < 2:
        raise ValueError("для метода 'manual' нужно минимум две опорные точки")
    if interpolation == "pchip":
        bg = PchipInterpolator(ax, ay, extrapolate=True)(x)
    else:
        bg = np.interp(x, ax, ay)
    return np.asarray(bg, dtype=float)


def compute_background(
    x: np.ndarray,
    y: np.ndarray,
    method: str = "snip",
    params: dict | None = None,
) -> tuple[np.ndarray, list[str]]:
    """Вычисляет фон выбранным методом. Возвращает (фон, предупреждения)."""
    params = params or {}
    warnings: list[str] = []
    method = (method or "snip").lower()
    if method not in BACKGROUND_METHODS:
        raise ValueError(
            f"неизвестный метод фона '{method}'; доступны: {', '.join(BACKGROUND_METHODS)}"
        )
    if method == "snip":
        p = params.get("snip", {}) or {}
        bg = snip_background(
            x, y, iterations=int(p.get("iterations", 25)),
            window_deg=float(p.get("window_deg", 1.0)),
        )
    elif method == "fft_savgol":
        p = params.get("fft_savgol", {}) or {}
        bg = fft_savgol_background(
            x, y,
            cutoff=float(p.get("cutoff", 0.05)),
            iterations=int(p.get("iterations", 8)),
            savgol_window_points=int(p.get("savgol_window_points", 21)),
            savgol_polyorder=int(p.get("savgol_polyorder", 3)),
        )
    elif method == "polynomial":
        p = params.get("polynomial", {}) or {}
        bg = polynomial_background(
            x, y,
            degree=int(p.get("degree", 6)),
            iterations=int(p.get("iterations", 12)),
            exclude_sigma=float(p.get("exclude_sigma", 2.5)),
        )
    else:  # manual
        p = params.get("manual", {}) or {}
        bg = manual_background(
            x, y,
            anchors=p.get("anchors", []),
            interpolation=str(p.get("interpolation", "linear")),
        )
        warnings.append(
            "фон задан вручную: результат зависит от корректности опорных точек"
        )
    return np.asarray(bg, dtype=float), warnings


def background_quality(x: np.ndarray, y: np.ndarray, bg: np.ndarray) -> dict:
    """Простые метрики качества фона (для отчёта и предупреждений)."""
    resid = np.asarray(y, dtype=float) - np.asarray(bg, dtype=float)
    span = float(x[-1] - x[0]) if x.size > 1 else 1.0
    # доля площади остаточного сигнала ниже фона (пере-вычитание)
    negative_area = float(np.sum(np.clip(-resid, 0, None)) * (span / max(resid.size - 1, 1)))
    positive_area = float(np.sum(np.clip(resid, 0, None)) * (span / max(resid.size - 1, 1)))
    return {
        "residual_integral_positive": positive_area,
        "residual_integral_negative": negative_area,
        "negative_fraction": float(
            np.sum(resid < 0) / max(resid.size, 1)
        ),
        "background_area": float(trapezoid(bg, x)),
    }
