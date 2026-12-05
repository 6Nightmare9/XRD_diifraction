"""Кристаллографические и профильные функции.

* метрический тензор и d(hkl) для кубической, тетрагональной, ортогональной,
  гексагональной, ромбоэдрической, моноклинной и триклинальной систем;
* закон Брэгга: 2θ = 2·arcsin(λ / 2d);
* нормированные на единичную площадь (по 2θ в градусах) профильные функции
  псевдо-Войга и Томпсона–Кокса–Хастингса;
* генерация разрешённых отражений с учётом систематических погашений.
"""

from __future__ import annotations

import math
from typing import Iterable, Sequence

import numpy as np

DEG = math.pi / 180.0
FWHM_TO_SIGMA = 1.0 / (2.0 * math.sqrt(2.0 * math.log(2.0)))   # 1/2.3548
SIGMA_TO_FWHM = 2.0 * math.sqrt(2.0 * math.log(2.0))
TCH_MIX_FACTOR = 1.36603
TCH_MIX_OFFSET = 0.36603

CRYSTAL_SYSTEMS = (
    "cubic",
    "tetragonal",
    "orthorhombic",
    "hexagonal",
    "rhombohedral",
    "monoclinic",
    "triclinic",
)

# независимые параметры ячейки для каждой кристаллической системы
CRYSTAL_CELL_PARAMS = {
    "cubic": ("a",),
    "tetragonal": ("a", "c"),
    "orthorhombic": ("a", "b", "c"),
    "hexagonal": ("a", "c"),
    "rhombohedral": ("a", "alpha"),
    "monoclinic": ("a", "b", "c", "beta"),
    "triclinic": ("a", "b", "c", "alpha", "beta", "gamma"),
}

# --- метрика ----------------------------------------------------------------

def metric_tensor(crystal_system: str, cell: dict) -> np.ndarray:
    """Метрический тензор G (Å²) для заданной системы и параметров ячейки.

    Тригональная система (пространственные группы 143…167) в гексагональных
    осях имеет тот же метрический тензор, что и гексагональная, поэтому
    ``trigonal`` принимается как её синоним.
    """
    cs = (crystal_system or "cubic").lower()
    if cs == "trigonal":
        cs = "hexagonal"
    a = float(cell["a"])
    if cs == "cubic":
        return np.diag([a * a, a * a, a * a])
    if cs == "tetragonal":
        c = float(cell["c"])
        return np.diag([a * a, a * a, c * c])
    if cs == "orthorhombic":
        b = float(cell.get("b", a))
        c = float(cell["c"])
        return np.diag([a * a, b * b, c * c])
    if cs == "hexagonal":
        c = float(cell["c"])
        return np.array([[a * a, -0.5 * a * a, 0.0],
                         [-0.5 * a * a, a * a, 0.0],
                         [0.0, 0.0, c * c]])
    if cs == "rhombohedral":
        alpha = float(cell.get("alpha", 90.0))
        ca = math.cos(alpha * DEG)
        return a * a * np.array([[1.0, ca, ca], [ca, 1.0, ca], [ca, ca, 1.0]])
    if cs == "monoclinic" or cs == "triclinic":
        b = float(cell.get("b", a))
        c = float(cell["c"])
        alpha = float(cell.get("alpha", 90.0))
        beta = float(cell.get("beta", 90.0))
        gamma = float(cell.get("gamma", 90.0))
        ca = math.cos(alpha * DEG)
        cb = math.cos(beta * DEG)
        cg = math.cos(gamma * DEG)
        # G = [[a², ab·cosγ, ac·cosβ], [ab·cosγ, b², bc·cosα], [ac·cosβ, bc·cosα, c²]]
        return np.array([[a * a, a * b * cg, a * c * cb],
                         [a * b * cg, b * b, b * c * ca],
                         [a * c * cb, b * c * ca, c * c]])
    raise ValueError(f"неизвестная кристаллическая система: {crystal_system!r}")


def cell_parameters(crystal_system: str, cell: dict) -> dict:
    """Приводит параметры ячейки к полному виду (a, b, c, α, β, γ)."""
    cs = (crystal_system or "cubic").lower()
    a = float(cell["a"])
    if cs == "trigonal":
        cs = "hexagonal"
    if cs == "cubic":
        b, c, al, be, ga = a, a, 90.0, 90.0, 90.0
    elif cs == "tetragonal":
        b, c, al, be, ga = a, float(cell["c"]), 90.0, 90.0, 90.0
    elif cs == "orthorhombic":
        b, c, al, be, ga = float(cell.get("b", a)), float(cell["c"]), 90.0, 90.0, 90.0
    elif cs == "hexagonal":
        b, c, al, be, ga = a, float(cell["c"]), 90.0, 90.0, 120.0
    elif cs == "rhombohedral":
        al = float(cell.get("alpha", 90.0))
        b, c, be, ga = a, a, al, al
    elif cs == "monoclinic":
        b, c = float(cell.get("b", a)), float(cell["c"])
        be = float(cell.get("beta", 90.0))
        al, ga = 90.0, 90.0
    elif cs == "triclinic":
        b, c = float(cell.get("b", a)), float(cell["c"])
        al = float(cell.get("alpha", 90.0))
        be = float(cell.get("beta", 90.0))
        ga = float(cell.get("gamma", 90.0))
    else:
        raise ValueError(f"неизвестная кристаллическая система: {crystal_system!r}")
    return {
        "a": a, "b": b, "c": c,
        "alpha": al, "beta": be, "gamma": ga,
    }


def cell_volume(crystal_system: str, cell: dict) -> float:
    """Объём ячейки V = √det(G) (Å³)."""
    g = metric_tensor(crystal_system, cell)
    det = float(np.linalg.det(g))
    return math.sqrt(det) if det > 0 else float("nan")


def d_spacing(crystal_system: str, cell: dict, hkl: Sequence[int]) -> float:
    """Межплоскостное расстояние d(hkl) в Å."""
    g = metric_tensor(crystal_system, cell)
    h = np.array([float(hkl[0]), float(hkl[1]), float(hkl[2])])
    inv = np.linalg.inv(g)
    inv_d2 = float(h @ inv @ h)
    if inv_d2 <= 0:
        return float("inf")
    return 1.0 / math.sqrt(inv_d2)


def two_theta_bragg(d_A: float, wavelength_A: float) -> float | None:
    """2θ (градусы) по закону Брэгга; None, если отражение не наблюдаемо."""
    if d_A is None or d_A <= 0:
        return None
    sin_theta = wavelength_A / (2.0 * d_A)
    if sin_theta >= 1.0:
        return None
    return 2.0 * math.degrees(math.asin(sin_theta))


def fwhm_to_sigma(fwhm: float) -> float:
    return fwhm * FWHM_TO_SIGMA


# --- профильные функции ------------------------------------------------------

def pseudo_voigt(x: np.ndarray, center: float, fwhm: float, mixing: float) -> np.ndarray:
    """Псевдо-Войг, нормированный на единичную площадь по оси 2θ (градусы).

    P(x) = (1-η)·G(x; σ) + η·L(x; Γ),  σ = Γ/2.3548,
    G(x; σ) = exp(-(x-x0)²/(2σ²)) / (σ√(2π)),
    L(x; Γ) = (Γ/2) / (π·((x-x0)² + (Γ/2)²)).

    η — доля лоренцевой компоненты, Γ — полная ширина на половине высоты (2θ,°).
    Интеграл по x (в градусах) равен 1, поэтому коэффициент отражения — это
    интегральная интенсивность в единицах «интенсивность·градус».
    """
    x = np.asarray(x, dtype=float)
    fwhm = max(float(fwhm), 1e-9)
    eta = float(min(max(mixing, 0.0), 1.0))
    sigma = fwhm_to_sigma(fwhm)
    dx = x - center
    gauss = np.exp(-0.5 * (dx / sigma) ** 2) / (sigma * math.sqrt(2.0 * math.pi))
    gamma_half = 0.5 * fwhm
    lorentz = gamma_half / (math.pi * (dx * dx + gamma_half * gamma_half))
    return (1.0 - eta) * gauss + eta * lorentz


def _tch_pseudo_voigt(x: np.ndarray, center: float, fwhm: float, mixing: float) -> np.ndarray:
    """Псевдо-Войг с преобразованной нормировкой ТЧ (TCH-1)."""
    x = np.asarray(x, dtype=float)
    fwhm = max(float(fwhm), 1e-9)
    eta = float(min(max(mixing, 0.0), 1.0))
    # TCH: доля лоренцевой компоненты псевдо-Войга для свёртки гауссова и лоренцева
    eta_tch = TCH_MIX_FACTOR * (eta - TCH_MIX_OFFSET)
    eta_tch = min(max(eta_tch, 0.0), 1.0)
    sigma = fwhm_to_sigma(fwhm)
    dx = x - center
    gauss = np.exp(-0.5 * (dx / sigma) ** 2) / (sigma * math.sqrt(2.0 * math.pi))
    gamma_half = 0.5 * fwhm
    lorentz = gamma_half / (math.pi * (dx * dx + gamma_half * gamma_half))
    return (1.0 - eta_tch) * gauss + eta_tch * lorentz


def _measure_fwhm(x: np.ndarray, y: np.ndarray, center: float) -> float:
    """Численная ширина на половине высоты пика (линейная интерполяция)."""
    peak = float(np.max(y))
    half = 0.5 * peak
    idx = int(np.argmin(np.abs(x - center)))
    left = None
    for i in range(idx, 0, -1):
        if y[i] <= half <= y[i + 1]:
            left = _interp_cross(x[i], y[i], x[i + 1], y[i + 1], half)
            break
    right = None
    for i in range(idx, x.size - 1):
        if y[i] >= half >= y[i + 1]:
            right = _interp_cross(x[i], y[i], x[i + 1], y[i + 1], half)
            break
    if left is None or right is None:
        return float("nan")
    return float(right - left)


def _interp_cross(x0: float, y0: float, x1: float, y1: float, level: float) -> float:
    if y1 == y0:
        return float(x0)
    return float(x0 + (level - y0) * (x1 - x0) / (y1 - y0))


def thompson_cox_hastings(
    x: np.ndarray,
    center: float,
    fwhm: float,
    mixing: float,
    n_iter: int = 3,
) -> np.ndarray:
    """Профиль Томпсона–Кокса–Хастингса (TCH), нормирован на единичную площадь.

    Построение (документированное в README):
      1. Смешивание пересчитывается по соотношению TCH (TCH-1)
         η_TCH = 1.36603·(η − 0.36603).
      2. Ширины подбираются так, чтобы полная ширина полученного профиля
         совпадала с заданной FWHM: масштабирование корректируется численно
         (итеративно, не более n_iter раз) по измеренной ширине профиля.
      3. Полученная сумма нормирована на единичную площадь по 2θ.
    """
    x = np.asarray(x, dtype=float)
    fwhm = max(float(fwhm), 1e-9)
    eta = float(min(max(mixing, 0.0), 1.0))
    scale = 1.0
    profile = _tch_pseudo_voigt(x, center, fwhm, eta)
    for _ in range(max(1, n_iter)):
        measured = _measure_fwhm(x, profile, center)
        if not np.isfinite(measured) or measured <= 0:
            break
        factor = fwhm / measured
        if abs(factor - 1.0) < 1e-6:
            break
        scale *= factor
        profile = _tch_pseudo_voigt(x, center, fwhm * scale, eta)
    area = np.trapezoid(profile, x) if hasattr(np, "trapezoid") else np.trapz(profile, x)
    if area > 0:
        profile = profile / area
    return profile


def profile_function(model: str):
    """Возвращает функцию профиля по имени модели."""
    model = (model or "pseudo_voigt").lower()
    if model in {"pseudo_voigt", "pv"}:
        return pseudo_voigt
    if model in {"thompson_cox_hastings", "tch"}:
        return thompson_cox_hastings
    raise ValueError(
        f"неизвестная модель профиля '{model}'; доступны: pseudo_voigt, thompson_cox_hastings"
    )


# --- систематические погашения ---------------------------------------------

def reflection_allowed(hkl: Sequence[int], centering: str | None = None,
                       extinction: str | None = None) -> bool:
    """Проверка систематических погашений по типу центрировки и «алмазному» правилу."""
    h, k, l = (int(v) for v in hkl)
    c = (centering or "P").upper()
    if c == "F":
        if not (h % 2 == k % 2 == l % 2):
            return False
    elif c == "I":
        if (h + k + l) % 2 != 0:
            return False
    elif c == "A":
        if (k + l) % 2 != 0:
            return False
    elif c == "B":
        if (h + l) % 2 != 0:
            return False
    elif c == "C":
        if (h + k) % 2 != 0:
            return False
    elif c == "R":
        if (-h + k + l) % 3 != 0:
            return False
    ext = (extinction or "").lower()
    if ext == "diamond":
        all_odd = (h % 2) and (k % 2) and (l % 2)
        all_even = (h % 2 == 0) and (k % 2 == 0) and (l % 2 == 0)
        if all_odd:
            return True
        if all_even:
            return (h + k + l) % 4 == 0
        return False
    return True


def generate_hkl(
    crystal_system: str,
    centering: str | None = None,
    extinction: str | None = None,
    max_index: int = 6,
    min_d_ratio: float = 0.12,
) -> list[tuple[int, int, int]]:
    """Генерирует список разрешённых hkl (симметричные эквиваленты не отбрасываются,
    они дают семейства линий)."""
    seen: list[tuple[int, int, int]] = []
    for h in range(0, max_index + 1):
        for k in range(0, max_index + 1):
            for l in range(0, max_index + 1):
                if h == 0 and k == 0 and l == 0:
                    continue
                if not reflection_allowed((h, k, l), centering, extinction):
                    continue
                seen.append((h, k, l))
    return seen


def symmetry_equivalents(hkl: Sequence[int], crystal_system: str) -> list[tuple[int, int, int]]:
    """Симметрично эквивалентные отражения (для кубической системы — перестановки
    и знаки; для остальных — сам hkl)."""
    h, k, l = (int(v) for v in hkl)
    cs = (crystal_system or "cubic").lower()
    if cs != "cubic":
        return [(h, k, l)]
    base = [h, k, l]
    variants = set()
    for perm in {(base[0], base[1], base[2]), (base[0], base[2], base[1]),
                 (base[1], base[0], base[2]), (base[1], base[2], base[0]),
                 (base[2], base[0], base[1]), (base[2], base[1], base[0])}:
        for sx in (1, -1):
            for sy in (1, -1):
                for sz in (1, -1):
                    cand = (sx * perm[0], sy * perm[1], sz * perm[2])
                    if cand[0] >= 0 and cand[1] >= 0 and cand[2] >= 0:
                        variants.add(cand)
    return sorted(variants)


def multiplicity(hkl: Sequence[int], crystal_system: str) -> int:
    """Кратность отражения (число симметричных эквивалентов) в кубической ячейке."""
    h, k, l = (int(v) for v in hkl)
    cs = (crystal_system or "cubic").lower()
    if cs != "cubic":
        return 1
    vals = sorted([abs(h), abs(k), abs(l)], reverse=True)
    zeros = sum(1 for v in vals if v == 0)
    if zeros == 2:                      # (h00)
        return 6 if vals[0] else 1
    if zeros == 1:                      # (hk0) или (hh0)
        return 12 if vals[0] == vals[1] else 24
    if vals[0] == vals[1] == vals[2]:    # (hhh)
        return 8
    if vals[0] == vals[1] or vals[1] == vals[2]:
        return 24                       # (hhl) или (hkk)
    return 48                           # (hkl) общего положения


def reflection_rows(
    crystal_system: str,
    cell: dict,
    hkl_list: Iterable[Sequence[int]],
    wavelength_A: float,
) -> list[dict]:
    """Строки отражений: d, 2θ, кратность."""
    rows = []
    for hkl in hkl_list:
        d = d_spacing(crystal_system, cell, hkl)
        tt = two_theta_bragg(d, wavelength_A)
        if tt is None:
            continue
        rows.append({
            "hkl": [int(hkl[0]), int(hkl[1]), int(hkl[2])],
            "d_A": d,
            "two_theta_calc_deg": tt,
            "multiplicity": multiplicity(hkl, crystal_system),
        })
    return rows


def instrument_fwhm_deg(
    two_theta_deg: np.ndarray | float,
    model: str = "constant",
    params: dict | None = None,
) -> np.ndarray:
    """Инструментальное уширение (2θ,°) отдельно от вклада образца.

    ``constant``  — постоянная ширина (FWHM,°);
    ``caglioti``  — √(U·tan²θ + V·tanθ + W) (Caglioti);
    ``none``      — поправка отсутствует.
    """
    params = params or {}
    tt = np.asarray(two_theta_deg, dtype=float)
    theta = 0.5 * tt * DEG
    name = (model or "none").lower()
    if name == "constant":
        return np.full_like(tt, float(params.get("fwhm_deg", 0.0)))
    if name == "caglioti":
        u = float(params.get("U", 0.0))
        v = float(params.get("V", 0.0))
        w = float(params.get("W", 0.0))
        return np.sqrt(np.clip(u * np.tan(theta) ** 2 + v * np.tan(theta) + w, 0, None)) / DEG
    if name == "none":
        return np.zeros_like(tt)
    raise ValueError(f"неизвестная модель инструментального уширения '{model}'")


def williamson_hall_fwhm(
    two_theta_deg: np.ndarray | float,
    size_nm: float,
    strain: float,
    wavelength_A: float,
    K: float = 0.9,
    instrument_fwhm_deg: float = 0.0,
    instrument_model: str = "constant",
    instrument_params: dict | None = None,
) -> np.ndarray:
    """FWHM (2θ,°) по модели Уильямсона–Холла (квадратичное суммирование).

    β² = (λ·D / (K·cosθ))² + (4·ε·tanθ)² + β_inst²,
    где β и β_inst — в радианах, θ = 2θ/2, D — в Å (1 нм = 10 Å).
    """
    tt = np.asarray(two_theta_deg, dtype=float)
    theta = 0.5 * tt * DEG
    size_A = float(size_nm) * 10.0
    size_term = K * wavelength_A / (size_A * np.cos(theta))      # рад
    strain_term = 4.0 * float(strain) * np.tan(theta)            # рад
    beta = np.sqrt(size_term ** 2 + strain_term ** 2)
    inst = np.zeros_like(beta)
    model = (instrument_model or "constant").lower()
    params = instrument_params or {}
    if model == "constant":
        inst = np.full_like(beta, float(params.get("fwhm_deg", instrument_fwhm_deg)) * DEG)
    elif model == "caglioti":
        u = float(params.get("U", 0.0))
        v = float(params.get("V", 0.0))
        w = float(params.get("W", 0.0))
        inst = np.sqrt(np.clip(u * np.tan(theta) ** 2 + v * np.tan(theta) + w, 0, None))
    elif model == "none":
        inst = np.zeros_like(beta)
    else:
        raise ValueError(f"неизвестная модель инструментального уширения '{model}'")
    return np.sqrt(beta ** 2 + inst ** 2) / DEG
