#!/usr/bin/env python3
"""Расширенный синтетический набор для численной валидации ядра.

Задача набора: дать ядру набор кривых с ИЗВЕСТНОЙ истиной, на котором видно
не только «сработало/не сработало», но и КАК ИМЕННО ломается разложение:
пропускает ли реальную вторую компоненту, делит ли одиночный пик, хороша ли
общая кривая при плохих индивидуальных площадях.

Принципы набора:

1. Аналитический сигнал строится НЕПОСРЕДСТВЕННО на каждой угловой сетке
   случая. Интерполяция «сверхточной» кривой не используется: она добавила бы
   экспериментальное разрешение, которого в измерении нет (проверка
   интерполяции — в acceptance/full_curve_ext/verify_truth.py).
2. Всё детерминировано: seed, единицы, параметры — в JSON истины.
3. Два набора: CI (малый, детерминированный) и EXT (расширенный, для
   исследовательского сравнения). Набор EXT делится на TUNE (калибровка
   порога выбора модели) и HOLDOUT (итоговая оценка) — деление по
   детерминированному хэшу имени, поэтому оно одинаково при любом порядке.
4. Формы сигналов покрывают обязательные типы: профиль без пиков, одиночный
   симметричный пик, одиночный асимметричный пик, разрешённая пара, пара с
   плечом, практически неразрешимая пара, слабая компонента около сильной,
   физический дублет излучения, несколько групп на одной кривой.

Запуск:
    python3 tools/make_synthetic_set_ext.py [--out acceptance/full_curve_ext]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Единицы набора: 2θ в градусах, интенсивности в counts, площадь в counts·° 2θ.
UNITS = {
    "two_theta": "degree",
    "intensity": "counts",
    "area": "counts*degree",
    "fwhm": "degree",
    "noise_sigma": "counts",
}

# Доля гауссовой составляющей псевдо-Войга в наборе. Совпадает с умолчанием
# ядра (xrd::CurveFitOptions::mixing), иначе истина была бы вне семейства
# моделей ядра и сравнение теряло бы смысл.
MIXING = 0.5

SQRT_2LN2 = 2.0 * math.sqrt(2.0 * math.log(2.0))


# ---------------------------------------------------------------------------
# Профильные функции (независимая реализация, НЕ вызов ядра)
# ---------------------------------------------------------------------------

def pseudo_voigt(x: np.ndarray, center: float, fwhm: float,
                 mixing: float = MIXING) -> np.ndarray:
    """Псевдо-Войг с единичной площадью (та же математика, что в ядре)."""
    width = max(float(fwhm), 1e-9)
    eta = min(max(float(mixing), 0.0), 1.0)
    sigma = width / SQRT_2LN2
    dx = np.asarray(x, dtype=float) - center
    gauss = np.exp(-0.5 * (dx / sigma) ** 2) / (sigma * math.sqrt(2.0 * math.pi))
    half = 0.5 * width
    lorentz = half / (math.pi * (dx * dx + half * half))
    return (1.0 - eta) * gauss + eta * lorentz


def split_normal(x: np.ndarray, center: float, sigma_left: float,
                 sigma_right: float) -> np.ndarray:
    """Асимметричный пик: разделённая гауссова с разными полуширинами.

    Единичная площадь; гладкий в вершине (обе ветви совпадают при x = center).
    Ширина на половине высоты слева — 2*sqrt(2 ln 2)*sigma_L, справа —
    2*sqrt(2 ln 2)*sigma_R.
    """
    sigma_left = max(float(sigma_left), 1e-12)
    sigma_right = max(float(sigma_right), 1e-12)
    dx = np.asarray(x, dtype=float) - center
    sigma = np.where(dx < 0.0, sigma_left, sigma_right)
    norm = 2.0 / (math.sqrt(2.0 * math.pi) * (sigma_left + sigma_right))
    return norm * np.exp(-0.5 * (dx / sigma) ** 2)


def component_profile(x: np.ndarray, peak: dict) -> np.ndarray:
    """Профиль одной компоненты по её описанию (единичная площадь * area)."""
    if peak["shape"] == "voigt":
        unit = pseudo_voigt(x, peak["two_theta"], peak["fwhm"], peak.get("mixing", MIXING))
    elif peak["shape"] == "split_normal":
        unit = split_normal(x, peak["two_theta"], peak["sigma_left"], peak["sigma_right"])
    else:
        raise ValueError("неизвестная форма компоненты: " + str(peak.get("shape")))
    return peak["area"] * unit


def background_value(x: np.ndarray, background: dict) -> np.ndarray:
    """Фон: постоянная + наклон + кривизна."""
    x = np.asarray(x, dtype=float)
    return (background["level"]
            + background["slope"] * x
            + background.get("curvature", 0.0) * x * x)


def analytic_profile(x: np.ndarray, case: dict) -> np.ndarray:
    """Аналитический сигнал случая БЕЗ шума (фон + компоненты)."""
    value = background_value(x, case["background"])
    for peak in case["peaks"]:
        value = value + component_profile(x, peak)
    return value


# ---------------------------------------------------------------------------
# Независимое пересчитывание истинных величин
# ---------------------------------------------------------------------------

def half_max_crossings(x: np.ndarray, y: np.ndarray):
    """Обе границы пересечения уровня половины высоты (линейная интерполяция).

    Собственная реализация: значения ядра не вызываются.
    """
    peak = float(np.max(y))
    level = 0.5 * peak
    # Вершина ищется явно: обход от края находил ОБЕ границы с одной
    # стороны (для асимметричного пика это давало нулевую ширину).
    top = int(np.argmax(y))
    left = right = None
    for i in range(top, 0, -1):
        if y[i - 1] <= level < y[i]:
            y0, y1 = y[i - 1], y[i]
            left = x[i - 1] + (level - y0) * (x[i] - x[i - 1]) / (y1 - y0)
            break
    for i in range(top, len(x) - 1):
        if y[i] >= level > y[i + 1]:
            y0, y1 = y[i], y[i + 1]
            right = x[i] + (level - y0) * (x[i + 1] - x[i]) / (y1 - y0)
            break
    return left, right


def half_max_span(x: np.ndarray, y: np.ndarray) -> float:
    """Ширина на половине высоты по пересечениям уровня."""
    left, right = half_max_crossings(x, y)
    if left is None or right is None:
        return 0.0
    return float(right - left)


def truth_widths(peak: dict):
    """Истинная ширина компоненты: пересчёт по формулам (полумаксимум).

    Возвращает (fwhm, fwhm_left, fwhm_right) для изолированной компоненты.
    """
    if peak["shape"] == "voigt":
        fwhm = float(peak["fwhm"])
        return fwhm, fwhm, fwhm
    sigma_l = float(peak["sigma_left"])
    sigma_r = float(peak["sigma_right"])
    span = 12.0 * max(sigma_l, sigma_r)
    grid = np.linspace(peak["two_theta"] - span, peak["two_theta"] + span, 200001)
    profile = component_profile(grid, peak)
    left, right = half_max_crossings(grid, profile)
    fwhm = 0.0 if (left is None or right is None) else float(right - left)
    return fwhm, SQRT_2LN2 * sigma_l, SQRT_2LN2 * sigma_r


def truth_area(peak: dict, fwhm_factor: float = 400.0) -> float:
    """Истинная площадь компоненты: численный интеграл её собственного профиля.

    Окно интегрирования — плюс/минус fwhm_factor ширин. При factor = 400
    обрезанный лоренцевский хвост даёт ошибку меньше 0.01 %, то есть численный
    интеграл воспроизводит заданную площадь практически точно.
    """
    if peak["shape"] == "voigt":
        span = fwhm_factor * float(peak["fwhm"])
    else:
        span = 25.0 * max(float(peak["sigma_left"]), float(peak["sigma_right"]))
    grid = np.linspace(peak["two_theta"] - span, peak["two_theta"] + span, 400001)
    profile = component_profile(grid, peak)
    return float(np.trapezoid(profile, grid))


def moment_width(peak: dict) -> float:
    """Эквивалентная гауссова ширина из моментов (независимая оценка)."""
    if peak["shape"] == "voigt":
        span = 40.0 * float(peak["fwhm"])
    else:
        span = 25.0 * max(float(peak["sigma_left"]), float(peak["sigma_right"]))
    grid = np.linspace(peak["two_theta"] - span, peak["two_theta"] + span, 400001)
    profile = component_profile(grid, peak)
    total = float(np.trapezoid(profile, grid))
    if total <= 0.0:
        return 0.0
    center = float(np.trapezoid(profile * grid, grid) / total)
    variance = float(np.trapezoid(profile * (grid - center) ** 2, grid) / total)
    return SQRT_2LN2 * math.sqrt(max(variance, 0.0))


# ---------------------------------------------------------------------------
# Шум
# ---------------------------------------------------------------------------

def make_noise(kind: str, sigma: float, seed: int, size: int) -> np.ndarray:
    """Детерминированный шум заданного типа и уровня."""
    if kind == "none" or sigma <= 0.0:
        return np.zeros(size)
    rng = np.random.default_rng(seed)
    if kind == "gaussian":
        return rng.normal(0.0, sigma, size)
    if kind == "uniform":
        return rng.uniform(-math.sqrt(3.0) * sigma, math.sqrt(3.0) * sigma, size)
    if kind == "poisson":
        # Пуассоновский шум с заданной дисперсией: дисперсия счёта N равна
        # его среднему, поэтому масштаб подбирается по нужному sigma.
        lam = max(sigma * 1000.0, 1.0)
        return (rng.poisson(lam, size) - lam) / 1000.0
    if kind == "ar1":
        rho = 0.6
        z = rng.normal(0.0, 1.0, size)
        e = np.zeros(size)
        for i in range(1, size):
            e[i] = rho * e[i - 1] + math.sqrt(1.0 - rho * rho) * z[i]
        return sigma * e
    raise ValueError("неизвестный тип шума: " + str(kind))


# ---------------------------------------------------------------------------
# Построение случаев
# ---------------------------------------------------------------------------

def make_case(name: str, description: str, from_deg: float, to_deg: float,
              step_deg: float, background: dict, peaks: list, noise: str = "none",
              noise_sigma: float = 0.0, noise_seed: int = 1,
              offset_frac: float = 0.0, gap=None, mask=None,
              signal_type: str = "single", group: str = "",
              cli: dict = None) -> dict:
    """Собрать описание случая (ещё без истинных величин)."""
    return {
        "name": name,
        "description": description,
        "from_deg": from_deg,
        "to_deg": to_deg,
        "step_deg": step_deg,
        "background": background,
        "peaks": peaks,
        "noise": noise,
        "noise_sigma": noise_sigma,
        "noise_seed": noise_seed,
        "offset_frac": offset_frac,
        "gap": gap,
        "mask": mask,
        "signal_type": signal_type,
        "group": group,
        "cli": cli or {},
    }


def peak(center: float, area: float, fwhm: float, shape: str = "voigt",
         mixing: float = MIXING, sigma_left: float = None,
         sigma_right: float = None, tag: str = "") -> dict:
    """Описание одной истинной компоненты."""
    item = {
        "two_theta": float(center),
        "area": float(area),
        "fwhm": float(fwhm),
        "shape": shape,
        "mixing": float(mixing),
        "tag": tag,
    }
    if shape == "split_normal":
        if sigma_left is None or sigma_right is None:
            half = float(fwhm) / SQRT_2LN2
            sigma_left = sigma_right = half
        item["sigma_left"] = float(sigma_left)
        item["sigma_right"] = float(sigma_right)
    return item


def alignment_offset(center: float, from_deg: float, step_deg: float,
                     frac: float) -> float:
    """Сдвинуть центр так, чтобы он стоял в доле frac между узлами сетки."""
    if frac == 0.0:
        return center
    index = round((center - from_deg) / step_deg)
    return from_deg + step_deg * (index + frac)


def grid_of(case: dict) -> np.ndarray:
    count = int(round((case["to_deg"] - case["from_deg"]) / case["step_deg"])) + 1
    return case["from_deg"] + case["step_deg"] * np.arange(count, dtype=float)


def background_spec(kind: str, level: float = 40.0, slope: float = 0.0,
                    curvature: float = 0.0) -> dict:
    return {"kind": kind, "level": level, "slope": slope, "curvature": curvature}


def doublet_case(name: str, two_theta: float, fwhm: float, ratio: float,
                  area1: float, area2: float, seed: int) -> dict:
    """Физический дублет излучения Cu Kα1/Kα2 с физическим разделением.

    Разделение 2θ = 2*tan(theta)*(dλ/λ) в радианах; dλ/λ = 0.0024791 для
    Cu Kα (λ1 = 1.54056 Å, λ2 = 1.54439 Å).
    """
    theta = math.radians(two_theta / 2.0)
    separation = 2.0 * math.tan(theta) * 0.0024791 * 180.0 / math.pi
    return make_case(
        name,
        "физический дублет Cu Kα1/Kα2 при 2θ = %.1f° (разделение %.4f°)" %
        (two_theta, separation),
        10.0, 70.0, 0.005, background_spec("flat", level=40.0),
        [peak(two_theta, area1, fwhm, tag="Kalpha1"),
         peak(two_theta + separation, area2, fwhm, tag="Kalpha2")],
        noise="gaussian", noise_sigma=1.0, noise_seed=seed,
        signal_type="doublet", group="R_doublet")


# --- CI-набор ---------------------------------------------------------------

def build_ci_cases() -> list:
    """Малый детерминированный набор: все обязательные типы сигналов."""
    cases = []

    cases.append(make_case(
        "ci_flat_no_peaks", "профиль без пиков: только фон и шум",
        10.0, 50.0, 0.01, background_spec("flat", level=55.0, slope=0.1),
        [], noise="gaussian", noise_sigma=1.0, noise_seed=101,
        signal_type="no_peaks", group="R0"))

    cases.append(make_case(
        "ci_single_symmetric", "одиночный симметричный пик, шум мал",
        10.0, 50.0, 0.01, background_spec("flat", level=40.0),
        [peak(30.0, 300.0, 0.18)], noise="gaussian", noise_sigma=0.5,
        noise_seed=102, signal_type="single", group="R1"))

    cases.append(make_case(
        "ci_single_asymmetric", "одиночный асимметричный пик (широкий правый склон)",
        10.0, 50.0, 0.01, background_spec("flat", level=40.0),
        [peak(30.0, 300.0, 0.18, shape="split_normal",
              sigma_left=0.18 / SQRT_2LN2, sigma_right=1.8 * 0.18 / SQRT_2LN2)],
        noise="gaussian", noise_sigma=0.5, noise_seed=103,
        signal_type="single_asymmetric", group="R1"))

    cases.append(make_case(
        "ci_pair_resolved", "разрешённая пара: Δ = 1.6 FWHM",
        10.0, 50.0, 0.01, background_spec("flat", level=35.0),
        [peak(30.0, 200.0, 0.12), peak(30.192, 160.0, 0.12)],
        noise="gaussian", noise_sigma=0.5, noise_seed=104,
        signal_type="pair", group="R2"))

    cases.append(make_case(
        "ci_pair_boundary", "пара на границе разрешения: Δ = 1.05 FWHM",
        10.0, 50.0, 0.01, background_spec("flat", level=35.0),
        [peak(30.0, 200.0, 0.12), peak(30.126, 160.0, 0.12)],
        noise="gaussian", noise_sigma=0.5, noise_seed=105,
        signal_type="pair", group="R3"))

    cases.append(make_case(
        "ci_pair_shoulder", "пара с плечом: широкая слабая + узкая сильная",
        10.0, 50.0, 0.01, background_spec("flat", level=35.0),
        [peak(30.0, 120.0, 0.30), peak(30.18, 220.0, 0.10)],
        noise="gaussian", noise_sigma=0.5, noise_seed=106,
        signal_type="shoulder", group="R4"))

    cases.append(make_case(
        "ci_pair_nearly_unresolved", "практически неразрешимая пара: Δ = 0.35 FWHM",
        10.0, 50.0, 0.01, background_spec("flat", level=35.0),
        [peak(30.0, 200.0, 0.12), peak(30.042, 160.0, 0.12)],
        noise="gaussian", noise_sigma=0.5, noise_seed=107,
        signal_type="pair", group="R5"))

    cases.append(make_case(
        "ci_pair_unresolvable", "неразрешимая пара: Δ = 0.15 FWHM",
        10.0, 50.0, 0.01, background_spec("flat", level=35.0),
        [peak(30.0, 200.0, 0.12), peak(30.018, 160.0, 0.12)],
        noise="gaussian", noise_sigma=0.5, noise_seed=108,
        signal_type="pair", group="R6"))

    cases.append(make_case(
        "ci_weak_near_strong", "слабая компонента (5 %) около сильной",
        10.0, 50.0, 0.01, background_spec("flat", level=35.0),
        [peak(30.0, 400.0, 0.12), peak(30.24, 20.0, 0.12)],
        noise="gaussian", noise_sigma=0.5, noise_seed=109,
        signal_type="weak_near_strong", group="R2"))

    cases.append(make_case(
        "ci_weak_near_strong_low_snr", "слабая компонента (5 %) при шуме 3 counts",
        10.0, 50.0, 0.01, background_spec("flat", level=35.0),
        [peak(30.0, 400.0, 0.12), peak(30.24, 20.0, 0.12)],
        noise="gaussian", noise_sigma=3.0, noise_seed=110,
        signal_type="weak_near_strong", group="R2"))

    cases.append(doublet_case("ci_doublet_cu_40", 40.0, 0.20, 0.5, 5000.0, 2500.0, 111))
    cases.append(doublet_case("ci_doublet_cu_55", 55.0, 0.20, 0.5, 5000.0, 2500.0, 112))
    cases.append(doublet_case("ci_doublet_cu_25", 25.0, 0.20, 0.5, 5000.0, 2500.0, 114))
    cases.append(doublet_case("ci_doublet_cu_70", 70.0, 0.20, 0.5, 5000.0, 2500.0, 115))

    cases.append(make_case(
        "ci_multi_group", "несколько групп на одной кривой (5 пиков)",
        10.0, 70.0, 0.01, background_spec("sloped", level=30.0, slope=0.4),
        [peak(18.0, 200.0, 0.14), peak(24.5, 260.0, 0.16),
         peak(31.0, 320.0, 0.18), peak(44.0, 150.0, 0.12),
         peak(52.5, 180.0, 0.15)],
        noise="gaussian", noise_sigma=0.8, noise_seed=113,
        signal_type="multi_group", group="R7"))

    for step, seed in ((0.005, 120), (0.02, 121)):
        cases.append(make_case(
            "ci_step_%03d" % int(round(step * 1000)),
            "одиночный пик, шаг сетки %.3f°" % step,
            10.0, 50.0, step, background_spec("flat", level=35.0),
            [peak(30.0, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
            noise_seed=seed, signal_type="single", group="R1"))

    cases.append(make_case(
        "ci_center_on_node", "центр точно в узле сетки",
        10.0, 50.0, 0.01, background_spec("flat", level=35.0),
        [peak(30.0, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
        noise_seed=122, offset_frac=0.0, signal_type="single", group="R1"))
    cases.append(make_case(
        "ci_center_between_nodes", "центр точно между узлами сетки",
        10.0, 50.0, 0.01, background_spec("flat", level=35.0),
        [peak(30.0, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
        noise_seed=123, offset_frac=0.5, signal_type="single", group="R1"))

    cases.append(make_case(
        "ci_bg_quadratic", "квадратичный фон",
        10.0, 60.0, 0.01, background_spec("quadratic", level=30.0, slope=0.5,
                                           curvature=0.002),
        [peak(30.0, 250.0, 0.14), peak(45.0, 160.0, 0.12)],
        noise="gaussian", noise_sigma=0.8, noise_seed=124,
        signal_type="pair", group="R2"))

    cases.append(make_case(
        "ci_peak_at_left_boundary", "пик у левой границы диапазона",
        20.0, 50.0, 0.01, background_spec("flat", level=30.0),
        [peak(20.06, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
        noise_seed=125, signal_type="boundary", group="R8"))
    cases.append(make_case(
        "ci_peak_at_right_boundary", "пик у правой границы диапазона",
        10.0, 50.0, 0.01, background_spec("flat", level=30.0),
        [peak(49.94, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
        noise_seed=126, signal_type="boundary", group="R8"))

    cases.append(make_case(
        "ci_peak_near_mask", "пик рядом с границей маски",
        10.0, 50.0, 0.01, background_spec("flat", level=30.0),
        [peak(30.0, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
        noise_seed=127, mask={"from": 29.90, "to": 45.0},
        signal_type="mask_edge", group="R8",
        cli={"mask_from": 29.90, "mask_to": 45.0}))

    cases.append(make_case(
        "ci_peak_near_gap", "пик рядом с пропуском измерения",
        10.0, 50.0, 0.01, background_spec("flat", level=30.0),
        [peak(30.0, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
        noise_seed=128, gap=[29.86, 29.95],
        signal_type="gap_edge", group="R8"))

    for kind, seed in (("poisson", 130), ("uniform", 131), ("ar1", 132)):
        cases.append(make_case(
            "ci_noise_%s" % kind, "шум типа %s" % kind,
            10.0, 50.0, 0.01, background_spec("flat", level=35.0),
            [peak(30.0, 250.0, 0.12), peak(30.5, 150.0, 0.12)],
            noise=kind, noise_sigma=1.5, noise_seed=seed,
            signal_type="pair", group="R2"))

    cases.append(make_case(
        "ci_single_low_snr", "одиночный пик на уровне шума",
        10.0, 50.0, 0.01, background_spec("flat", level=100.0),
        [peak(30.0, 90.0, 0.20)], noise="gaussian", noise_sigma=4.0,
        noise_seed=133, signal_type="single", group="R1"))

    return cases


# --- Расширенный набор ------------------------------------------------------

def build_ext_cases() -> list:
    """Расширенный набор: систематическая вариация всех осей."""
    cases = []

    # 1. Разделение компонент: Δ/FWHM от 0.10 до 2.00.
    for i, ratio in enumerate([0.10, 0.25, 0.40, 0.60, 0.80, 1.00,
                                1.25, 1.60, 2.00]):
        fwhm = 0.12
        separation = ratio * fwhm
        cases.append(make_case(
            "ext_sep_%03d" % int(round(ratio * 100)),
            "пара: Δ/FWHM = %.2f, равные площади" % ratio,
            10.0, 50.0, 0.01, background_spec("flat", level=35.0),
            [peak(30.0, 200.0, fwhm), peak(30.0 + separation, 200.0, fwhm)],
            noise="gaussian", noise_sigma=0.5, noise_seed=200 + i,
            signal_type="pair", group="R_sep"))

    # 2. Отношение площадей сильной и слабой компонент.
    for i, ratio in enumerate([0.03, 0.05, 0.10, 0.20, 0.35, 0.50, 0.75, 1.0]):
        fwhm = 0.12
        separation = 1.2 * fwhm
        cases.append(make_case(
            "ext_ratio_%03d" % int(round(ratio * 100)),
            "пара: Δ/FWHM = 1.20, отношение площадей 1:%.2f" % ratio,
            10.0, 50.0, 0.01, background_spec("flat", level=35.0),
            [peak(30.0, 200.0, fwhm), peak(30.0 + separation, 200.0 * ratio, fwhm)],
            noise="gaussian", noise_sigma=0.5, noise_seed=220 + i,
            signal_type="pair", group="R_ratio"))

    # 3. Тип и уровень шума.
    for i, kind in enumerate(["gaussian", "uniform", "ar1", "poisson"]):
        for j, level in enumerate([0.2, 1.0, 3.0]):
            fwhm = 0.12
            cases.append(make_case(
                "ext_noise_%s_%d" % (kind, int(level * 10)),
                "пара Δ/FWHM = 0.80, шум %s, sigma = %.1f counts" % (kind, level),
                10.0, 50.0, 0.01, background_spec("flat", level=35.0),
                [peak(30.0, 200.0, fwhm), peak(30.0 + 0.80 * fwhm, 160.0, fwhm)],
                noise=kind, noise_sigma=level, noise_seed=240 + 10 * i + j,
                signal_type="pair", group="R_noise"))

    # 4. Шаг съёмки.
    for i, step in enumerate([0.002, 0.005, 0.01, 0.02, 0.05, 0.1]):
        cases.append(make_case(
            "ext_step_%03d" % int(round(step * 1000)),
            "одиночный пик FWHM 0.12°, шаг сетки %.3f°" % step,
            10.0, 50.0, step, background_spec("flat", level=35.0),
            [peak(30.0, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
            noise_seed=260 + i, signal_type="single", group="R_step"))

    # 5. Положение центра относительно узлов сетки.
    for i, frac in enumerate([0.0, 0.25, 0.5, 0.7]):
        cases.append(make_case(
            "ext_align_%03d" % int(round(frac * 100)),
            "одиночный пик, центр в %.2f доли шага от узла сетки" % frac,
            10.0, 50.0, 0.01, background_spec("flat", level=35.0),
            [peak(30.0, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
            noise_seed=270 + i, offset_frac=frac,
            signal_type="single", group="R_align"))

    # 6. Фон: форма и наклон.
    backgrounds = [
        ("flat", background_spec("flat", level=40.0), "постоянный фон"),
        ("slope_small", background_spec("sloped", level=30.0, slope=0.3),
         "слабый наклон фона"),
        ("slope_large", background_spec("sloped", level=10.0, slope=2.0),
         "сильный наклон фона"),
        ("quadratic", background_spec("quadratic", level=30.0, slope=0.5,
                                      curvature=0.004), "квадратичный фон"),
    ]
    for i, (tag, background, title) in enumerate(backgrounds):
        cases.append(make_case(
            "ext_bg_%s" % tag, title + ", пара Δ/FWHM = 0.80",
            10.0, 60.0, 0.01, background,
            [peak(30.0, 200.0, 0.12), peak(30.096, 160.0, 0.12)],
            noise="gaussian", noise_sigma=0.8, noise_seed=280 + i,
            signal_type="pair", group="R_bg"))

    # 7. Ширина пиков.
    for i, fwhm in enumerate([0.05, 0.08, 0.15, 0.30, 0.60]):
        cases.append(make_case(
            "ext_fwhm_%03d" % int(round(fwhm * 100)),
            "пара Δ/FWHM = 0.80, FWHM = %.2f°" % fwhm,
            10.0, 60.0, 0.01, background_spec("flat", level=35.0),
            [peak(30.0, 200.0, fwhm), peak(30.0 + 0.80 * fwhm, 160.0, fwhm)],
            noise="gaussian", noise_sigma=0.5, noise_seed=290 + i,
            signal_type="pair", group="R_fwhm"))

    # 8. Асимметрия одиночного пика.
    for i, ratio in enumerate([1.2, 1.5, 1.8, 2.5]):
        half = 0.09
        cases.append(make_case(
            "ext_asym_%03d" % int(round(ratio * 10)),
            "одиночный асимметричный пик, sigma_L:sigma_R = 1:%.1f" % ratio,
            10.0, 50.0, 0.01, background_spec("flat", level=35.0),
            [peak(30.0, 250.0, 2 * half, shape="split_normal",
                  sigma_left=half / SQRT_2LN2, sigma_right=ratio * half / SQRT_2LN2)],
            noise="gaussian", noise_sigma=0.5, noise_seed=300 + i,
            signal_type="single_asymmetric", group="R_asym"))

    # 9. Границы диапазона, маска, пропуск измерения.
    cases.append(make_case(
        "ext_peak_left_edge", "пик у левой границы диапазона",
        20.0, 50.0, 0.01, background_spec("flat", level=30.0),
        [peak(20.06, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
        noise_seed=310, signal_type="boundary", group="R_edge"))
    cases.append(make_case(
        "ext_peak_right_edge", "пик у правой границы диапазона",
        10.0, 50.0, 0.01, background_spec("flat", level=30.0),
        [peak(49.94, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
        noise_seed=311, signal_type="boundary", group="R_edge"))
    cases.append(make_case(
        "ext_peak_mask_edge", "пик рядом с границей маски",
        10.0, 50.0, 0.01, background_spec("flat", level=30.0),
        [peak(30.0, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
        noise_seed=312, mask={"from": 29.95, "to": 45.0},
        signal_type="mask_edge", group="R_edge",
        cli={"mask_from": 29.95, "mask_to": 45.0}))
    cases.append(make_case(
        "ext_peak_gap_edge", "пик рядом с пропуском измерения",
        10.0, 50.0, 0.01, background_spec("flat", level=30.0),
        [peak(30.0, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
        noise_seed=313, gap=[29.86, 29.95],
        signal_type="gap_edge", group="R_edge"))
    cases.append(make_case(
        "ext_peak_inside_gap", "пик целиком попал в пропуск измерения",
        10.0, 50.0, 0.01, background_spec("flat", level=30.0),
        [peak(30.0, 250.0, 0.12)], noise="gaussian", noise_sigma=0.5,
        noise_seed=314, gap=[29.5, 30.5],
        signal_type="gap_edge", group="R_edge"))

    # 10. Профили без пиков: несколько реализаций шума (оценка частоты
    # ЛОЖНЫХ обнаружений — одного профиля недостаточно).
    for i, seed in enumerate((201, 202, 203, 204)):
        cases.append(make_case(
            "ext_nopeaks_%02d" % (i + 1),
            "профиль без пиков, реализация шума №%d" % (i + 1),
            10.0, 50.0, 0.01, background_spec("flat", level=55.0, slope=0.1),
            [], noise="gaussian", noise_sigma=1.0, noise_seed=seed,
            signal_type="no_peaks", group="R0"))

    # 11. Несколько групп на одной кривой.
    multi = [
        ("ext_multi_3", [(20.0, 200.0, 0.14), (28.0, 260.0, 0.16),
                         (36.0, 320.0, 0.18)], 320),
        ("ext_multi_pair_groups", [(20.0, 200.0, 0.12), (21.5, 160.0, 0.12),
                                    (30.0, 260.0, 0.14), (31.2, 140.0, 0.12),
                                    (42.0, 180.0, 0.15)], 321),
        ("ext_multi_with_asym", [(20.0, 200.0, 0.14),
                                  (28.0, 260.0, 0.16, 1.8)], 322),
        ("ext_multi_with_doublet", [(20.0, 200.0, 0.14), (32.0, 5000.0, 0.10),
                                    (42.0, 180.0, 0.15)], 323),
    ]
    for name, items, seed in multi:
        peaks = []
        for item in items:
            center, area, fwhm = item[0], item[1], item[2]
            asym = item[3] if len(item) > 3 else None
            if asym is None:
                peaks.append(peak(center, area, fwhm))
            else:
                peaks.append(peak(center, area, 0.18, shape="split_normal",
                                  sigma_left=0.09 / SQRT_2LN2,
                                  sigma_right=asym * 0.09 / SQRT_2LN2))
        if name == "ext_multi_with_doublet":
            theta = math.radians(42.0 / 2.0)
            separation = 2.0 * math.tan(theta) * 0.0024791 * 180.0 / math.pi
            peaks.append(peak(42.0 + separation, 2500.0, 0.10, tag="Kalpha2"))
        cases.append(make_case(
            name, "несколько групп на одной кривой",
            10.0, 60.0, 0.01, background_spec("sloped", level=30.0, slope=0.4),
            peaks, noise="gaussian", noise_sigma=0.8, noise_seed=seed,
            signal_type="multi_group", group="R_multi"))

    return cases


# ---------------------------------------------------------------------------
# Запись
# ---------------------------------------------------------------------------

def regime_of(case: dict) -> str:
    """Режим разрешения случая (по разделению компонент в долях FWHM)."""
    peaks = case["peaks"]
    if len(peaks) == 0:
        return "R0_без_пиков"
    if len(peaks) == 1:
        return "R1_одиночный"
    widths = [p["fwhm_truth"] for p in peaks[:2]]
    separation = abs(peaks[1]["two_theta"] - peaks[0]["two_theta"])
    ratio = separation / max(sum(widths) / 2.0, 1e-12)
    if ratio >= 1.2:
        return "R2_разрешена"
    if ratio >= 0.85:
        return "R3_на_границе"
    if ratio >= 0.45:
        return "R4_перекрытие"
    if ratio >= 0.25:
        return "R5_почти_неразрешима"
    return "R6_неразрешима"


def assign_groups(case: dict) -> list:
    """Номер наблюдаемой группы для каждой истинной компоненты.

    Одна группа — один наблюдаемый максимум (или объединённый участок):
    разрешённая пара, пара с плечом и спектральный дублет относятся к одной
    группе, отдельные пики — к разным.
    """
    peaks = case["peaks"]
    groups = []
    group = 0
    index = 0
    while index < len(peaks):
        tagged = (peaks[index].get("tag") == "Kalpha1"
                  and index + 1 < len(peaks)
                  and peaks[index + 1].get("tag") == "Kalpha2")
        paired = (len(peaks) == 2
                  and case["signal_type"] in ("pair", "shoulder",
                                              "weak_near_strong"))
        if tagged or paired:
            groups.extend([group, group])
            index += 2
        else:
            groups.append(group)
            index += 1
        group += 1
    return groups


def assign_split(name: str) -> str:
    """Детерминированное деление на TUNE (калибровка) и HOLDOUT (оценка)."""
    digest = hashlib.md5(name.encode("utf-8")).hexdigest()
    return "tune" if int(digest[:8], 16) % 2 == 0 else "holdout"


def write_profile(path: str, case: dict) -> dict:
    """Записать профиль и вернуть сведения о записанном."""
    grid = grid_of(case)
    signal = analytic_profile(grid, case)
    noise = make_noise(case["noise"], case["noise_sigma"], case["noise_seed"],
                       len(grid))
    values = signal + noise
    rows = []
    for index, x in enumerate(grid):
        if case.get("gap") is not None:
            gap_from, gap_to = case["gap"]
            if gap_from <= x <= gap_to:
                continue
        rows.append("%.6f %.6f" % (x, values[index]))
    with open(path, "w", encoding="utf-8") as stream:
        stream.write("# synthetic full-curve ext case: " + case["name"] + "\n")
        stream.write("# " + case["description"] + "\n")
        stream.write("\n".join(rows) + "\n")
    return {
        "n_points_written": len(rows),
        "n_grid_points": int(len(grid)),
        "noise_std_measured": float(np.std(noise)) if len(noise) else 0.0,
    }


def enrich_case(case: dict) -> dict:
    """Дополнить случай истинными величинами (независимый пересчёт)."""
    grid = grid_of(case)
    case = dict(case)
    case["n_points"] = int(len(grid))
    peaks = []
    for item in case["peaks"]:
        entry = dict(item)
        if case["offset_frac"]:
            entry["two_theta"] = alignment_offset(
                entry["two_theta"], case["from_deg"], case["step_deg"],
                case["offset_frac"])
        fwhm, fwhm_left, fwhm_right = truth_widths(entry)
        entry["fwhm_truth"] = fwhm
        entry["fwhm_left"] = fwhm_left
        entry["fwhm_right"] = fwhm_right
        entry["area_truth_numeric"] = truth_area(entry)
        entry["area_window30"] = truth_area(entry, fwhm_factor=30.0)
        entry["fwhm_moment"] = moment_width(entry)
        peaks.append(entry)
    case["peaks"] = peaks
    case["group_id"] = assign_groups(case)
    case["regime"] = regime_of(case)
    case["split"] = assign_split(case["name"])
    case["units"] = dict(UNITS)
    if len(peaks) >= 2:
        widths = [p["fwhm_truth"] for p in peaks[:2]]
        separation = abs(peaks[1]["two_theta"] - peaks[0]["two_theta"])
        case["separation_ratio"] = separation / max(sum(widths) / 2.0, 1e-12)
    else:
        case["separation_ratio"] = None
    case["area_ratio"] = (min(p["area_truth_numeric"] for p in peaks) /
                          max(p["area_truth_numeric"] for p in peaks)
                          if peaks else None)
    return case


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=os.path.join(ROOT, "acceptance",
                                                     "full_curve_ext"))
    arguments = parser.parse_args()
    out_dir = os.path.abspath(arguments.out)
    profiles_dir = os.path.join(out_dir, "profiles")
    os.makedirs(profiles_dir, exist_ok=True)

    raw_cases = build_ci_cases() + build_ext_cases()
    cases = []
    for raw in raw_cases:
        case = enrich_case(raw)
        info = write_profile(os.path.join(profiles_dir, case["name"] + ".txt"), case)
        case["profile_points"] = info["n_points_written"]
        case["noise_std_measured"] = info["noise_std_measured"]
        with open(os.path.join(profiles_dir, case["name"] + "_truth.json"),
                  "w", encoding="utf-8") as stream:
            json.dump(case, stream, ensure_ascii=False, indent=2)
        cases.append(case)

    index = {
        "units": dict(UNITS),
        "mixing": MIXING,
        "n_cases": len(cases),
        "seed_policy": "seed задан в каждом случае (noise_seed); шум "
                       "генерируется numpy.random.default_rng(seed) — "
                       "детерминированно и воспроизводимо",
        "cases": [{key: case[key] for key in
                   ("name", "description", "regime", "split", "signal_type",
                    "group", "separation_ratio", "area_ratio", "noise",
                    "noise_sigma", "step_deg", "offset_frac", "n_points",
                    "profile_points")}
                  for case in cases],
    }
    with open(os.path.join(out_dir, "synthetic_truth_ext.json"), "w",
              encoding="utf-8") as stream:
        json.dump(index, stream, ensure_ascii=False, indent=2)

    print("случаев: %d (CI: %d, EXT: %d)" % (
        len(cases),
        sum(1 for case in cases if case["name"].startswith("ci_")),
        sum(1 for case in cases if case["name"].startswith("ext_"))))
    for case in cases:
        print("  %-28s %-22s %-6s %s" % (
            case["name"], case["regime"], case["split"],
            case["description"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
