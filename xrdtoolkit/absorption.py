"""Массовые коэффициенты поглощения рентгеновского излучения μ/ρ.

Данные встроены в пакет (``xrdtoolkit/data/attenuation.json``) — источник
NIST "X-Ray Mass Attenuation Coefficients" (Hubbell & Seltzer, XCOM), таблица 3
(элементарные среды). Интернет при работе не нужен.

Модуль даёт три вещи, нужных для количественного анализа:

* :func:`mu_over_rho` — μ/ρ для элемента при заданной энергии (см²/г);
* :func:`phase_mu_over_rho` — μ/ρ для вещества (взвешено по массовым долям);
* :func:`absorption_correction` — классический поправочный множитель
  ``1 / (1 + μ/ρ)``, который связывает интенсивность «чистой фазы» с
  интенсивностью фазы в матрице (см. соглашение о RIR в
  :mod:`xrdtoolkit.scattering_factor`).

Значения между узлами таблицы NIST интерполируются логарифмически
(``log μ/ρ`` от ``log E``) — так же, как это делает сам XCOM. На абсорбционных
краях (одинаковые энергии, два значения) берётся значение «за краем» —
сразу над краем.
"""

from __future__ import annotations

import json
import math
from bisect import bisect_right
from functools import lru_cache
from pathlib import Path
from typing import Mapping, Sequence

from .chemistry import ATOMIC_MASSES, FormulaError, parse_formula

__all__ = [
    "DATA_PATH",
    "element_symbols",
    "mu_over_rho",
    "mu_en_over_rho",
    "mu_over_rho_from_wavelength",
    "phase_mu_over_rho",
    "absorption_correction",
    "energy_from_wavelength",
]

#: Путь к встроенной таблице.
DATA_PATH = Path(__file__).with_name("data") / "attenuation.json"

#: Постоянная Планка в кэВ·Å: E[кэВ] = 12.3984 / λ[Å].
HC_KEV_A = 12.398419843320026


def energy_from_wavelength(wavelength_A: float) -> float:
    """Энергия фотона в кэВ для длины волны в ангстремах."""
    if wavelength_A <= 0:
        raise ValueError("длина волны должна быть положительной")
    return HC_KEV_A / wavelength_A


@lru_cache(maxsize=1)
def _table() -> dict:
    with DATA_PATH.open(encoding="utf-8") as handle:
        return json.load(handle)


@lru_cache(maxsize=512)
def _element(symbol: str) -> tuple[tuple[float, ...], tuple[float, ...], tuple[float, ...]]:
    """Возвращает (энергии в кэВ, μ/ρ, μ_en/ρ) для элемента.

    В таблице NIST энергия записана в мегаэлектронвольтах; здесь она сразу
    переводится в кэВ, чтобы дальше по коду единицы были одинаковыми.
    """
    data = _table().get("elements", {})
    key = _normalize_symbol(symbol)
    record = data.get(key)
    if record is None:
        raise KeyError(f"нет данных о поглощении для элемента «{symbol}»")
    energies = tuple(float(row[0]) * 1000.0 for row in record["mu"])
    mu = tuple(float(row[1]) for row in record["mu"])
    mu_en = tuple(float(row[1]) for row in record["mu_en"])
    return energies, mu, mu_en


def _normalize_symbol(symbol: str) -> str:
    text = str(symbol or "").strip()
    if not text:
        return ""
    # «Si», «SI», «si» → «Si»
    if len(text) == 1:
        return text.upper()
    return text[0].upper() + text[1:].lower()


def element_symbols() -> list[str]:
    """Символы элементов, для которых есть данные."""
    return list(_table().get("elements", {}).keys())


def _interpolate(energies: Sequence[float], values: Sequence[float],
                 energy_keV: float) -> float:
    """Интерполяция в логарифмических координатах с учётом краёв."""
    if energy_keV <= 0:
        raise ValueError("энергия должна быть положительной")
    count = len(energies)
    if count == 0:
        raise ValueError("пустая таблица")
    if count == 1:
        return values[0]
    index = bisect_right(energies, energy_keV) - 1
    if index < 0:
        index = 0
    # ровно на абсорбционном крае: в таблице две строки с одной энергией,
    # берём значение «за краем» (второе из двух)
    if (index + 1 < count and energies[index + 1] == energies[index]
            and abs(energy_keV - energies[index]) < 1e-12):
        return values[index + 1]
    if index >= count - 1:
        if abs(energy_keV - energies[-1]) < 1e-12:
            return values[-1]
        left, right = count - 2, count - 1
    else:
        left, right = index, index + 1
    e1, e2 = energies[left], energies[right]
    v1, v2 = values[left], values[right]
    if e1 <= 0 or e2 <= 0 or v1 <= 0 or v2 <= 0:
        return v1 if abs(energy_keV - e1) < abs(energy_keV - e2) else v2
    ratio = (math.log(energy_keV) - math.log(e1)) / (math.log(e2) - math.log(e1))
    return math.exp(math.log(v1) + ratio * (math.log(v2) - math.log(v1)))


def mu_over_rho(symbol: str, energy_keV: float) -> float:
    """Массовый коэффициент поглощения элемента, см²/г.

    ``energy_keV`` — энергия фотона в кэВ (для Cu Kα ≈ 8.04 кэВ).
    """
    energies, mu, _ = _element(symbol)
    return _interpolate(energies, mu, float(energy_keV))


def mu_en_over_rho(symbol: str, energy_keV: float) -> float:
    """Массовый коэффициент поглощения энергии элемента, см²/г."""
    energies, _, mu_en = _element(symbol)
    return _interpolate(energies, mu_en, float(energy_keV))


def mu_over_rho_from_wavelength(symbol: str, wavelength_A: float) -> float:
    """Массовый коэффициент поглощения для длины волны в ангстремах."""
    return mu_over_rho(symbol, energy_from_wavelength(wavelength_A))


def phase_mu_over_rho(formula: str | Mapping[str, float] | None = None,
                       energy_keV: float = 8.04,
                       wavelength_A: float | None = None,
                       counts: Mapping[str, float] | None = None) -> float:
    """Массовый коэффициент поглощения вещества, см²/г.

    Вещество задаётся формулой (``"SiO2"``) или словарём массовых долей
    элементов. Для формулы коэффициенты усредняются по массовым долям:

    ``μ/ρ = Σ w_i · (μ/ρ)_i``, где ``w_i`` — массовая доля элемента.

    Дробные коэффициенты учитываются без округления: ``"Zn0.57 Fe0.43"``
    читается как смесь, а не как целые числа.
    """
    if wavelength_A is not None:
        energy_keV = energy_from_wavelength(wavelength_A)
    if counts is not None:
        element_counts = {str(k): float(v) for k, v in counts.items()}
    elif formula:
        element_counts = {k: float(v) for k, v in parse_formula(formula).items()}
    else:
        raise ValueError("нужно задать формулу или массовые доли")
    unknown = [symbol for symbol in element_counts if symbol not in ATOMIC_MASSES]
    if unknown:
        raise FormulaError("неизвестные элементы в формуле: " + ", ".join(sorted(unknown)))
    # Массовые доли считаются по дробным коэффициентам — так же, как в ядре
    # C++ (core/src/absorption.cpp, phaseMuOverRho): округление коэффициентов
    # до целых искажало бы состав дробных формул.
    masses = {symbol: ATOMIC_MASSES[symbol] * count
              for symbol, count in element_counts.items()}
    total_mass = 0.0
    for symbol in sorted(masses):
        total_mass += masses[symbol]
    if total_mass <= 0:
        raise ValueError("нулевая молярная масса")
    result = 0.0
    for symbol in sorted(masses):
        share = masses[symbol] / total_mass
        result += share * mu_over_rho(symbol, energy_keV)
    return result


def absorption_correction(mu_over_rho_value: float) -> float:
    """Классический поправочный множитель поглощения ``1 / (1 + μ/ρ)``.

    Именно этим множителем отличается интенсивность фазы в матрице от
    интенсивности «чистой» фазы; он входит в определение коэффициента
    рассеяния (см. :mod:`xrdtoolkit.scattering_factor`).
    """
    return 1.0 / (1.0 + float(mu_over_rho_value))
