"""Коэффициент рассеяния фазы (RIR, I/Ic) и константа интенсивности узора.

Количественный анализ по Хиллу–Хоуарду опирается на две связанные величины.

**Интенсивность линии.** Для порошковой линии (hkl) фазы с Z формульными
единицами в ячейке абсолютная рассчитанная интенсивность (в расчёте на одну
ячейку) равна

``P = m · |F(hkl)|² · LP · T``,

где ``m`` — кратность, ``LP`` — фактор Лоренца–поляризации,
``T = exp(−B·s²)`` — температурный фактор (``s = 1/(2d)``).

**Рассеивающая способность на единицу массы.** Интенсивность линии,
измеренная в образце, пропорциональна массовой доле фазы, умноженной на её
рассеивающую способность:

``S_a ∝ X_a · B_a``,   ``B_a = P_max / (Z_a · M_a)``,

где ``P_max`` — интенсивность сильнейшей линии фазы, ``M_a`` — молярная
масса. Величина ``B_a`` не зависит от выбора ячейки (``Z·M = ρ·V``), поэтому
её и называют коэффициентом рассеяния.

**Отношение к корундуму (I/Ic).** По определению ICDD (учебник
``Quantitative Analysis — RIR``) ``I/Ic`` — это отношение интегрированных
интенсивностей сильнейших линий фазы и корундума в смеси 1:1 по массе:

``I/Ic_a = 100 · B_a / B_корунд``.

**Константа интенсивности узора (ZMV).** Форма Хилла—Хоуарда в риетвельдовской
записи (``Hill, 1990``) обходится без внешних таблиц RIR: массовая доля
пропорциональна ``S_a · (Z_a·M_a·V_a)``. Модуль возвращает и это значение
(:attr:`PhaseScattering.zmv`).

Важно: расчётные значения I/Ic могут отличаться от экспериментальных,
опубликованных в базе PDF: реальные образцы содержат примеси, вакансии,
субституцию и текстуру, а их влияние на интенсивности ICDD описывает
отдельно. Сравнивать расчёт с экспериментом нужно с поправкой на это.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

import numpy as np

from . import symmetry
from .absorption import phase_mu_over_rho
from .chemistry import molar_mass, parse_formula
from .cif import (CifStructure, SymOp, _d_from_metric, _line_key, cell_volume_A3,
                  expand_positions_detailed, read_cif, structure_from_cif)
from .crystal import metric_tensor

__all__ = [
    "PhaseScattering",
    "scattering_from_structure",
    "scattering_from_cif",
    "corundum_reference",
    "rir_iic",
    "CORUNDUM_CELL",
]

#: Параметры ячейки эталонного корундума (Al₂O₃, R-3c, гексагональные оси).
CORUNDUM_CELL = {"a": 4.7607, "b": 4.7607, "c": 12.9943,
                 "alpha": 90.0, "beta": 90.0, "gamma": 120.0}

#: N_A в см³/моль — перевод объёма ячейки из Å³ в см³ при расчёте плотности.
AVOGADRO_CM3 = 0.602214076

#: Позиции атомов корундума: Al на 12c, O на 18e.
_CORUNDUM_ATOMS = (
    ("Al", 0.0, 0.0, 0.35216),
    ("O", 0.30624, 0.0, 0.25),
)


@dataclass
class PhaseScattering:
    """Рассеивающие характеристики фазы, посчитанные по структуре."""

    phase_id: str = ""
    name: str = ""
    formula: str = ""
    z: int = 0                      # число формульных единиц в ячейке
    molar_mass: float = 0.0         # г/моль
    volume_A3: float = 0.0          # Å³
    density: float = 0.0            # г/см³
    zmv: float = 0.0                # Z·M·V — константа интенсивности узора
    peak_intensity: float = 0.0     # P_max: |F|²·LP·m сильнейшей линии (на ячейку)
    peak_hkl: tuple[int, int, int] = (0, 0, 0)
    peak_d_A: float = 0.0
    peak_two_theta_deg: float = 0.0
    peak_multiplicity: int = 0
    scattering: float = 0.0         # B = P_max / (Z·M)
    mu_over_rho: float | None = None  # см²/г при заданной длине волны
    wavelength_A: float = 1.5406
    notes: list[str] = field(default_factory=list)

    @property
    def rir_iic(self) -> float:
        """I/Ic относительно корундума (опорного значения 100)."""
        return rir_iic(self)

    def as_dict(self) -> dict:
        return {
            "phase_id": self.phase_id,
            "name": self.name,
            "formula": self.formula,
            "z": self.z,
            "molar_mass": self.molar_mass,
            "volume_A3": self.volume_A3,
            "density": self.density,
            "zmv": self.zmv,
            "peak_intensity": self.peak_intensity,
            "peak_hkl": list(self.peak_hkl),
            "peak_d_A": self.peak_d_A,
            "peak_two_theta_deg": self.peak_two_theta_deg,
            "peak_multiplicity": self.peak_multiplicity,
            "scattering": self.scattering,
            "mu_over_rho": self.mu_over_rho,
            "wavelength_A": self.wavelength_A,
            "notes": list(self.notes),
        }


def _lorentz_polarization(two_theta_rad: float) -> float:
    """Фактор Лоренца–поляризации для порошковой линии."""
    theta = two_theta_rad / 2.0
    sin_theta = math.sin(theta)
    cos_theta = math.cos(theta)
    if sin_theta <= 0 or cos_theta <= 0:
        return 0.0
    return (1.0 + math.cos(2.0 * theta) ** 2) / (sin_theta ** 2 * cos_theta)


def _temperature_factor(b_iso: float | None, s: float) -> float:
    if not b_iso:
        return 1.0
    return math.exp(-float(b_iso) * s * s)


@dataclass
class StructureLine:
    """Одна линия порошкового паттерна, рассчитанная по структуре."""

    hkl: tuple[int, int, int]
    d_A: float
    two_theta_deg: float
    multiplicity: int
    intensity_abs: float    # |F|²·LP·m на ячейку (абсолютная величина)
    intensity: float        # нормированная на 100 для сильнейшей линии


def structure_lines(structure: CifStructure,
                    wavelength: float = 1.5406,
                    d_min: float = 0.8,
                    max_index: int = 14,
                    global_b_iso: float | None = None) -> list[StructureLine]:
    """Линии порошкового паттерна по структуре: |F|², кратность, 2θ.

    Отражения с нулевым структурным фактором (систематические и случайные
    погашения) отбрасываются автоматически — они просто не дают вклада.
    """
    cell = structure.cell
    if not cell.get("a"):
        raise ValueError("у структуры нет параметров ячейки")
    metric = metric_tensor(structure.crystal_system, cell)
    positions = expand_positions_detailed(structure)
    if not positions:
        raise ValueError("в структуре нет атомов")

    grouped: dict[tuple, dict] = {}
    limit = int(max_index)
    for h in range(-limit, limit + 1):
        for k in range(-limit, limit + 1):
            for l in range(-limit, limit + 1):
                if not (h or k or l):
                    continue
                d = _d_from_metric(metric, (h, k, l))
                if d is None or d < d_min:
                    continue
                s = 1.0 / (2.0 * d)
                factor_sq = _structure_factor_sq((h, k, l), positions, s, global_b_iso)
                if factor_sq < 1e-6:
                    continue
                theta = math.asin(min(1.0, wavelength / (2.0 * d)))
                lp = _lorentz_polarization(2.0 * theta)
                contribution = factor_sq * lp
                key = _line_key(d)
                current = grouped.get(key)
                if current is None:
                    grouped[key] = {"d": d, "mult": 1, "intensity": contribution,
                                    "hkl": (h, k, l)}
                else:
                    current["mult"] += 1
                    current["intensity"] += contribution
    if not grouped:
        return []
    strongest = max(item["intensity"] for item in grouped.values())
    lines = []
    for item in grouped.values():
        theta = math.asin(min(1.0, wavelength / (2.0 * item["d"])))
        lines.append(StructureLine(
            hkl=item["hkl"],
            d_A=item["d"],
            two_theta_deg=math.degrees(2.0 * theta),
            multiplicity=item["mult"],
            intensity_abs=item["intensity"],
            intensity=(item["intensity"] / strongest * 100.0) if strongest > 0 else 0.0,
        ))
    lines.sort(key=lambda line: -line.d_A)
    return lines


def scattering_from_structure(structure: CifStructure,
                              wavelength: float = 1.5406,
                              d_min: float = 0.8,
                              max_index: int = 14,
                              phase_id: str = "",
                              global_b_iso: float | None = None) -> PhaseScattering:
    """Считает рассеивающие характеристики фазы по её структуре."""
    cell = structure.cell
    if not cell.get("a"):
        raise ValueError("у структуры нет параметров ячейки")
    positions = expand_positions_detailed(structure)
    if not positions:
        raise ValueError("в структуре нет атомов")
    formula = structure.formula or ""
    try:
        counts = parse_formula(formula)
    except Exception:
        counts = {}
    per_formula = sum(counts.values()) if counts else 0
    atoms_per_cell = len(positions)
    notes: list[str] = []
    z_from_atoms = (atoms_per_cell / per_formula) if per_formula else 0.0
    z_value = float(structure.z) if structure.z else z_from_atoms
    if structure.z and per_formula:
        expected = structure.z * per_formula
        if abs(atoms_per_cell - expected) > 0.5:
            notes.append(
                f"в CIF указано Z = {structure.z}, но в списке атомов {atoms_per_cell} "
                f"позиций вместо {expected:g}: структура неполна, интенсивности "
                f"и коэффициент рассеяния для этой фазы недостоверны")
    if not z_value:
        notes.append("число формульных единиц Z не определено (нет разборной формулы)")
    volume = cell_volume_A3(structure)
    mass = molar_mass(formula) if formula else 0.0
    # ρ = Z·M / (N_A·V); том числе в Å³, поэтому объём переводится в см³
    density = (z_value * mass / (AVOGADRO_CM3 * volume)
               if (z_value and mass and volume) else 0.0)

    lines = structure_lines(structure, wavelength=wavelength, d_min=d_min,
                            max_index=max_index, global_b_iso=global_b_iso)
    if not lines:
        raise ValueError("не найдено ни одного отражения в заданном диапазоне d")
    peak = max(lines, key=lambda line: line.intensity_abs)
    two_theta = peak.two_theta_deg
    zmv = z_value * mass * volume if z_value and mass else 0.0
    scattering = peak.intensity_abs / (z_value * mass) if z_value and mass else 0.0
    mu_value = None
    if formula:
        try:
            mu_value = phase_mu_over_rho(formula, wavelength_A=wavelength)
        except Exception:
            mu_value = None
    return PhaseScattering(
        phase_id=phase_id or structure.source,
        name=structure.name,
        formula=formula,
        z=int(round(z_value)) if z_value else 0,
        molar_mass=mass,
        volume_A3=volume,
        density=density,
        zmv=zmv,
        peak_intensity=peak.intensity_abs,
        peak_hkl=peak.hkl,
        peak_d_A=peak.d_A,
        peak_two_theta_deg=two_theta,
        peak_multiplicity=peak.multiplicity,
        scattering=scattering,
        mu_over_rho=mu_value,
        wavelength_A=wavelength,
        notes=notes,
    )


def _structure_factor_sq(hkl: Sequence[int],
                         positions: Sequence[tuple],
                         s: float,
                         global_b_iso: float | None = None) -> float:
    """Квадрат модуля структурного фактора с температурным фактором.

    Температурный фактор ``T = exp(−B·s²)`` применяется к каждому атому
    отдельно; при отсутствии ``B_iso`` используется общий
    ``global_b_iso`` (если задан).
    """
    from .scattering import scattering_factor
    h, k, l = (int(v) for v in hkl)
    total = 0j
    for element, x, y, z, occupancy, b_iso in positions:
        factor = scattering_factor(element, s)
        if global_b_iso is not None:
            factor *= _temperature_factor(global_b_iso, s)
        elif b_iso:
            factor *= _temperature_factor(b_iso, s)
        phase = 2.0 * math.pi * (h * x + k * y + l * z)
        total += occupancy * factor * complex(math.cos(phase), math.sin(phase))
    return abs(total) ** 2


def scattering_from_cif(path: str | Path,
                        wavelength: float = 1.5406,
                        d_min: float = 0.8,
                        max_index: int = 14,
                        phase_id: str = "") -> PhaseScattering:
    """Считает рассеивающие характеристики фазы по файлу CIF."""
    structure = structure_from_cif(read_cif(Path(path)), source=str(path))
    return scattering_from_structure(structure, wavelength=wavelength, d_min=d_min,
                                     max_index=max_index, phase_id=phase_id)


def corundum_reference(wavelength: float = 1.5406, d_min: float = 0.8,
                       max_index: int = 14) -> PhaseScattering:
    """Эталонный корунд (Al₂O₃, R-3c) — опорная фаза для I/Ic.

    Структура задана встроенными параметрами ячейки и позициями атомов,
    симметрия берётся из таблицы пространственных групп, поэтому эталон
    всегда согласован с собственным расчётом структурных факторов.
    """
    operations = []
    for rotation, translation in symmetry.operations(167, 0):
        matrix = np.array(rotation, dtype=float).reshape(3, 3)
        shift = np.array(translation, dtype=float) / 24.0
        operations.append(SymOp(matrix, shift))
    structure = CifStructure(
        name="Corundum (Al2O3), R-3c",
        formula="Al2 O3",
        cell=dict(CORUNDUM_CELL),
        space_group="R -3 c",
        space_group_number=167,
        system="trigonal",
        atoms=[],
        symops=operations,
        source="встроенный эталон",
    )
    from .cif import CifAtom
    structure.atoms = [CifAtom(label=label, element=label, fx=x, fy=y, fz=z)
                        for label, x, y, z in _CORUNDUM_ATOMS]
    return scattering_from_structure(structure, wavelength=wavelength, d_min=d_min,
                                     max_index=max_index, phase_id="CORUNDUM-REF")


def rir_iic(phase: PhaseScattering,
            reference: PhaseScattering | None = None) -> float:
    """I/Ic фазы относительно корундума (опорное значение 100)."""
    ref = reference or corundum_reference(wavelength=phase.wavelength_A)
    if not phase.scattering or not ref.scattering:
        raise ValueError("недостаточно данных для расчёта I/Ic")
    return 100.0 * phase.scattering / ref.scattering
