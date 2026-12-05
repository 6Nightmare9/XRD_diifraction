"""Теоретический расчёт порошкового паттерна по химическому составу.

Что считается по формуле + пространственной группе + параметрам ячейки:

* объём ячейки — из молярной массы, Z и плотности
  (V = Z·M / (ρ·N_A)), а для кубической, тетрагональной, гексагональной и
  ромбоэдрической систем — и сами параметры ячейки;
* список разрешённых отражений — с учётом центрировки и **систематических
  погашений**, которые считаются строго по операциям симметрии группы
  (см. :mod:`xrdtoolkit.symmetry`), а не по приближённой таблице;
* межплоскостные расстояния d и положения 2θ по закону Брэгга;
* кратность семейства отражений — как число плоскостей, попавших на линию
  (считается перебором, поэтому одинаково для всех систем);
* **оценка** интенсивностей по модели «средней структуры»:
  I ∝ m·Z·Σf²·LP, где Σf² — сумма квадратов атомных рассеивающих факторов
  всех атомов ячейки. Это оценка без координат: реальные интенсивности
  зависят от расположения атомов, поэтому для точных значений нужен CIF
  (см. :mod:`xrdtoolkit.cif`).

Ограничения указаны в поле ``notes`` результата — они показываются в
интерфейсе вместе с таблицей линий.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

import numpy as np

from .chemistry import molar_mass, parse_formula
from .crystal import cell_parameters, cell_volume, metric_tensor, two_theta_bragg
from .scattering import scattering_factor
from .symmetry import (
    conditions_complete,
    crystal_system_of,
    operations,
    reflection_allowed,
    reflection_conditions,
    settings_for,
)

__all__ = [
    "Reflection",
    "TheoryResult",
    "volume_from_density",
    "cell_from_volume",
    "theoretical_pattern",
    "simulated_profile",
    "space_group_symbol",
]

AVOGADRO = 6.02214076e23

#: Относительный допуск при группировке отражений с одинаковым d.
FAMILY_TOLERANCE = 1e-6


def space_group_symbol(number: int, setting: int = 0) -> str:
    """Символ пространственной группы с указанием установки."""
    items = settings_for(int(number))
    index = int(setting)
    if not 0 <= index < len(items):
        raise ValueError(f"нет установки с индексом {index} для группы {number}")
    return items[index].label


# --- объём и параметры ячейки ------------------------------------------------

def volume_from_density(formula: str, z: float, density: float) -> float:
    """Объём ячейки по формуле, Z и плотности: V = Z·M / (ρ·N_A), Å³."""
    if density <= 0:
        raise ValueError("плотность должна быть больше нуля")
    if z <= 0:
        raise ValueError("число формульных единиц Z должно быть больше нуля")
    mass = molar_mass(formula)
    return float(z) * mass * 1.0e24 / (float(density) * AVOGADRO)


def cell_from_volume(system: str, volume: float, a: float | None = None,
                     c_over_a: float | None = None,
                     alpha: float | None = None) -> dict:
    """Параметры ячейки по объёму (там, где это однозначно).

    * кубическая: a = V^(1/3);
    * тетрагональная и гексагональная: нужен ещё один параметр — a или c/a;
    * ромбоэдрическая: нужен угол α (a = (V / (1 − 3cos²α + 2cos³α))^(1/3));
    * для остальных систем объём известен, а параметры вводятся вручную.
    """
    if volume <= 0:
        raise ValueError("объём должен быть больше нуля")
    if system == "cubic":
        edge = volume ** (1.0 / 3.0)
        return {"a": edge, "b": edge, "c": edge,
                "alpha": 90.0, "beta": 90.0, "gamma": 90.0}
    if system == "tetragonal":
        if a:
            return {"a": a, "b": a, "c": volume / (a * a),
                    "alpha": 90.0, "beta": 90.0, "gamma": 90.0}
        if c_over_a:
            edge = (volume / c_over_a) ** (1.0 / 3.0)
            return {"a": edge, "b": edge, "c": c_over_a * edge,
                    "alpha": 90.0, "beta": 90.0, "gamma": 90.0}
    if system == "hexagonal":
        factor = math.sqrt(3.0) / 2.0
        if a:
            return {"a": a, "b": a, "c": volume / (factor * a * a),
                    "alpha": 90.0, "beta": 90.0, "gamma": 120.0}
        if c_over_a:
            edge = (volume / (factor * c_over_a)) ** (1.0 / 3.0)
            return {"a": edge, "b": edge, "c": c_over_a * edge,
                    "alpha": 90.0, "beta": 90.0, "gamma": 120.0}
    if system == "rhombohedral":
        if alpha:
            ca = math.cos(math.radians(alpha))
            factor = 1.0 - 3.0 * ca * ca + 2.0 * ca ** 3
            if factor <= 0:
                raise ValueError(f"недопустимый угол ромбоэдрической ячейки: {alpha}")
            edge = (volume / factor) ** (1.0 / 3.0)
            return {"a": edge, "b": edge, "c": edge,
                    "alpha": alpha, "beta": alpha, "gamma": alpha}
    return {}


# --- расчёт паттерна --------------------------------------------------------

def _canonical_hkl(hkl: tuple[int, int, int], system: str) -> tuple[int, int, int]:
    """Приводит индексы к общепринятой записи: (100), (101), (111)…

    Преобразования подбираются только такие, которые сохраняют межплоскостное
    расстояние (значит, они не меняют и кратность семейства).
    """
    raw = tuple(int(v) for v in hkl)
    h, k, l = (abs(v) for v in raw)
    if system == "cubic":
        return tuple(sorted((h, k, l), reverse=True))
    if system == "tetragonal":
        return (max(h, k), min(h, k), l)
    if system == "orthorhombic":
        return (h, k, l)
    if system == "rhombohedral":
        # перестановки осей и общий знак сохраняют метрику ромбоэдра
        best = None
        for candidate in _permutations(raw):
            for sign in (1, -1):
                option = tuple(sign * v for v in candidate)
                if option[0] < 0 or (option[0] == 0 and option[1] < 0):
                    continue
                if best is None or option > best:
                    best = option
        return best or raw
    if system == "hexagonal":
        # шесть поворотов в плоскости (h, k) сохраняют d в гексагональной ячейке
        rotations = [(raw[0], raw[1]),
                     (-raw[1], raw[0] + raw[1]),
                     (-raw[0] - raw[1], raw[0]),
                     (-raw[0], -raw[1]),
                     (raw[1], -raw[0] - raw[1]),
                     (raw[0] + raw[1], -raw[0])]
        preferred = [r for r in rotations if r[0] > 0 and r[1] >= 0]
        if not preferred:
            preferred = [r for r in rotations if r[0] >= 0 and r[1] > 0]
        if not preferred:
            preferred = rotations
        best = min(preferred)
        return (best[0], best[1], abs(raw[2]))
    # моно- и триклинальная ячейки: совпадает d только у пары Фриделя
    for value in raw:
        if value != 0:
            return raw if value > 0 else tuple(-v for v in raw)
    return raw


def _permutations(values: tuple[int, int, int]):
    """Все перестановки тройки (без повторов)."""
    (a, b, c) = values
    for item in ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)):
        yield item


@dataclass
class Reflection:
    """Одно отражение теоретического паттерна."""

    hkl: tuple[int, int, int]
    d_A: float
    two_theta_deg: float | None
    multiplicity: int
    intensity: float | None = None


@dataclass
class TheoryResult:
    """Результат теоретического расчёта по составу."""

    formula: str
    molar_mass: float
    space_group_number: int
    space_group: str
    crystal_system: str
    centering: str
    cell: dict
    volume_A3: float
    lines: list[Reflection] = field(default_factory=list)
    conditions: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    z: float | None = None
    density: float | None = None
    wavelength: float = 1.5406

    def as_dict(self) -> dict:
        return {
            "formula": self.formula,
            "molar_mass": self.molar_mass,
            "space_group_number": self.space_group_number,
            "space_group": self.space_group,
            "crystal_system": self.crystal_system,
            "centering": self.centering,
            "cell": self.cell,
            "volume_A3": self.volume_A3,
            "z": self.z,
            "density": self.density,
            "wavelength": self.wavelength,
            "conditions": self.conditions,
            "notes": self.notes,
            "lines": [
                {"hkl": list(r.hkl), "d_A": r.d_A, "two_theta_deg": r.two_theta_deg,
                 "multiplicity": r.multiplicity, "intensity": r.intensity}
                for r in self.lines
            ],
        }


def _metric_system(number: int, setting: int) -> str:
    """Кристаллическая система для метрики (с учётом осей R-групп)."""
    item = settings_for(int(number))[int(setting)]
    system = crystal_system_of(int(number))
    if system == "trigonal":
        if item.is_rhombohedral_axes:
            return "rhombohedral"
        return "hexagonal"
    return system


def _index_bound(cell: dict, system: str, d_min: float, cap: int | None) -> int:
    """Верхняя граница индексов, достаточная для d ≥ d_min."""
    metric = metric_tensor(system, cell)
    largest = float(np.linalg.eigvalsh(metric)[-1])
    bound = int(math.ceil(d_min * math.sqrt(largest))) + 1
    if cap is not None:
        bound = min(bound, int(cap))
    return max(1, bound)


def theoretical_pattern(formula: str, space_group_number: int, cell: dict | None = None,
                         wavelength: float = 1.5406, d_min: float = 0.8,
                         max_index: int | None = None, z: float = 1.0,
                         intensities: bool = True, setting: int = 0,
                         density: float | None = None) -> TheoryResult:
    """Теоретический порошковый паттерн по формуле, группе и ячейке.

    Параметры:

    * ``formula`` — химическая формула (например ``CaCO3``);
    * ``space_group_number`` — номер пространственной группы (1…230);
    * ``cell`` — параметры ячейки (a, b, c, alpha, beta, gamma); если не
      заданы, ячейка вычисляется из ``z`` и ``density``;
    * ``wavelength`` — длина волны, Å;
    * ``d_min`` — минимальное межплоскостное расстояние, Å;
    * ``max_index`` — верхняя граница индексов (по умолчанию — из ``d_min``);
    * ``z`` — число формульных единиц в ячейке;
    * ``intensities`` — считать ли оценку интенсивностей;
    * ``setting`` — индекс установки пространственной группы (0 — стандартная);
    * ``density`` — плотность, г/см³ (нужна, если ячейка не задана).
    """
    item = settings_for(int(space_group_number))[int(setting)]
    number = int(space_group_number)
    system = _metric_system(number, setting)
    counts = parse_formula(formula)
    mass = molar_mass(formula)

    notes: list[str] = []
    if cell is None:
        if density is None:
            raise ValueError(
                "не заданы параметры ячейки; укажите их или задайте плотность "
                "и число формульных единиц Z")
        volume = volume_from_density(formula, z, density)
        derived = cell_from_volume(system, volume)
        if not derived:
            raise ValueError(
                f"для системы «{system}» объём не определяет ячейку однозначно — "
                "укажите параметры ячейки вручную")
        cell = derived
        notes.append(
            "ячейка вычислена из плотности и Z: V = Z·M/(ρ·N_A)")
    cell = cell_parameters(system, cell)
    volume = cell_volume(system, cell)

    # границы индексов
    bound = _index_bound(cell, system, d_min, max_index)
    ops = operations(number, setting)

    # 1/d² для всего куба индексов (векторизовано)
    axis = np.arange(-bound, bound + 1)
    grid = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1).reshape(-1, 3)
    inverse = np.linalg.inv(metric_tensor(system, cell))
    q = np.einsum("ij,jk,ik->i", grid.astype(float), inverse, grid.astype(float))
    keep = (q > 0) & (1.0 / np.sqrt(np.maximum(q, 1e-30)) >= d_min)
    grid = grid[keep]
    d_values = 1.0 / np.sqrt(q[keep])
    order = np.argsort(-d_values)                 # по убыванию d
    grid = grid[order]
    d_values = d_values[order]

    # группировка отражений с одинаковым d и подсчёт кратности
    families: list[dict] = []
    for triple, d_value in zip(grid, d_values):
        triple = (int(triple[0]), int(triple[1]), int(triple[2]))
        if not reflection_allowed(triple, number, setting):
            continue
        if families and abs(families[-1]["d"] - d_value) <= \
                FAMILY_TOLERANCE * families[-1]["d"]:
            families[-1]["count"] += 1
            continue
        families.append({"d": float(d_value), "hkl": triple, "count": 1})

    lines: list[Reflection] = []
    for family in families:
        d_value = family["d"]
        lines.append(Reflection(
            hkl=_canonical_hkl(family["hkl"], system),
            d_A=d_value,
            two_theta_deg=two_theta_bragg(d_value, wavelength),
            multiplicity=int(family["count"]),
        ))
    lines.sort(key=lambda line: -line.d_A)

    if intensities:
        _estimate_intensities(lines, counts, float(z), wavelength)
        notes.append(
            "интенсивности — оценка (модель «средней структуры»): без координат "
            "атомов реальные значения могут отличаться в разы; для точных "
            "нужен CIF")
    notes.append("погашения рассчитаны строго по операциям симметрии группы")
    if not conditions_complete(number, setting):
        notes.append(
            "условия в стиле International Tables показаны для основных зон: "
            "у этой группы есть условные погашения, которые одним правилом "
            "не выражаются (полный набор учтён в расчёте линий)")
    if number <= 2:
        notes.append("в группе 1–2 нет систематических погашений, кроме центровки")
    if item.is_rhombohedral_axes:
        notes.append("R-группа задана в ромбоэдрических осях "
                     "(a = b = c, α = β = γ)")
    elif number >= 143 and number <= 167:
        notes.append("R-группа задана в гексагональных осях "
                     "(a = b ≠ c, γ = 120°)")
    if density is not None and cell is not None:
        notes.append(
            f"плотность {density:g} г/см³ при Z = {z:g} даёт объём "
            f"{volume_from_density(formula, z, density):.3f} Å³; "
            f"объём введённой ячейки — {volume:.3f} Å³")

    return TheoryResult(
        formula=formula,
        molar_mass=mass,
        space_group_number=number,
        space_group=item.label,
        crystal_system=system,
        centering=item.centering,
        cell=cell,
        volume_A3=volume,
        lines=lines,
        conditions=reflection_conditions(number, setting),
        notes=notes,
        z=float(z),
        density=float(density) if density is not None else None,
        wavelength=float(wavelength),
    )


def theoretical_pattern_from_cif(cif_path: str,
                                wavelength: float = 1.5406,
                                d_min: float = 0.8,
                                max_index: int | None = None) -> TheoryResult:
    """Теоретический порошковый паттерн по структуре из файла CIF.

    В отличие от :func:`theoretical_pattern`, интенсивности здесь не оценка, а
    настоящие значения: рассчитываются структурные факторы ``|F|²`` по
    координатам атомов, умножаются на фактор Лоренца–поляризации, кратность и
    температурный фактор (если в CIF есть ``B_iso``/``U_iso``).

    Погашения при этом учитываются «сами собой»: отражение с нулевым
    структурным фактором не даёт вклада, поэтому и систематические, и
    случайные погашения отсутствуют в результате.

    Ячейка, группа и состав берутся из самого CIF — вводить их вручную не
    нужно.
    """
    from .cif import read_cif, structure_from_cif
    from .scattering_factor import structure_lines

    path = Path(cif_path)
    if not path.is_file():
        raise ValueError(f"файл CIF не найден: {path}")
    structure = structure_from_cif(read_cif(path), source=str(path))
    if not structure.atoms:
        raise ValueError("в CIF нет атомных позиций")
    number = structure.space_group_number
    if number is None:
        raise ValueError("в CIF не указан номер пространственной группы")
    item = settings_for(int(number))[0]
    system = _metric_system(int(number), 0)
    cell = cell_parameters(system, structure.cell)
    volume = cell_volume(system, cell)
    formula = structure.formula or ""
    mass = molar_mass(formula) if formula else 0.0

    if max_index is None:
        max_index = _index_bound(cell, system, d_min, None)
    raw_lines = structure_lines(structure, wavelength=wavelength, d_min=d_min,
                                max_index=max_index)
    lines = [
        Reflection(
            hkl=_canonical_hkl(item.hkl, system),
            d_A=item.d_A,
            two_theta_deg=item.two_theta_deg,
            multiplicity=item.multiplicity,
            intensity=item.intensity,
        )
        for item in raw_lines
    ]
    lines.sort(key=lambda line: -line.d_A)

    notes = [
        "интенсивности рассчитаны по структуре (|F|²·LP·m), а не оценены "
        "по модели «средней структуры»",
        "погашения учтены автоматически: отражения с нулевым структурным "
        "фактором не дают вклада",
    ]
    if not any(atom.b_iso for atom in structure.atoms):
        notes.append(
            "в CIF нет температурных факторов (B_iso/U_iso) — поправка Дебая–"
            "Валлера не учтена")
    if not conditions_complete(int(number), 0):
        notes.append(
            "условия в стиле International Tables показаны для основных зон: "
            "у этой группы есть условные погашения, которые одним правилом "
            "не выражаются")
    if item.is_rhombohedral_axes:
        notes.append("R-группа задана в ромбоэдрических осях "
                     "(a = b = c, α = β = γ)")
    elif 143 <= int(number) <= 167:
        notes.append("R-группа задана в гексагональных осях "
                     "(a = b ≠ c, γ = 120°)")

    return TheoryResult(
        formula=formula,
        molar_mass=mass,
        space_group_number=int(number),
        space_group=item.label,
        crystal_system=system,
        centering=item.centering,
        cell=cell,
        volume_A3=volume,
        lines=lines,
        conditions=reflection_conditions(int(number), 0),
        notes=notes,
        z=float(structure.z) if structure.z else None,
        density=None,
        wavelength=float(wavelength),
    )


def _estimate_intensities(lines: list[Reflection], counts: dict[str, int],
                          z: float, wavelength: float) -> None:
    """Оценка интенсивностей: I ∝ m·Z·Σf²·LP (нормировка на 100)."""
    raw: list[float] = []
    for line in lines:
        if line.d_A <= 0:
            raw.append(0.0)
            continue
        s = 1.0 / (2.0 * line.d_A)
        sum_f2 = sum(count * scattering_factor(symbol, s) ** 2
                     for symbol, count in counts.items())
        theta = math.asin(min(1.0, wavelength / (2.0 * line.d_A)))
        lp = (1.0 + math.cos(2 * theta) ** 2) / (
            math.sin(theta) ** 2 * math.cos(theta))
        raw.append(line.multiplicity * z * sum_f2 * lp)
    strongest = max(raw) if raw else 0.0
    for line, value in zip(lines, raw):
        line.intensity = (value / strongest * 100.0) if strongest > 0 else 0.0


def simulated_profile(lines: Sequence[Reflection], wavelength: float = 1.5406,
                      fwhm_deg: float = 0.15,
                      two_theta_min: float = 5.0,
                      two_theta_max: float = 80.0,
                      step: float = 0.01) -> tuple[np.ndarray, np.ndarray]:
    """Модельный профиль по теоретическим линиям (псевдо-Войг)."""
    from .crystal import pseudo_voigt

    x = np.arange(two_theta_min, two_theta_max + step / 2.0, step)
    y = np.zeros_like(x)
    for line in lines:
        if line.two_theta_deg is None or not line.intensity:
            continue
        y += line.intensity * pseudo_voigt(x, line.two_theta_deg, fwhm_deg, 0.5)
    return x, y
