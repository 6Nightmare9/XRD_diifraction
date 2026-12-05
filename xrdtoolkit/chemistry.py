"""Химические формулы: разбор, молярная масса, соглашение COD.

Модуль используется и ядром расчёта (теоретический паттерн по составу),
и офлайн-конвертером COD → база эталонов, поэтому разбор формулы
реализован один раз.

Атомные массы — стандартные значения IUPAC (2019, обычные интервалы).
"""

from __future__ import annotations

import math
import re

__all__ = [
    "ATOMIC_MASSES",
    "FormulaError",
    "parse_formula",
    "molar_mass",
    "cod_formula",
    "format_formula",
]


class FormulaError(ValueError):
    """Некорректная химическая формула."""


#: Стандартные атомные массы, г/моль (IUPAC).
ATOMIC_MASSES: dict[str, float] = {
    "H": 1.008,
    "He": 4.0026022,
    "Li": 6.94,
    "Be": 9.01218315,
    "B": 10.81,
    "C": 12.011,
    "N": 14.007,
    "O": 15.999,
    "F": 18.9984031636,
    "Ne": 20.17976,
    "Na": 22.989769282,
    "Mg": 24.305,
    "Al": 26.98153857,
    "Si": 28.085,
    "P": 30.9737619985,
    "S": 32.06,
    "Cl": 35.45,
    "Ar": 39.9481,
    "K": 39.09831,
    "Ca": 40.0784,
    "Sc": 44.9559085,
    "Ti": 47.8671,
    "V": 50.94151,
    "Cr": 51.99616,
    "Mn": 54.9380443,
    "Fe": 55.8452,
    "Co": 58.9331944,
    "Ni": 58.69344,
    "Cu": 63.5463,
    "Zn": 65.382,
    "Ga": 69.7231,
    "Ge": 72.6308,
    "As": 74.9215956,
    "Se": 78.9718,
    "Br": 79.904,
    "Kr": 83.7982,
    "Rb": 85.46783,
    "Sr": 87.621,
    "Y": 88.905842,
    "Zr": 91.2242,
    "Nb": 92.906372,
    "Mo": 95.951,
    "Tc": 98.0,
    "Ru": 101.072,
    "Rh": 102.905502,
    "Pd": 106.421,
    "Ag": 107.86822,
    "Cd": 112.4144,
    "In": 114.8181,
    "Sn": 118.7107,
    "Sb": 121.7601,
    "Te": 127.603,
    "I": 126.904473,
    "Xe": 131.2936,
    "Cs": 132.905451966,
    "Ba": 137.3277,
    "La": 138.905477,
    "Ce": 140.1161,
    "Pr": 140.907662,
    "Nd": 144.2423,
    "Pm": 145.0,
    "Sm": 150.362,
    "Eu": 151.9641,
    "Gd": 157.253,
    "Tb": 158.925352,
    "Dy": 162.5001,
    "Ho": 164.930332,
    "Er": 167.2593,
    "Tm": 168.934222,
    "Yb": 173.0451,
    "Lu": 174.96681,
    "Hf": 178.492,
    "Ta": 180.947882,
    "W": 183.841,
    "Re": 186.2071,
    "Os": 190.233,
    "Ir": 192.2173,
    "Pt": 195.0849,
    "Au": 196.9665695,
    "Hg": 200.5923,
    "Tl": 204.38,
    "Pb": 207.21,
    "Bi": 208.980401,
    "Po": 209.0,
    "At": 210.0,
    "Rn": 222.0,
    "Fr": 223.0,
    "Ra": 226.0,
    "Ac": 227.0,
    "Th": 232.03774,
    "Pa": 231.035882,
    "U": 238.028913,
    "Np": 237.0,
    "Pu": 244.0,
    "Am": 243.0,
    "Cm": 247.0,
    "Bk": 247.0,
    "Cf": 251.0,
    "Es": 252.0,
    "Fm": 257.0,
    "Md": 258.0,
    "No": 259.0,
    "Lr": 266.0,
    "Rf": 267.0,
    "Db": 268.0,
    "Sg": 269.0,
    "Bh": 270.0,
    "Hs": 269.0,
    "Mt": 278.0,
    "Ds": 281.0,
    "Rg": 282.0,
    "Cn": 285.0,
    "Nh": 286.0,
    "Fl": 289.0,
    "Mc": 289.0,
    "Lv": 293.0,
    "Ts": 294.0,
    "Og": 294.0,
    "Uue": 315.0,}


def _read_number(text: str, index: int) -> tuple[int, int]:
    """Читает целое число, начиная с позиции ``index``; возвращает (значение, позиция)."""
    start = index
    while index < len(text) and text[index].isdigit():
        index += 1
    if index == start:
        return 1, index
    return int(text[start:index]), index


def _parse_group(text: str) -> dict[str, int]:
    """Разбирает группу формулы (скобки и элементы) в счётчики атомов."""
    counts: dict[str, int] = {}
    index = 0
    while index < len(text):
        char = text[index]
        if char.isspace() or char == ".":
            index += 1
            continue
        if char == "(":
            depth = 1
            end = index + 1
            while end < len(text) and depth:
                if text[end] == "(":
                    depth += 1
                elif text[end] == ")":
                    depth -= 1
                end += 1
            inner = text[index + 1:end - 1] if end > index + 1 else ""
            multiplier, position = _read_number(text, end)
            for symbol, value in _parse_group(inner).items():
                counts[symbol] = counts.get(symbol, 0) + value * multiplier
            index = position
            continue
        if char.isdigit():
            _, index = _read_number(text, index)
            continue
        if ("A" <= char <= "Z") or ("a" <= char <= "z"):
            symbol = char
            index += 1
            if index < len(text) and "a" <= text[index] <= "z":
                symbol += text[index]
                index += 1
            value, index = _read_number(text, index)
            counts[symbol] = counts.get(symbol, 0) + value
            continue
        index += 1
    return counts


def parse_formula(formula: str) -> dict[str, int]:
    """Разбирает химическую формулу в словарь «элемент → число атомов».

    Поддерживаются скобки ``Ca(SO4)2`` и гидраты ``CaSO4·2H2O`` /
    ``CaSO4.2H2O`` / ``CaSO4*2H2O`` (множитель относится ко всей группе
    после точки: ``2H2O`` → 4 атома H и 2 атома O).
    """
    text = str(formula or "")
    for char in ("·", "*", "–", "—"):
        text = text.replace(char, ".")
    counts: dict[str, int] = {}
    for segment in text.split("."):
        segment = segment.strip()
        if not segment:
            continue
        multiplier, position = _read_number(segment, 0)
        for symbol, value in _parse_group(segment[position:]).items():
            counts[symbol] = counts.get(symbol, 0) + value * multiplier
    if not counts:
        raise FormulaError(f"не удалось разобрать формулу: {formula!r}")
    unknown = [s for s in counts if s not in ATOMIC_MASSES]
    if unknown:
        raise FormulaError(
            "неизвестные элементы в формуле: " + ", ".join(sorted(unknown)))
    return counts


def molar_mass(formula: str) -> float:
    """Молярная масса формулы, г/моль."""
    counts = parse_formula(formula)
    total = 0.0
    for symbol, count in counts.items():
        total += ATOMIC_MASSES[symbol] * count
    return total


def cod_formula(formula: str) -> str:
    """Приводит формулу к соглашению COD: элементы по алфавиту, кратные
    индексы, единицы не пишутся.

    Примеры: ``NaCl`` → ``Cl Na``; ``Al2O3`` → ``Al2 O3``; ``CaCO3`` →
    ``C Ca O3``; ``H2SO4`` → ``H2 O4 S``; ``CaSO4·2H2O`` → ``Ca H4 O6 S``.
    """
    counts = parse_formula(formula)
    parts = []
    for symbol in sorted(counts):
        value = counts[symbol]
        parts.append(f"{symbol}{value if value != 1 else ''}")
    return " ".join(parts)


def format_formula(counts: dict[str, int]) -> str:
    """Формула из словаря «элемент → число» (элементы по алфавиту)."""
    parts = []
    for symbol in sorted(counts):
        value = counts[symbol]
        parts.append(f"{symbol}{value if value != 1 else ''}")
    return " ".join(parts)
