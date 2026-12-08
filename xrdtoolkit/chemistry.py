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
    "formula_counts",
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


#: Служебный символ безусловного разделителя частей формулы.
_PART_SEPARATOR = "\x01"

#: Однозначные разделители частей формулы (запись гидрата).
_SEPARATORS = ("·", "*", "–", "—")


def _read_number(text: str, index: int) -> tuple[float, int]:
    """Читает число (целое или десятичное) с позиции ``index``.

    Возвращает пару (значение, позиция за прочитанным числом). Если цифр
    нет, значение равно 1, а позиция не меняется.
    """
    start = index
    while index < len(text) and text[index].isdigit():
        index += 1
    if index == start:
        return 1.0, index
    value = float(int(text[start:index]))
    if (index + 1 < len(text) and text[index] == "."
            and text[index + 1].isdigit()):
        index += 1
        fraction_start = index
        while index < len(text) and text[index].isdigit():
            index += 1
        value += float("0." + text[fraction_start:index])
    return value, index


def _parse_group(text: str, index: int = 0,
                 nested: bool = False) -> tuple[dict[str, float], int]:
    """Разбирает группу формулы (скобки и элементы) в счётчики атомов.

    Возвращает пару (счётчики, позиция). Вложенная группа заканчивается на
    закрывающей скобке: позиция указывает на неё.
    """
    counts: dict[str, float] = {}
    while index < len(text):
        char = text[index]
        if char.isspace():
            index += 1
            continue
        if char == ")":
            if nested:
                return counts, index
            raise FormulaError("не удалось разобрать формулу: лишняя закрывающая скобка")
        if char == "(":
            index += 1
            inner, index = _parse_group(text, index, True)
            if index >= len(text) or text[index] != ")":
                raise FormulaError("не удалось разобрать формулу: скобка не закрыта")
            index += 1
            multiplier, index = _read_number(text, index)
            for symbol, value in inner.items():
                counts[symbol] = counts.get(symbol, 0.0) + value * multiplier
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
            # Коэффициент может отделяться от элемента пробелом:
            # «Fe 2 O 3» читается как Fe2O3.
            while index < len(text) and text[index].isspace():
                index += 1
            value, index = _read_number(text, index)
            counts[symbol] = counts.get(symbol, 0.0) + value
            continue
        index += 1
    return counts, index


def _normalize_separators(formula: str) -> str:
    """Заменяет однозначные разделители частей на служебный символ."""
    for char in _SEPARATORS:
        formula = formula.replace(char, _PART_SEPARATOR)
    return formula


def _paren_depth_before(text: str, index: int) -> int:
    """Глубина вложенных скобок перед позицией ``index``."""
    depth = 0
    for position in range(min(index, len(text))):
        if text[position] == "(":
            depth += 1
        elif text[position] == ")" and depth > 0:
            depth -= 1
    return depth


def _looks_like_water(part: str) -> bool:
    """Похоже ли содержимое части формулы на воду (H2O или кратное ему).

    Часть разбирается тем же разбором, что и основной парсер, поэтому
    точки внутри неё читаются как десятичные.
    """
    try:
        counts, index = _parse_group(part, 0, True)
    except FormulaError:
        return False
    if part[index:].strip():
        return False
    if len(counts) != 2:
        return False
    hydrogen = counts.get("H")
    oxygen = counts.get("O")
    if hydrogen is None or oxygen is None:
        return False
    if oxygen <= 0.0:
        return False
    return abs(hydrogen - 2.0 * oxygen) < 1e-9


def _distinct_elements_before(text: str, index: int) -> int:
    """Число различных элементов в части формулы перед позицией ``index``.

    Учитываются элементы той части, в которой стоит точка: часть начинается
    после последнего безусловного разделителя («·», «*», «–», «—»).
    """
    start = 0
    for position in range(index - 1, -1, -1):
        if text[position] == _PART_SEPARATOR:
            start = position + 1
            break
    elements: set[str] = set()
    position = start
    while position < index and position < len(text):
        char = text[position]
        if "A" <= char <= "Z":
            symbol = char
            if position + 1 < len(text) and "a" <= text[position + 1] <= "z":
                symbol += text[position + 1]
            elements.add(symbol)
        position += 1
    return len(elements)


def _classify_dot(text: str, dot: int) -> str:
    """Роль точки в формуле: ``"decimal"`` или ``"separator"``.

    Правило (общее с ядром C++):
    * точка внутри скобок всегда десятичная — структура группы важнее;
    * точка, после которой нет цифр, разделяет части формулы;
    * точка перед ЦЕЛЫМ числом без ведущих нулей, за которым идёт вода
      (состав ровно H2O), разделяет части: это legacy-запись гидрата
      («CaSO4.2H2O»); при этом перед точой должно стоять не менее двух
      различных элементов, иначе запись («Co1.5H2O») читается как дробный
      коэффициент элемента;
    * во всех остальных случаях точка десятичная.
    """
    if _paren_depth_before(text, dot) > 0:
        return "decimal"
    after = dot + 1
    while after < len(text) and text[after].isdigit():
        after += 1
    if after == dot + 1:
        return "separator"
    if after < len(text) and text[after] == ".":
        return "decimal"
    # Множитель должен быть целым числом без ведущих нулей: «.05» — дробь.
    if after - dot - 1 > 1 and text[dot + 1] == "0":
        return "decimal"
    # Legacy-запись гидрата узнаётся только по формуле из двух и более
    # элементов: иначе («Co1.5H2O») точка — десятичная.
    if _distinct_elements_before(text, dot) < 2:
        return "decimal"
    part_end = after
    while part_end < len(text) and text[part_end] != _PART_SEPARATOR:
        part_end += 1
    if _looks_like_water(text[after:part_end]):
        return "separator"
    return "decimal"


def _split_parts(text: str) -> list[str]:
    """Разбивает формулу на части по разделителям."""
    parts: list[str] = []
    start = 0
    for index in range(len(text) + 1):
        cut = (index == len(text)
               or text[index] == _PART_SEPARATOR
               or (text[index] == "." and _classify_dot(text, index) == "separator"))
        if not cut:
            continue
        parts.append(text[start:index])
        start = index + 1
    return parts


def _format_count(value: float) -> str:
    """Число в тексте: до четырёх знаков после запятой, без хвостовых нулей."""
    text = f"{float(value):.4f}".rstrip("0").rstrip(".")
    return text


def formula_counts(formula: str) -> dict[str, float]:
    """Разбирает формулу в словарь «элемент → число атомов».

    Элементы не проверяются на известность — функция предназначена для
    офлайн-конвертеров, где допустимы нестандартные обозначения.
    Пустой словарь означает, что формулу разобрать не удалось.
    """
    text = _normalize_separators(str(formula or ""))
    counts: dict[str, float] = {}
    for raw_part in _split_parts(text):
        segment = raw_part.strip()
        if not segment:
            continue
        multiplier, position = _read_number(segment, 0)
        part, _ = _parse_group(segment, position)
        for symbol, value in part.items():
            counts[symbol] = counts.get(symbol, 0.0) + value * multiplier
    # Нулевые коэффициенты в состав не входят: «CaSO4.0H2O» — это CaSO4,
    # а не гидрат с нулём молекул воды.
    return {symbol: value for symbol, value in counts.items() if value != 0.0}


def parse_formula(formula: str) -> dict[str, float]:
    """Разбирает химическую формулу в словарь «элемент → число атомов».

    Поддерживаются скобки ``Ca(SO4)2`` и гидраты ``CaSO4·2H2O`` /
    ``CaSO4.2H2O`` / ``CaSO4*2H2O`` (множитель относится ко всей группе
    после точки: ``2H2O`` → 4 атома H и 2 атома O).

    Коэффициенты — вещественные числа: дробные коэффициенты (Co2.165)
    не округляются.

    Правило чтения ASCII-точки (общее с ядром C++):
      * точка внутри скобок всегда десятичная — структура группы важнее;
      * точка, после которой нет цифр, разделяет части формулы;
      * точка перед ЦЕЛЫМ числом без ведущих нулей, за которым идёт вода
        (состав ровно H2O), разделяет части: это legacy-запись гидрата
        («CaSO4.2H2O»); при этом перед точкой должно стоять не менее двух
        различных элементов, иначе запись («Co1.5H2O») читается как дробный
        коэффициент элемента;
      * во всех остальных случаях точка десятичная («Co1.5Fe16.5O27Sr»).

    Пробелы между частями формулы игнорируются; коэффициент элемента может
    отделяться от элемента пробелом («Fe 2 O 3» → Fe2O3). Нулевые
    коэффициенты в состав не входят («CaSO4.0H2O» → Ca1 S1 O4).
    """
    counts = formula_counts(formula)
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
        parts.append(symbol if value == 1 else symbol + _format_count(value))
    return " ".join(parts)


def format_formula(counts: dict[str, float]) -> str:
    """Формула из словаря «элемент → число» (элементы по алфавиту)."""
    parts = []
    for symbol in sorted(counts):
        value = counts[symbol]
        parts.append(symbol if value == 1 else symbol + _format_count(value))
    return " ".join(parts)
