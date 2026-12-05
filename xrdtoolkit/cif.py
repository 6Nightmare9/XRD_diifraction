"""Разбор CIF и расчёт порошкового паттерна по структуре.

Модуль решает задачу «структура → список линий для базы эталонов»:

* разбирает CIF (в том числе синтаксис CIF2 — теги ``_space_group_*``);
* раскрывает асимметричную единицу операциями симметрии;
* считает структурные факторы F(hkl) по коэффициентам Кромера–Манна
  (:mod:`xrdtoolkit.scattering`);
* собирает порошковые линии: d, кратность, интенсивность (с учётом
  поляризационно-Лоренцевского множителя).

Систематические погашения учитываются автоматически: у погашенного отражения
структурный фактор равен нулю.

Замечание: RIR (коэффициент Хилла–Хоуарда) здесь **не** рассчитывается —
для этого нужен массовый коэффициент поглощения, которого нет в открытых
наборах коэффициентов Кромера–Манна. RIR подставляется из внешней таблицы
(например, экспорта из ICDD PDF-4+) либо задаётся вручную.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np

from .crystal import cell_volume, d_spacing, metric_tensor
from .scattering import scattering_factor

__all__ = [
    "CifAtom",
    "CifStructure",
    "SymOp",
    "parse_cif",
    "read_cif",
    "parse_symop",
    "expand_positions",
    "structure_factor",
    "powder_lines",
    "crystal_system_of",
    "centering_of",
    "trigonal_setting",
    "elements_from_formula",
]

# --- разбор CIF ------------------------------------------------------------


def _tokenize_line(line: str) -> list[str]:
    """Разбивает строку CIF на токены с учётом кавычек."""
    tokens: list[str] = []
    index = 0
    length = len(line)
    while index < length:
        char = line[index]
        if char in " \t":
            index += 1
            continue
        if char in "'\"":
            quote = char
            index += 1
            start = index
            while index < length:
                if line[index] == quote and (index + 1 >= length or line[index + 1] != quote):
                    break
                index += 1
            tokens.append(line[start:index])
            index += 1
            continue
        start = index
        while index < length and line[index] not in " \t":
            index += 1
        tokens.append(line[start:index])
    return tokens


@dataclass
class CifBlock:
    """Один блок данных CIF: теги и петли (loop)."""

    name: str = ""
    items: dict[str, str] = field(default_factory=dict)
    loops: list[tuple[list[str], list[list[str]]]] = field(default_factory=list)

    def get(self, *names: str, default=None):
        """Значение первого подходящего тега (поддерживаются варианты имён)."""
        for name in names:
            if name in self.items:
                return self.items[name]
        return default

    def loop_values(self, *names: str) -> list[list[str]]:
        """Строки петли, содержащей хотя бы один из указанных тегов."""
        for tags, rows in self.loops:
            if any(name in tags for name in names):
                return rows
        return []

    def column(self, *names: str) -> list[str]:
        """Значения одного столбца петли (по первому подходящему тегу)."""
        for tags, rows in self.loops:
            for name in names:
                if name in tags:
                    index = tags.index(name)
                    return [row[index] if index < len(row) else "" for row in rows]
        return []


def parse_cif(text: str) -> CifBlock:
    """Разбирает текст CIF в блок данных.

    Поддерживаются одиночные теги, петли (loop_), значения в кавычках и
    многострочные значения. Неизвестные теги игнорируются.
    """
    lines = text.splitlines()
    block = CifBlock()
    index = 0
    while index < len(lines):
        raw = lines[index].strip()
        index += 1
        if not raw or raw.startswith("#"):
            continue
        if raw.lower().startswith("data_"):
            block.name = raw[5:]
            continue
        if raw.lower() == "loop_":
            tags: list[str] = []
            while index < len(lines):
                candidate = lines[index].strip()
                if candidate.startswith("_"):
                    tags.append(candidate.split()[0])
                    index += 1
                else:
                    break
            rows: list[list[str]] = []
            current: list[str] = []
            pending = ""
            while index < len(lines):
                candidate = lines[index]
                stripped = candidate.strip()
                index += 1
                if stripped.startswith("_") or stripped.lower() == "loop_" \
                        or stripped.lower().startswith("data_"):
                    index -= 1
                    break
                if stripped.startswith("#"):
                    continue
                tokens = _tokenize_line(stripped)
                if not tokens:
                    continue
                if pending:
                    tokens = [pending] + tokens
                    pending = ""
                for token in tokens:
                    if token.startswith("'") or token.startswith('"'):
                        pending = token
                        break
                    current.append(token)
                if len(current) >= len(tags):
                    rows.append(current[:len(tags)])
                    current = []
            if current:
                rows.append(current[:len(tags)])
            if tags:
                block.loops.append((tags, rows))
            continue
        if raw.startswith("_"):
            tokens = _tokenize_line(raw)
            tag = tokens[0]
            value = " ".join(tokens[1:])
            if not value and index < len(lines):
                value = lines[index].strip().strip("'\"")
                index += 1
            block.items[tag] = value
    return block


def read_cif(path: Path) -> CifBlock:
    """Читает CIF-файл."""
    return parse_cif(Path(path).read_text(encoding="utf-8", errors="replace"))


# --- операции симметрии ----------------------------------------------------


@dataclass
class SymOp:
    """Операция симметрии: матрица поворота и вектор переноса."""

    rotation: np.ndarray
    translation: np.ndarray

    def apply(self, position: np.ndarray) -> np.ndarray:
        return (self.rotation @ position + self.translation) % 1.0


_COMPONENT = re.compile(r"([+-]?)\s*(?:(\d+)\s*/\s*(\d+)|(\d*\.\d+)|(\d+))?\s*([xyz]?)")


def parse_symop(text: str) -> SymOp:
    """Разбирает операцию симметрии вида ``-x+1/2, y, -z+1/4``."""
    parts = [p.strip() for p in str(text).replace("'", "").split(",")]
    if len(parts) != 3:
        raise ValueError(f"некорректная операция симметрии: {text!r}")
    rotation = np.zeros((3, 3), dtype=float)
    translation = np.zeros(3, dtype=float)
    for row, part in enumerate(parts):
        part = part.replace(" ", "").lower()
        sign = 1.0
        index = 0
        while index < len(part):
            char = part[index]
            if char == "+":
                index += 1
                continue
            if char == "-":
                sign = -sign
                index += 1
                continue
            match = re.match(r"(\d+)/(\d+)", part[index:])
            if match:
                translation[row] += sign * float(match.group(1)) / float(match.group(2))
                index += match.end()
                continue
            match = re.match(r"\d*\.\d+", part[index:])
            if match:
                translation[row] += sign * float(match.group(0))
                index += match.end()
                continue
            match = re.match(r"\d+", part[index:])
            if match and part[index:index + match.end() + 1] in ("1/2", "2/3", "3/4"):
                pass
            if char in "xyz":
                column = "xyz".index(char)
                rotation[row, column] += sign
                sign = 1.0
                index += 1
                continue
            index += 1
    return SymOp(rotation=rotation, translation=translation)


# --- структура -------------------------------------------------------------


@dataclass
class CifAtom:
    """Атом в асимметричной единицее."""

    label: str
    element: str
    fx: float
    fy: float
    fz: float
    occupancy: float = 1.0
    b_iso: float | None = None  # изотропный температурный фактор, Å²


@dataclass
class CifStructure:
    """Кристаллическая структура, разобранная из CIF."""

    name: str = ""
    formula: str = ""
    cell: dict = field(default_factory=dict)
    space_group: str = ""
    space_group_number: int | None = None
    z: int | None = None  # число формульных единиц в ячейке (_cell_formula_units_Z)
    atoms: list[CifAtom] = field(default_factory=list)
    symops: list[SymOp] = field(default_factory=list)
    density: float | None = None
    source: str = ""
    system: str = ""

    @property
    def crystal_system(self) -> str:
        if self.system:
            return self.system
        return crystal_system_of(self.space_group_number, self.space_group)

    @property
    def centering(self) -> str:
        return centering_of(self.space_group_number, self.space_group)


def _to_float(text, default=None):
    if text is None:
        return default
    value = str(text).strip().strip("'\"")
    if not value or value.upper() in {"?", ".", "NA", "N/A", "NONE", "NULL"}:
        return default
    match = re.match(r"^([-+0-9.eE]+)\(\d+\)$", value)
    if match:
        value = match.group(1)
    try:
        return float(value)
    except ValueError:
        return default


def element_from_label(label: str) -> str:
    """Химический символ из метки атома (``FeT`` → ``Fe``, ``Cu1`` → ``Cu``)."""
    match = re.match(r"([A-Z][a-z]?)", str(label).strip())
    return match.group(1) if match else str(label).strip()


def elements_from_formula(formula: str) -> list[str]:
    """Список элементов из химической формулы (по порядку возрастания Z)."""
    found = set(re.findall(r"([A-Z][a-z]?)", str(formula or "")))
    from .scattering import ATOMIC_NUMBER

    return sorted(found, key=lambda s: (ATOMIC_NUMBER.get(s, 999), s))


def structure_from_cif(block: CifBlock, source: str = "") -> CifStructure:
    """Собирает структуру из разобранного блока CIF."""
    cell = {
        "a": _to_float(block.get("_cell_length_a")),
        "b": _to_float(block.get("_cell_length_b")),
        "c": _to_float(block.get("_cell_length_c")),
        "alpha": _to_float(block.get("_cell_angle_alpha"), 90.0),
        "beta": _to_float(block.get("_cell_angle_beta"), 90.0),
        "gamma": _to_float(block.get("_cell_angle_gamma"), 90.0),
    }
    space_group = str(block.get("_symmetry_space_group_name_H-M",
                               "_space_group_name_H-M_alt",
                               "_symmetry_space_group_name_Hall",
                               "_space_group_name_Hall") or "")
    number = _to_float(block.get("_symmetry_Int_Tables_number",
                                 "_space_group_IT_number"))
    formula = str(block.get("_chemical_formula_sum",
                            "_chemical_formula_structural",
                            "_chemical_formula_moiety") or "")
    z_value = _to_float(block.get("_cell_formula_units_Z"))
    z_int = int(z_value) if z_value and z_value > 0 else None

    labels = block.column("_atom_site_label", "_atom_site_type_symbol")
    types = block.column("_atom_site_type_symbol")
    fx = block.column("_atom_site_fract_x")
    fy = block.column("_atom_site_fract_y")
    fz = block.column("_atom_site_fract_z")
    occ = block.column("_atom_site_occupancy")
    b_iso = block.column("_atom_site_B_iso_or_equiv")
    u_iso = block.column("_atom_site_U_iso_or_equiv")
    atoms: list[CifAtom] = []
    for index in range(len(fx)):
        label = labels[index] if index < len(labels) else ""
        element = types[index] if index < len(types) and types[index] else element_from_label(label)
        element = element_from_label(element)
        x = _to_float(fx[index])
        y = _to_float(fy[index])
        z = _to_float(fz[index])
        if x is None or y is None or z is None:
            continue
        occupancy = _to_float(occ[index], 1.0) if index < len(occ) else 1.0
        # температурный фактор: B_iso или U_iso (U = B·4π²/8)
        b_value = None
        if index < len(b_iso):
            b_value = _to_float(b_iso[index])
        if b_value is None and index < len(u_iso):
            u_value = _to_float(u_iso[index])
            if u_value is not None:
                b_value = u_value * 8.0 / (math.pi ** 2)
        atoms.append(CifAtom(label=label or element, element=element,
                             fx=x, fy=y, fz=z,
                             occupancy=1.0 if occupancy is None else occupancy,
                             b_iso=b_value))

    symops: list[SymOp] = []
    raw_ops = block.loop_values("_symmetry_equiv_pos_as_xyz",
                                "_space_group_symop_operation_xyz")
    if not raw_ops:
        raw_ops = block.loop_values("_space_group_symop_operation_xyz")
    for row in raw_ops:
        text = row[0] if row else ""
        if not text:
            continue
        try:
            symops.append(parse_symop(text))
        except ValueError:
            continue

    density = _to_float(block.get("_cell_density", "_exptl_crystal_density_density"))
    system = crystal_system_of(number, space_group)
    if system == "trigonal":
        system = trigonal_setting(cell)
    return CifStructure(
        name=str(block.get("_chemical_name_mineral",
                           "_chemical_name_systematic",
                           "_chemical_name_common") or block.name),
        formula=formula,
        cell=cell,
        space_group=space_group.strip(),
        space_group_number=int(number) if number is not None else None,
        z=z_int,
        atoms=atoms,
        symops=symops,
        density=density,
        source=source,
        system=system,
    )


# --- пространственная группа ------------------------------------------------

_CRYSTAL_SYSTEM_BY_NUMBER = [
    (1, 2, "triclinic"),
    (3, 15, "monoclinic"),
    (16, 74, "orthorhombic"),
    (75, 142, "tetragonal"),
    (143, 167, "trigonal"),
    (168, 194, "hexagonal"),
    (195, 230, "cubic"),
]


def crystal_system_of(number: int | None, symbol: str = "") -> str:
    """Кристаллическая система по номеру (или символу) пространственной группы.

    Номер из International Tables — надёжный источник; символ используется как
    запасной путь, поэтому перед сравнением из него убираются пробелы, символ
    подчёркивания и суффикс установки (``:H``, ``:R``, ``:1``).
    """
    if number:
        for low, high, system in _CRYSTAL_SYSTEM_BY_NUMBER:
            if low <= number <= high:
                return system
    text = re.sub(r"[\s_]+", "", str(symbol or "").strip().upper())
    text = text.split(":")[0]
    if not text:
        return "triclinic"
    if len(text) > 2 and text[1] == "1" and text[0] in "PCIFAB" and text[2] != "1":
        # полная форма символа: «C 1 2/c 1» → «C2/C»
        text = text[0] + text[2:]
    if len(text) > 2 and text.endswith("1"):
        # полная форма символа: «C 1 m 1» → «Cm»
        text = text[:-1]
    if text.startswith(("P-3", "R-3")):
        return "trigonal"
    if text.startswith(("P6", "H-3", "H3")):
        return "hexagonal"
    if text.startswith(("P4", "I4")):
        return "tetragonal"
    if text.startswith(("P3", "R3")):
        return "trigonal"
    if "-3" in text or text == "FDDD":
        return "cubic"
    if text.startswith(("P2", "C2", "A2", "B2", "I2")):
        # «P2», «P21», «P21/c» — моно­клиная; «P212121» — ортогональная
        return "monoclinic" if text.count("2") <= 1 else "orthorhombic"
    if text in {"PM", "PC", "CM", "CC", "AM", "BM"}:
        return "monoclinic"          # «P m», «C c» — плоскости скольжения P1
    if text.startswith(("P1", "P-1")):
        return "triclinic"
    if text.startswith(("P", "C", "F", "I", "A", "B")):
        return "orthorhombic"
    return "triclinic"


def centering_of(number: int | None, symbol: str = "") -> str:
    """Тип центрировки (P, A, B, C, I, F, R) по символу группы."""
    text = str(symbol or "").strip().upper()
    if not text:
        return "P"
    head = text[0]
    if head in {"P", "A", "B", "C", "I", "F", "R"}:
        # «H» — трёхосевая центрировка (не поддерживается нашей моделью)
        return head
    return "P"


def trigonal_setting(cell: dict) -> str:
    """Установка ячейки для тригональных групп (143…167).

    Возвращает ``"trigonal"`` для гексагональных осей (a = b ≠ c, γ = 120°) и
    ``"rhombohedral"`` для ромбоэдрической примитивной ячейки (a = b = c,
    α = β = γ ≠ 90°). Метрики у этих установок разные, поэтому система
    определяется по углам ячейки, а не только по номеру пространственной группы.
    """
    alpha = float(cell.get("alpha") or 90.0)
    beta = float(cell.get("beta") or 90.0)
    gamma = float(cell.get("gamma") or 90.0)
    if abs(gamma - 120.0) < 1.0 and abs(alpha - 90.0) < 1.0:
        return "trigonal"
    if (abs(alpha - beta) < 1.0 and abs(beta - gamma) < 1.0
            and abs(alpha - 90.0) > 1.0):
        return "rhombohedral"
    return "trigonal"


# --- расчёт паттерна --------------------------------------------------------


def expand_positions_detailed(
    structure: CifStructure,
    tolerance: float = 1e-3,
) -> list[tuple[str, float, float, float, float, float | None]]:
    """Раскрывает асимметричную единицу в позиции всей ячейки.

    Возвращает список ``(элемент, x, y, z, занятость, B_iso)``. Дубликаты (в
    том числе на границе периодической ячейки) удаляются по правилу
    минимального образа: две позиции считаются одной и той же, если они
    совпадают в пределах ``tolerance`` по долям ячейки.
    """
    operations = structure.symops or [SymOp(np.eye(3), np.zeros(3))]
    kept: list[tuple[str, float, float, float, float, float | None]] = []
    for atom in structure.atoms:
        base = np.array([atom.fx, atom.fy, atom.fz], dtype=float)
        for operation in operations:
            position = operation.apply(base)
            if any(_same_site(entry, position, tolerance)
                   for entry in kept if entry[0] == atom.element):
                continue
            kept.append((atom.element, float(position[0]), float(position[1]),
                         float(position[2]), atom.occupancy, atom.b_iso))
    return kept


def expand_positions(structure: CifStructure,
                     tolerance: float = 1e-3) -> list[tuple[str, float, float, float, float]]:
    """Раскрывает асимметричную единицу в позиции всей ячейки.

    Возвращает список ``(элемент, x, y, z, занятость)``. Дубликаты (в том
    числе на границе периодической ячейки) удаляются по правилу минимального
    образа: две позиции считаются одной и той же, если они совпадают в
    пределах ``tolerance`` по долям ячейки.
    """
    return [entry[:5] for entry in expand_positions_detailed(structure, tolerance)]


def _same_site(entry: tuple, position: np.ndarray, tolerance: float) -> bool:
    """Совпадают ли позиция и уже сохранённая (с учётом периодичности)."""
    for index in range(3):
        difference = abs(entry[index + 1] - position[index]) % 1.0
        if min(difference, 1.0 - difference) > tolerance:
            return False
    return True


def structure_factor(metric: np.ndarray, hkl: Sequence[int],
                     positions: Sequence[tuple], d: float) -> complex:
    """Структурный фактор F(hkl) для заданных позиций атомов."""
    h, k, l = (int(v) for v in hkl)
    s = 1.0 / (2.0 * d)
    total = 0j
    for element, x, y, z, occupancy in positions:
        factor = scattering_factor(element, s)
        phase = 2.0 * math.pi * (h * x + k * y + l * z)
        total += occupancy * factor * complex(math.cos(phase), math.sin(phase))
    return total


@dataclass
class PowderLine:
    """Одна линия порошкового паттерна."""

    hkl: tuple[int, int, int]
    d_A: float
    multiplicity: int
    intensity: float
    two_theta: float | None = None


def powder_lines(structure: CifStructure, wavelength: float = 1.5406,
                 d_min: float = 1.0, max_index: int = 24) -> list[PowderLine]:
    """Рассчитывает порошковый паттерн структуры.

    Возвращает линии, отсортированные по убыванию интенсивности; интенсивность
    нормирована на 100 (для самой сильной линии).
    """
    cell = structure.cell
    if not cell.get("a"):
        return []
    system = structure.crystal_system
    positions = expand_positions(structure)
    if not positions:
        return []

    metric = metric_tensor(system, cell)
    lines: dict[tuple, PowderLine] = {}
    h_max = max_index
    for h in range(-h_max, h_max + 1):
        for k in range(-h_max, h_max + 1):
            for l in range(-h_max, h_max + 1):
                if h == 0 and k == 0 and l == 0:
                    continue
                d = _d_from_metric(metric, (h, k, l))
                if d is None or d < d_min:
                    continue
                factor = structure_factor(metric, (h, k, l), positions, d)
                amplitude = abs(factor) ** 2
                if amplitude < 1e-6:
                    continue
                key = _line_key(d)
                theta = math.asin(min(1.0, wavelength / (2.0 * d)))
                lp = (1.0 + math.cos(2 * theta) ** 2) / (
                    math.sin(theta) ** 2 * math.cos(theta))
                current = lines.get(key)
                if current is None:
                    lines[key] = PowderLine(hkl=(h, k, l), d_A=d, multiplicity=1,
                                            intensity=amplitude * lp)
                else:
                    current.multiplicity += 1
                    current.intensity += amplitude * lp
    result = list(lines.values())
    if not result:
        return []
    strongest = max(line.intensity for line in result)
    for line in result:
        line.intensity = line.intensity / strongest * 100.0
        theta = math.asin(min(1.0, wavelength / (2.0 * line.d_A)))
        line.two_theta = math.degrees(2.0 * theta)
    result.sort(key=lambda line: (-line.intensity, line.d_A))
    # оставляем представителя семейства с наибольшей интенсивностью отражения
    return result


def _d_from_metric(metric: np.ndarray, hkl: Sequence[int]) -> float | None:
    vector = np.array([float(v) for v in hkl])
    try:
        inverse = np.linalg.inv(metric)
    except np.linalg.LinAlgError:  # pragma: no cover
        return None
    value = float(vector @ inverse @ vector)
    if value <= 0:
        return None
    return 1.0 / math.sqrt(value)


def _line_key(d: float, tolerance: float = 2e-3) -> tuple:
    """Ключ семейства линий: отражения с одинаковым d попадают в одну линию."""
    return (int(round(d / tolerance)),)


def cell_volume_A3(structure: CifStructure) -> float:
    """Объём ячейки в Å³."""
    return cell_volume(structure.crystal_system, structure.cell)
