"""Симметрия пространственных групп: операции и условия систематических погашений.

Модуль отвечает на вопрос «разрешено ли отражение (hkl) в данной пространственной
группе» строго, а не по приближённой таблице.

**Как это считается.** Группа задаётся списком операций ``(R | t)``. Для отражения
``h`` операция переводит его в ``Rᵀh``; все операции разбиваются на орбиты по
значению ``Rᵀh``. Структурный фактор раскладывается как

.. math:: F(h) = \\sum_g S_g\\,F_{asym}(g), \\qquad
          S_g = \\sum_{i:\\,R_i^T h = g} \\exp(2\\pi i\\, h\\cdot t_i).

Отражение *систематически погашено* тогда и только тогда, когда все ``S_g``
равны нулю: тогда ``F(h) = 0`` при любом содержимом асимметричной единицы,
то есть погашение вызвано симметрией, а не расположением атомов.

Суммы фаз считаются точно: фазы — корни из единицы порядка 24, поэтому они
представляются элементами кольца ``Z[ζ₂₄]`` (модуль ``Φ₂₄(x) = x⁸ − x⁴ + 1``)
с целыми коэффициентами. Никакого округления — «почти нулевая» сумма фаз
не считается нулём.

**Источник данных.** Таблица пространственных групп (564 установки по
International Tables) взята из проекта *gemmi* (таблица ``tools/gen_sg_table.py``),
операции восстановлены из Холл-символов. Полный перечень установок — в
``xrdtoolkit/data/space_groups.json``.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache
from math import gcd
from pathlib import Path
from typing import Callable, Sequence

__all__ = [
    "SpaceGroupSetting",
    "settings_for",
    "standard_setting",
    "operations",
    "centering_of",
    "reflection_allowed",
    "reflection_conditions",
    "condition_rules",
    "parsed_rules",
    "allowed_by_rules",
    "conditions_complete",
    "crystal_system_of",
]

#: Общий знаменатель для дробных переносов (1/24 — стандарт International Tables).
DEN = 24

_DATA_PATH = Path(__file__).with_name("data") / "space_groups.json"


# --- точная арифметика фаз ---------------------------------------------------

def _monomial_table() -> tuple[tuple[int, ...], ...]:
    """Базис кольца ``Z[ζ₂₄]``: 24 монома ``ζ₂₄^e`` как 8-членные векторы.

    Используется соотношение ``x⁸ ≡ x⁴ − 1`` (модуль ``Φ₂₄(x) = x⁸ − x⁴ + 1``).
    """
    table: list[tuple[int, ...]] = []

    def mono(e: int) -> tuple[int, ...]:
        e %= DEN
        if e < 8:
            vec = [0] * 8
            vec[e] = 1
            return tuple(vec)
        a, b = mono(e - 4), mono(e - 8)
        return tuple(x - y for x, y in zip(a, b))

    for e in range(DEN):
        table.append(mono(e))
    return tuple(table)


_MONO = _monomial_table()


# --- данные ------------------------------------------------------------------

@dataclass(frozen=True)
class SpaceGroupSetting:
    """Одна установка пространственной группы."""

    number: int
    ccp4: int
    hm: str
    ext: str
    qualifier: str
    hall: str
    basisop: int
    centering: str
    label: str
    operations: tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]

    @property
    def is_rhombohedral_axes(self) -> bool:
        """Ромбоэдрические оси (a = b = c, α = β = γ) вместо гексагональных."""
        return self.ext.upper() == "R"

    @property
    def origin_choice(self) -> int | None:
        """Выбор начала координат (1 или 2), если он предусмотрен."""
        if self.ext in ("1", "2"):
            return int(self.ext)
        return None


def _operations_from_entry(entry: dict) -> tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]:
    """Разворачивает запись таблицы в полный набор операций группы."""
    ops: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
    for code, t0, t1, t2 in entry["sym"]:
        rot = []
        for i in range(3):
            row = []
            for j in range(3):
                ch = code[i * 3 + j]
                row.append(1 if ch == "+" else (-1 if ch == "-" else 0))
            rot.append(tuple(row))
        flat = tuple(rot[0]) + tuple(rot[1]) + tuple(rot[2])
        for c0, c1, c2 in entry["cen"]:
            ops.append((flat, ((t0 + c0) % DEN, (t1 + c1) % DEN, (t2 + c2) % DEN)))
    return tuple(ops)


def _short_symbol(hm: str) -> str:
    """Короткий символ: ``P 1 21/c 1`` → ``P 21/c``."""
    parts = hm.split()
    if len(parts) == 5 and parts[1] == "1" and parts[3] == "1":
        parts = [parts[0], parts[2]]
    return " ".join(parts)


def _setting_note(ext: str, qualifier: str) -> str:
    """Человекочитаемое пояснение к установке (оси, начало координат)."""
    notes: list[str] = []
    if ext.upper() == "H":
        notes.append("гексагональные оси")
    elif ext.upper() == "R":
        notes.append("ромбоэдрические оси")
    elif ext in ("1", "2"):
        notes.append(f"начало координат {ext}")
    if qualifier:
        axis = qualifier[0]
        if axis in "abc":
            cell_choice = qualifier[1:2]
            note = f"уникальная ось {axis}"
            if cell_choice.isdigit():
                note += f", выбор ячейки {cell_choice}"
            notes.append(note)
        elif "-" in qualifier:
            notes.append(f"преобразование {qualifier}")
    return ", ".join(notes)


def _label(entry: dict) -> str:
    label = _short_symbol(entry["hm"])
    note = _setting_note(entry.get("ext", " "), entry.get("qualifier", ""))
    return f"{label} ({note})" if note else label


@lru_cache(maxsize=1)
def _table() -> dict[int, tuple[SpaceGroupSetting, ...]]:
    """Загружает таблицу пространственных групп (один раз на процесс)."""
    data = json.loads(_DATA_PATH.read_text(encoding="utf-8"))
    grouped: dict[int, list[SpaceGroupSetting]] = {}
    for entry in data["groups"]:
        hm = entry["hm"].strip()
        ext = entry.get("ext", " ").strip()
        centering = hm[0].upper() if hm else "P"
        if ext.upper() == "R":
            centering = "R"
        elif ext.upper() == "H":
            centering = "R"
        setting = SpaceGroupSetting(
            number=int(entry["number"]),
            ccp4=int(entry["ccp4"]),
            hm=hm,
            ext=ext,
            qualifier=entry.get("qualifier", "").strip(),
            hall=entry.get("hall", ""),
            basisop=int(entry.get("basisop", 0)),
            centering=centering,
            label=_label(entry),
            operations=_operations_from_entry(entry),
        )
        grouped.setdefault(setting.number, []).append(setting)
    return {number: tuple(items) for number, items in grouped.items()}


def settings_for(number: int) -> tuple[SpaceGroupSetting, ...]:
    """Все известные установки пространственной группы (по номеру ITA)."""
    table = _table()
    try:
        return table[int(number)]
    except KeyError:
        raise ValueError(
            f"неизвестная пространственная группа: {number} (допустимо 1…230)"
        ) from None


def standard_setting(number: int) -> SpaceGroupSetting:
    """Установка по умолчанию — первая в порядке International Tables."""
    return settings_for(number)[0]


def operations(number: int, setting: int = 0) -> tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]:
    """Операции симметрии группы: ``((R1…R9), (tx, ty, tz))`` в единицах 1/24."""
    items = settings_for(number)
    index = int(setting)
    if not 0 <= index < len(items):
        raise ValueError(f"нет установки с индексом {index} для группы {number}")
    return items[index].operations


def centering_of(number: int, setting: int = 0) -> str:
    """Тип центрировки решётки: P, A, B, C, I, F или R."""
    items = settings_for(number)
    return items[int(setting)].centering


def crystal_system_of(number: int) -> str:
    """Кристаллическая система по номеру пространственной группы."""
    number = int(number)
    if number <= 2:
        return "triclinic"
    if number <= 15:
        return "monoclinic"
    if number <= 74:
        return "orthorhombic"
    if number <= 142:
        return "tetragonal"
    if number <= 167:
        return "trigonal"
    if number <= 194:
        return "hexagonal"
    return "cubic"


# --- проверка отражений ------------------------------------------------------

def reflection_allowed(hkl: Sequence[int],
                       number: int,
                       setting: int = 0) -> bool:
    """Разрешено ли отражение (hkl) в пространственной группе.

    Проверка строгая: отражение считается погашенным, только если сумма фаз
    по всем орбитам операций равна нулю **точно**.
    """
    return _allowed_with_ops(hkl, operations(number, setting))


def _allowed_with_ops(hkl: Sequence[int],
                      ops: Sequence[tuple[tuple[int, ...], tuple[int, ...]]]) -> bool:
    """Разрешено ли отражение: хотя бы в одной орбите сумма фаз не нулевая.

    Отражение погашено систематически тогда и только тогда, когда ``S_g = 0``
    для **всех** орбит ``g``: только в этом случае ``F(h) = 0`` при любом
    содержимом асимметричной единицы.
    """
    h0, h1, h2 = (int(v) for v in hkl)
    if h0 == 0 and h1 == 0 and h2 == 0:
        return False
    buckets: dict[tuple[int, int, int], list[int]] = {}
    for rot, tr in ops:
        img = (rot[0] * h0 + rot[3] * h1 + rot[6] * h2,
               rot[1] * h0 + rot[4] * h1 + rot[7] * h2,
               rot[2] * h0 + rot[5] * h1 + rot[8] * h2)
        vec = buckets.get(img)
        if vec is None:
            vec = buckets[img] = [0] * 8
        mono = _MONO[(h0 * tr[0] + h1 * tr[1] + h2 * tr[2]) % DEN]
        for i in range(8):
            vec[i] += mono[i]
    # разрешено, если хотя бы в одной орбите сумма фаз ненулевая
    return any(any(vec) for vec in buckets.values())


# --- условия погашений (в виде, привычном в International Tables) -------------

def _family_points(family: str, system: str = "cubic",
                   limit: int = 8) -> list[tuple[int, int, int]]:
    """Опорные отражения семейства (для подбора условий).

    В гексагональной и тригональной системах зона ``hhl`` — это ``h = k``
    (знаки одинаковые): отражения ``(h, -h, l)`` относятся к другой орбите
    и могут подчиняться другому условию. В остальных системах ``h = ±k`` —
    одна орбита, и зона охватывает оба знака.
    """
    points: list[tuple[int, int, int]] = []
    rng = range(1, limit + 1)
    if family == "hkl":
        for h in rng:
            for k in rng:
                for l in rng:
                    if len({h, k, l}) == 3:
                        points.append((h, k, l))
    elif family == "00l":
        points = [(0, 0, l) for l in range(1, 13)]
    elif family == "0k0":
        points = [(0, k, 0) for k in range(1, 13)]
    elif family == "h00":
        points = [(h, 0, 0) for h in range(1, 13)]
    elif family == "h0l":
        points = [(h, 0, l) for h in rng for l in rng]
    elif family == "0kl":
        points = [(0, k, l) for k in rng for l in rng]
    elif family == "hk0":
        points = [(h, k, 0) for h in rng for k in rng]
    elif family == "hhl":
        if system in ("hexagonal", "trigonal"):
            # в гексагональной системе зоны h = k и h = −k различаются:
            # условия у них свои, поэтому они описаны отдельно
            points = [(h, h, l) for h in rng for l in rng]
        else:
            points = [(h, h, l) for h in rng for l in rng]
            points += [(h, -h, l) for h in rng for l in rng]
    elif family == "hh-l":
        points = [(-h, h, l) for h in rng for l in rng]
    return points


def _rule_applies(family: str, hkl: Sequence[int], system: str = "cubic") -> bool:
    """Относится ли отражение к семейству (зоне)."""
    h, k, l = (int(v) for v in hkl)
    if family == "hkl":
        return True
    if family == "00l":
        return h == 0 and k == 0 and l != 0
    if family == "0k0":
        return h == 0 and l == 0 and k != 0
    if family == "h00":
        return k == 0 and l == 0 and h != 0
    if family == "h0l":
        return k == 0 and h != 0 and l != 0
    if family == "0kl":
        return h == 0 and k != 0 and l != 0
    if family == "hk0":
        return l == 0 and h != 0 and k != 0
    if family == "hhl":
        if system in ("hexagonal", "trigonal"):
            return h == k != 0 and l != 0
        return abs(h) == abs(k) != 0 and l != 0
    if family == "hh-l":
        return h == -k != 0 and l != 0
    return False


def _rule_complexity(cand: tuple[str, tuple[int, int, int], int]) -> tuple:
    """Порядок сложности правила: меньше — предпочтительнее."""
    _text, coeffs, modulus = cand
    nonzero = sum(1 for c in coeffs if c)
    weight = sum(abs(c) for c in coeffs)
    return (nonzero, weight, modulus)


def _rule_candidates(family: str) -> list[tuple[str, tuple[int, int, int], int]]:
    """Правила вида ``a·h + b·k + c·l ≡ 0 (mod m)``, допустимые для семейства.

    Коэффициенты приводятся по модулю ``m``, знак выбирается канонический
    (первый ненулевой — положительный), чтобы одно и то же условие не
    описывалось несколькими способами.
    """
    axes = {"hkl": (0, 1, 2), "00l": (2,), "0k0": (1,), "h00": (0,),
            "h0l": (0, 2), "0kl": (1, 2), "hk0": (0, 1), "hhl": (0, 2),
            "hh-l": (0, 2)}[family]
    candidates: list[tuple[str, tuple[int, int, int], int]] = []
    seen: set[tuple[tuple[int, int, int], int]] = set()
    for modulus in (2, 3, 4, 6):
        limit = modulus if modulus > 2 else 2
        ranges = [range(-limit, limit + 1) for _ in range(3)]
        for a in ranges[0]:
            for b in ranges[1]:
                for c in ranges[2]:
                    if a == 0 and b == 0 and c == 0:
                        continue
                    coeffs = [0, 0, 0]
                    for value, axis in zip((a, b, c), axes):
                        coeffs[axis] = value
                    for axis in range(3):
                        if axis not in axes:
                            coeffs[axis] = 0
                    normalized = tuple(v % modulus for v in coeffs)
                    first = next((v for v in normalized if v), 0)
                    if first and first > modulus // 2:
                        normalized = tuple((-v) % modulus for v in normalized)
                    if normalized == (0, 0, 0) or (normalized, modulus) in seen:
                        continue
                    seen.add((normalized, modulus))
                    text = _rule_text(normalized, modulus)
                    if text:
                        candidates.append((text, normalized, modulus))
    return candidates


def _rule_text(coeffs: tuple[int, int, int], modulus: int) -> str:
    """Текст правила по-русски: «h чётно», «2h+l кратно 4»."""
    names = ("h", "k", "l")
    parts: list[str] = []
    for value, name in zip(coeffs, names):
        if value == 0:
            continue
        sign = "-" if value < 0 else ("+" if parts else "")
        magnitude = abs(value)
        prefix = f"{magnitude}{name}" if magnitude > 1 else name
        parts.append(f"{sign}{prefix}")
    if not parts:
        return ""
    expression = " ".join(parts)
    if modulus == 2:
        return f"{expression} чётно"
    return f"{expression} кратно {modulus}"


def _rule_holds(coeffs: tuple[int, int, int], modulus: int,
                point: tuple[int, int, int]) -> bool:
    h, k, l = point
    value = coeffs[0] * h + coeffs[1] * k + coeffs[2] * l
    return value % modulus == 0


def _centering_ops(ops: Sequence[tuple[tuple[int, ...], tuple[int, ...]]]
                   ) -> tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]:
    """Только векторы центрировки (операции с тождественным поворотом)."""
    identity = (1, 0, 0, 0, 1, 0, 0, 0, 1)
    return tuple(op for op in ops if op[0] == identity)


def _fit_family(points: list[tuple[int, int, int]],
                allowed: list[tuple[int, int, int]],
                candidates: list[tuple[str, tuple[int, int, int], int]]
                ) -> list[tuple[str, tuple[int, int, int], int]]:
    """Подбирает правила, воспроизводящие набор разрешённых отражений.

    Сначала пробуются «классические» модули 2 и 3 (условия International
    Tables), затем 4 и 6 — для осей 4₁ и 6₁.
    """
    for moduli in ((2, 3), (2, 3, 4), (2, 3, 4, 6)):
        pool = [c for c in candidates if c[2] in moduli]
        current = list(points)
        chosen: list[tuple[str, tuple[int, int, int], int]] = []
        ok = True
        while len(current) > len(allowed):
            best = None
            for cand in pool:
                if cand in chosen:
                    continue
                kept = [p for p in current if _rule_holds(cand[1], cand[2], p)]
                if len(kept) >= len(current):
                    continue               # правило ничего не отсекает
                excess = len(kept) - len(allowed)
                key = (excess, _rule_complexity(cand))
                if best is None or key < best[0]:
                    best = (key, cand, kept)
            if best is None:
                ok = False
                break
            chosen.append(best[1])
            current = best[2]
        if ok and len(current) == len(allowed):
            return chosen
    return []


# --- DNF-описание условий (объединение альтернатив) -------------------------

#: НОК модулей 2 и 4: по нему различаются классы вычетов отражений.
_DNF_MODULUS = 12

#: Допустимые коэффициенты в правилах DNF-описания.
_DNF_COEFFS = (-2, -1, 0, 1, 2)

#: Оси, задействованные в семействе.
_FAMILY_AXES = {
    "hkl": (0, 1, 2), "00l": (2,), "0k0": (1,), "h00": (0,),
    "h0l": (0, 2), "0kl": (1, 2), "hk0": (0, 1), "hhl": (0, 2),
    "hh-l": (0, 2),
}


def _dnf_candidates(family: str) -> list[tuple[str, tuple[int, int, int], int]]:
    """Правила для DNF-описания: модули 2 и 4, коэффициенты семейства.

    Набор намеренно меньше полного: для International Tables достаточно
    условий вида «индекс чётен» и «2h + l кратно 4».
    """
    axes = _FAMILY_AXES[family]
    candidates: list[tuple[str, tuple[int, int, int], int]] = []
    seen: set[tuple[tuple[int, int, int], int]] = set()
    for modulus in (2, 4):
        for a in _DNF_COEFFS:
            for b in _DNF_COEFFS:
                for c in _DNF_COEFFS:
                    coeffs = [0, 0, 0]
                    for value, axis in zip((a, b, c), axes):
                        coeffs[axis] = value
                    if not any(coeffs):
                        continue
                    normalized = tuple(v % modulus for v in coeffs)
                    first = next((v for v in normalized if v), 0)
                    if first and first > modulus // 2:
                        normalized = tuple((-v) % modulus for v in normalized)
                    if normalized == (0, 0, 0):
                        continue
                    key = (normalized, modulus)
                    if key in seen:
                        continue
                    seen.add(key)
                    text = _rule_text(normalized, modulus)
                    if text:
                        candidates.append((text, normalized, modulus))
    return candidates


def _family_points_dnf(family: str, system: str = "cubic") -> list[tuple[int, int, int]]:
    """Опорные точки семейства, покрывающие все классы вычетов (модуль 12)."""
    rng = range(0, 13)
    points: list[tuple[int, int, int]] = []
    if family == "hkl":
        for h in rng:
            for k in rng:
                for l in rng:
                    if h or k or l:
                        points.append((h, k, l))
    elif family == "00l":
        points = [(0, 0, l) for l in rng if l]
    elif family == "0k0":
        points = [(0, k, 0) for k in rng if k]
    elif family == "h00":
        points = [(h, 0, 0) for h in rng if h]
    elif family == "h0l":
        points = [(h, 0, l) for h in rng for l in rng if h and l]
    elif family == "0kl":
        points = [(0, k, l) for k in rng for l in rng if k and l]
    elif family == "hk0":
        points = [(h, k, 0) for h in rng for k in rng if h and k]
    elif family == "hhl":
        if system in ("hexagonal", "trigonal"):
            points = [(h, h, l) for h in rng for l in rng if h and l]
            points += [(-h, h, l) for h in rng for l in rng if h and l]
        else:
            points = [(h, h, l) for h in rng for l in rng if h and l]
            points += [(h, -h, l) for h in rng for l in rng if h and l]
    return points


def _fit_family_dnf(
    points: list[tuple[int, int, int]],
    allowed: list[tuple[int, int, int]],
    candidates: list[tuple[str, tuple[int, int, int], int]],
) -> list[tuple[tuple[tuple[int, int, int], int], ...]] | None:
    """Подбор условий семейства в виде объединения альтернатив.

    Альтернатива — набор условий, которые должны выполняться одновременно;
    отражение разрешено, если выполнена хотя бы одна альтернатива. Так
    описываются условные погашения (d-скользящие), которые одним набором
    правил не выражаются.

    Работа идёт по классам вычетов (модуль 12): условия периодичны, поэтому
    достаточно одного представителя класса; выборка берётся двумя периодами,
    чтобы условия класса не оказались слишком слабыми.

    Возвращает список альтернатив либо None, если семейство так не
    описывается.
    """
    if not points or not allowed:
        return None
    allowed_set = set(allowed)

    # Классы вычетов и их статус (разрешён / запрещён / смешанный).
    classes: dict[tuple[int, int, int], list[tuple[int, int, int]]] = {}
    for point in points:
        key = (point[0] % _DNF_MODULUS, point[1] % _DNF_MODULUS,
               point[2] % _DNF_MODULUS)
        classes.setdefault(key, []).append(point)
    status: dict[tuple[int, int, int], int] = {}
    for key, members in classes.items():
        allowed_here = sum(1 for p in members if p in allowed_set)
        if allowed_here == len(members):
            status[key] = 1
        elif allowed_here == 0:
            status[key] = 0
        else:
            return None                   # класс неоднороден
    allowed_classes = [key for key, value in status.items() if value == 1]
    if not allowed_classes:
        return None
    representative = {key: members[0] for key, members in classes.items()}

    # Маски классов для каждого условия.
    class_keys = sorted(classes)
    class_index = {key: i for i, key in enumerate(class_keys)}
    count = len(class_keys)
    masks: list[tuple[tuple[str, tuple[int, int, int], int], int]] = []
    for cand in candidates:
        mask = 0
        for i, key in enumerate(class_keys):
            if _rule_holds(cand[1], cand[2], representative[key]):
                mask |= 1 << i
        masks.append((cand, mask))
    allowed_mask = 0
    for key in allowed_classes:
        allowed_mask |= 1 << class_index[key]
    full_mask = (1 << count) - 1
    disallowed_mask = full_mask & ~allowed_mask

    alternatives: list[tuple[tuple[tuple[int, int, int], int], ...]] = []
    covered = 0
    for key in allowed_classes:
        class_mask = 1 << class_index[key]
        chosen: list[tuple[tuple[str, tuple[int, int, int], int], int]] = []
        keep = full_mask
        for cand, mask in masks:
            if not (mask & class_mask):
                continue                  # условие не выполнено в классе
            chosen.append((cand, mask))
            keep &= mask
        if keep & disallowed_mask:
            return None                   # отделить от запрещённых нельзя
        index = 0
        while index < len(chosen):
            trial = chosen[:index] + chosen[index + 1:]
            probe = full_mask
            for _, mask in trial:
                probe &= mask
            if probe == keep:
                chosen = trial
                continue
            index += 1
        alternatives.append(tuple((cand[1], cand[2]) for cand, _ in chosen))
        covered |= keep
    if covered != allowed_mask:
        return None
    return alternatives


def _family_points_dnf(family: str, system: str = "cubic") -> list[tuple[int, int, int]]:
    """Опорные точки семейства двумя периодами (модуль 12)."""
    rng = range(0, 2 * _DNF_MODULUS)
    points: list[tuple[int, int, int]] = []
    if family == "hkl":
        for h in rng:
            for k in rng:
                for l in rng:
                    if h or k or l:
                        points.append((h, k, l))
    elif family == "00l":
        points = [(0, 0, l) for l in rng if l]
    elif family == "0k0":
        points = [(0, k, 0) for k in rng if k]
    elif family == "h00":
        points = [(h, 0, 0) for h in rng if h]
    elif family == "h0l":
        points = [(h, 0, l) for h in rng for l in rng if h and l]
    elif family == "0kl":
        points = [(0, k, l) for k in rng for l in rng if k and l]
    elif family == "hk0":
        points = [(h, k, 0) for h in rng for k in rng if h and k]
    elif family == "hhl":
        if system in ("hexagonal", "trigonal"):
            points = [(h, h, l) for h in rng for l in rng if h and l]
        else:
            points = [(h, h, l) for h in rng for l in rng if h and l]
            points += [(h, -h, l) for h in rng for l in rng if h and l]
    elif family == "hh-l":
        points = [(-h, h, l) for h in rng for l in rng if h and l]
    return points


@lru_cache(maxsize=256)
def _classic_conditions(
    number: int, setting: int = 0
) -> tuple[tuple[str, tuple[tuple[tuple[int, int, int], int], ...], ...], ...]:
    """Условия погашений по классическим зонам (путь подбора International Tables).

    Альтернатива — набор условий, которые выполняются одновременно.
    Отражение разрешено, если выполнена хотя бы одна альтернатива семейства.
    Так описываются и обычные условия (альтернатива одна), и условные
    погашения d-скользящих (альтернатив несколько).

    Правила подбираются по операциям группы: сначала проверяется обычная
    форма (пересечение условий), а если она не описывает семейство точно —
    форма объединения (DNF).
    """
    ops = operations(number, setting)
    centering = _centering_ops(ops)
    system = crystal_system_of(number)
    result: list[tuple[str, tuple[tuple[tuple[int, int, int], int], ...], ...]] = []
    for family in ("hkl", "00l", "0k0", "h00", "h0l", "0kl", "hk0", "hhl", "hh-l"):
        points = _family_points(family, system)
        if not points:
            continue
        allowed = [p for p in points if _allowed_with_ops(p, ops)]
        if len(allowed) == len(points):
            continue                       # для этого семейства условий нет
        if centering and len(centering) < len(ops):
            by_centering = [p for p in points if _allowed_with_ops(p, centering)]
            if len(by_centering) == len(allowed):
                continue
        candidates = _rule_candidates(family)
        necessary = [c for c in candidates
                     if all(_rule_holds(c[1], c[2], p) for p in allowed)]
        chosen = _fit_family(points, allowed, necessary) if necessary else []
        if chosen:
            if centering and len(centering) < len(ops):
                by_centering = [p for p in points if _allowed_with_ops(p, centering)]
                chosen = [c for c in chosen
                          if not all(_rule_holds(c[1], c[2], p) for p in by_centering)]
            if not chosen:
                continue
            result.append((family, (tuple((c[1], c[2]) for c in chosen),)))
            continue
        dnf_points = _family_points_dnf(family, system)
        dnf_allowed = [p for p in dnf_points if _allowed_with_ops(p, ops)]
        if not dnf_points or len(dnf_allowed) == len(dnf_points):
            continue
        alternatives = _fit_family_dnf(dnf_points, dnf_allowed,
                                       _dnf_candidates(family))
        if not alternatives:
            continue
        result.append((family, tuple(alternatives)))
    return tuple(result)


# --- стратумы отражений: вывод условий из операций ---------------------------

#: Единичный поворот — тождественная операция точечной группы.
_IDENTITY_ROT = (1, 0, 0, 0, 1, 0, 0, 0, 1)

#: Модуль классов вычетов: фазы операций — корни из единицы порядка 24,
#: поэтому набор разрешённых отражений периодичен по модулю 24.
_CLASS_MODULUS = 24

#: Модули правил расширенного описания.
_EXT_MODULI = (2, 3, 4, 6, 8)

#: Предел коэффициентов правил расширенного описания.
_EXT_COEFF_LIMIT = 4

#: Имена зон-осей в стиле International Tables.
_LINE_ZONE_NAMES = {
    (1, 0, 0): "h00",
    (0, 1, 0): "0k0",
    (0, 0, 1): "00l",
    (1, 1, 0): "hh0",
    (1, -1, 0): "hh-0",
    (1, 1, 1): "hhh",
}

#: Имена зон-плоскостей в стиле International Tables.
_PLANE_ZONE_NAMES = {
    (1, 0, 0): "0kl",
    (0, 1, 0): "h0l",
    (0, 0, 1): "hk0",
    (1, -1, 0): "hhl",
    (1, 1, 0): "hh-l",
}


@dataclass(frozen=True)
class _Zone:
    """Зона отражений — набор индексов, к которым относятся одни и те же условия.

    Зона названа в стиле International Tables: «00l», «hk0», «hhl» и т. д.
    Предикат applies говорит, относится ли отражение к зоне; поля axis
    и plane задают геометрию зоны (ось или плоскость группы).
    """

    name: str
    applies: Callable[[Sequence[int]], bool]
    axis: tuple[int, int, int] | None = None
    plane: tuple[int, int, int] | None = None


def _cross(a: Sequence[int], b: Sequence[int]) -> tuple[int, int, int]:
    """Векторное произведение целочисленных векторов."""
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def _primitive(vec: Sequence[int]) -> tuple[int, ...]:
    """Примитивный целочисленный вектор с каноническим знаком."""
    g = 0
    for value in vec:
        g = gcd(g, abs(value))
    if not g:
        return tuple(vec)
    out = tuple(value // g for value in vec)
    for value in out:
        if value:
            if value < 0:
                out = tuple(-v for v in out)
            break
    return out


def _nullspace(rows: Sequence[Sequence[int]]) -> tuple[tuple[int, ...], ...]:
    """Целочисленный базис ядра матрицы (строки — трёхкомпонентные)."""
    nonzero = [tuple(row) for row in rows if any(row)]
    if not nonzero:
        return ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    first = nonzero[0]
    for row in nonzero[1:]:
        cross = _cross(first, row)
        if any(cross):
            return (_primitive(cross),)
    index = next(i for i, value in enumerate(first) if value)
    basis = []
    for j in range(3):
        if j == index:
            continue
        unit = [0, 0, 0]
        unit[j] = 1
        basis.append(_primitive(_cross(first, tuple(unit))))
    return tuple(basis)


def _fixed_space(rot: Sequence[int]) -> tuple[tuple[int, ...], ...]:
    """Подпространство, оставляемое поворотом неподвижным (базис)."""
    rows = [tuple(rot[j * 3 + i] - (1 if i == j else 0) for j in range(3))
            for i in range(3)]
    return _nullspace(rows)


def _strata_from_ops(ops: Sequence[tuple[tuple[int, ...], tuple[int, ...]]]
                     ) -> tuple[dict[tuple[int, ...], list],
                                dict[tuple[int, ...], list]]:
    """Оси и плоскости, зафиксированные операциями группы.

    Для каждого поворота ищется неподвижное подпространство: одномерное —
    ось вращения (винтовая ось), двумерное — плоскость скользящего
    отражения. Именно эти подпространства различают отражения по условиям
    погашения: отражение, зафиксированное операцией с переносом, гасится
    иначе, чем общее отражение той же зоны.
    """
    lines: dict[tuple[int, ...], list] = {}
    planes: dict[tuple[int, ...], list] = {}
    seen: set[tuple[int, ...]] = set()
    for rot, _ in ops:
        if rot in seen:
            continue
        seen.add(rot)
        if rot == _IDENTITY_ROT:
            continue
        space = _fixed_space(rot)
        if len(space) == 1:
            lines.setdefault(_primitive(space[0]), []).append(rot)
        elif len(space) == 2:
            normal = _primitive(_cross(space[0], space[1]))
            planes.setdefault(normal, []).append(rot)
    return lines, planes


def _index_part(value: int, letter: str) -> str:
    """Запись одного индекса в имени зоны («h», «-k», «2l»)."""
    if value == 0:
        return "0"
    if value == 1:
        return letter
    if value == -1:
        return "-" + letter
    return ("-" if value < 0 else "") + str(abs(value)) + letter


def _zone_name_line(direction: tuple[int, ...]) -> str:
    """Имя зоны-оси в стиле International Tables."""
    name = _LINE_ZONE_NAMES.get(direction)
    if name:
        return name
    if all(direction):
        parts = [letter if value > 0 else "-" + letter
                 for value, letter in zip(direction, "hkl")]
        return "=".join(parts)
    return "[" + "".join(("-" if value < 0 else "") + str(abs(value))
                         for value in direction) + "]"


def _zone_name_plane(normal: tuple[int, ...]) -> str:
    """Имя зоны-плоскости в стиле International Tables."""
    name = _PLANE_ZONE_NAMES.get(normal)
    if name:
        return name
    terms = []
    for value, letter in zip(normal, "hkl"):
        if not value:
            continue
        magnitude = _index_part(abs(value), letter)
        if value > 0:
            terms.append(("+" if terms else "") + magnitude)
        else:
            terms.append("-" + magnitude)
    return "".join(terms)


def _is_parallel(h: int, k: int, l: int, direction: Sequence[int]) -> bool:
    """Параллелен ли отражение заданному направлению."""
    if not (h or k or l):
        return False
    d0, d1, d2 = direction
    return (h * d1 - k * d0 == 0 and
            h * d2 - l * d0 == 0 and
            k * d2 - l * d1 == 0)


def _in_plane(h: int, k: int, l: int, normal: Sequence[int]) -> bool:
    """Лежит ли отражение в плоскости с заданной нормалью."""
    return h * normal[0] + k * normal[1] + l * normal[2] == 0


def _on_lines(h: int, k: int, l: int,
              lines: Sequence[tuple[int, ...]]) -> bool:
    """Лежит ли отражение на одной из осей группы."""
    return any(_is_parallel(h, k, l, direction) for direction in lines)


def _in_planes(h: int, k: int, l: int,
               planes: Sequence[tuple[int, ...]]) -> bool:
    """Лежит ли отражение в одной из плоскостей группы."""
    return any(_in_plane(h, k, l, normal) for normal in planes)


def _derived_zones(ops: Sequence[tuple[tuple[int, ...], tuple[int, ...]]]
                   ) -> tuple[_Zone, ...]:
    """Стратумы отражений: оси, плоскости и общая зона.

    Стратумы не пересекаются: отражение относится ровно к одной зоне —
    к оси, если оно параллельно оси группы; к плоскости, если лежит в
    плоскости группы, но не на оси; иначе — к общей зоне.
    """
    lines, planes = _strata_from_ops(ops)
    line_dirs = sorted(lines)
    plane_dirs = sorted(planes)
    zones = []
    for direction in line_dirs:
        zones.append(_Zone(
            _zone_name_line(direction),
            (lambda d: lambda hkl: _is_parallel(hkl[0], hkl[1], hkl[2], d))(direction),
            axis=direction,
        ))
    for normal in plane_dirs:
        zones.append(_Zone(
            _zone_name_plane(normal),
            (lambda n, ls: lambda hkl: (_in_plane(hkl[0], hkl[1], hkl[2], n)
                                        and not _on_lines(hkl[0], hkl[1], hkl[2], ls)))(normal, line_dirs),
            plane=normal,
        ))
    zones.append(_Zone(
        "hkl",
        (lambda ps, ls: lambda hkl: (not _in_planes(hkl[0], hkl[1], hkl[2], ps)
                                     and not _on_lines(hkl[0], hkl[1], hkl[2], ls)))(plane_dirs, line_dirs),
    ))
    return tuple(zones)


def _group_period(ops: Sequence[tuple[tuple[int, ...], tuple[int, ...]]]) -> int:
    """Период условий по индексам: общий знаменатель переносов операций."""
    g = _CLASS_MODULUS
    for _, tr in ops:
        for value in tr:
            g = gcd(g, value)
    return _CLASS_MODULUS // (g or 1)


def _zone_sample(zone: _Zone, period: int) -> list[tuple[int, int, int]]:
    """Опорные точки зоны — по одному представителю каждого класса вычетов.

    Условия периодичны по модулю периода группы, поэтому достаточно одной
    точки на класс. Для плоскости класс — остаток индексов по модулю
    периода; представитель выбирается так, чтобы он не лежал на оси
    (оси описываются отдельно).
    """
    points: list[tuple[int, int, int]] = []
    if zone.axis is not None:
        d = zone.axis
        for step in range(1, period + 1):
            points.append((step * d[0], step * d[1], step * d[2]))
        return points
    if zone.plane is None:
        return points
    n = zone.plane
    for h in range(period):
        for k in range(period):
            for l in range(period):
                if (h * n[0] + k * n[1] + l * n[2]) % period:
                    continue
                point = _off_axis_point(zone, (h, k, l), period)
                if point is not None:
                    points.append(point)
    return points


def _off_axis_point(zone: _Zone, residue: tuple[int, int, int],
                    period: int) -> tuple[int, int, int] | None:
    """Точка плоскости с заданным остатком индексов, не лежащая на оси."""
    for shift in range(-2, 3):
        for t1 in range(-2, 3):
            for t2 in range(-2, 3):
                point = (residue[0] + shift * period,
                         residue[1] + t1 * period,
                         residue[2] + t2 * period)
                if zone.applies(point):
                    return point
    return None


def _normalize_rule(coeffs: tuple[int, int, int],
                     modulus: int) -> tuple[int, int, int]:
    """Канонический вид правила: коэффициенты по модулю, знак выбран явно."""
    normalized = tuple(value % modulus for value in coeffs)
    first = next((value for value in normalized if value), 0)
    if first and first > modulus // 2:
        normalized = tuple((-value) % modulus for value in normalized)
    return normalized


def _zone_rules(points: Sequence[tuple[int, int, int]]
                ) -> list[tuple[tuple[int, int, int], int, int]]:
    """Правила расширенного описания с масками классов зоны.

    Правило — конгруэнция a·h + b·k + c·l ≡ 0 (mod m); маска показывает,
    в каких классах вычетов правило выполнено.
    """
    seen: set[tuple[tuple[int, int, int], int]] = set()
    rules = []
    limit = _EXT_COEFF_LIMIT
    for a in range(-limit, limit + 1):
        for b in range(-limit, limit + 1):
            for c in range(-limit, limit + 1):
                if not (a or b or c):
                    continue
                for modulus in _EXT_MODULI:
                    coeffs = _normalize_rule((a, b, c), modulus)
                    if coeffs == (0, 0, 0) or (coeffs, modulus) in seen:
                        continue
                    seen.add((coeffs, modulus))
                    mask = 0
                    for index, point in enumerate(points):
                        value = (coeffs[0] * point[0] + coeffs[1] * point[1]
                                 + coeffs[2] * point[2])
                        if value % modulus == 0:
                            mask |= 1 << index
                    rules.append((coeffs, modulus, mask))
    rules.sort(key=lambda rule: _rule_complexity(("", rule[0], rule[1])))
    return rules


def _minimize_rules(rules: list[tuple[tuple[int, int, int], int, int]],
                     full_mask: int, allowed_mask: int
                     ) -> list[tuple[tuple[int, int, int], int, int]]:
    """Убирает правила, которые следуют из остальных.

    Сначала убираются самые сложные правила — так в наборе остаются
    простые формулировки International Tables («l кратно 4», а не
    «4h + 7k + 6l кратно 8»).
    """
    keep = list(rules)
    for item in sorted(rules,
                       key=lambda rule: _rule_complexity(("", rule[0], rule[1])),
                       reverse=True):
        trial = [rule for rule in keep if rule is not item]
        mask = full_mask
        for _, _, rule_mask in trial:
            mask &= rule_mask
        if mask == allowed_mask:
            keep = trial
    return keep


def _simplify_rules(rules: list[tuple[tuple[int, int, int], int, int]],
                    all_rules: Sequence[tuple[tuple[int, int, int], int, int]]
                    ) -> list[tuple[tuple[int, int, int], int, int]]:
    """Заменяет правила равноценными, но более простыми."""
    result = []
    for coeffs, modulus, mask in rules:
        best = (coeffs, modulus, mask)
        for other_coeffs, other_modulus, other_mask in all_rules:
            if other_mask != mask:
                continue
            if (_rule_complexity(("", other_coeffs, other_modulus))
                    < _rule_complexity(("", best[0], best[1]))):
                best = (other_coeffs, other_modulus, other_mask)
        result.append(best)
    return result


def _fit_zone_dnf(rules: Sequence[tuple[tuple[int, int, int], int, int]],
                  allowed_mask: int, full_mask: int
                  ) -> tuple[tuple[tuple[tuple[int, int, int], int], ...], ...]:
    """Подбор объединения альтернатив (когда одного набора правил мало)."""
    alternatives: list[tuple[tuple[tuple[int, int, int], int], ...]] = []
    for index in range(full_mask.bit_length()):
        if not (allowed_mask >> index) & 1:
            continue
        chosen = []
        for coeffs, modulus, mask in rules:
            if (mask >> index) & 1:
                chosen.append((coeffs, modulus, mask))
        position = 0
        while position < len(chosen):
            trial = chosen[:position] + chosen[position + 1:]
            probe = full_mask
            for _, _, rule_mask in trial:
                probe &= rule_mask
            if not probe & ~allowed_mask:
                chosen = trial
                continue
            position += 1
        keep = full_mask
        for _, _, rule_mask in chosen:
            keep &= rule_mask
        if keep & ~allowed_mask:
            return ()                       # разделить разрешённые нельзя
        alternatives.append(tuple((coeffs, modulus) for coeffs, modulus, _ in chosen))
    unique: list[tuple[tuple[tuple[int, int, int], int], ...]] = []
    for alternative in alternatives:
        if alternative not in unique:
            unique.append(alternative)
    result = []
    for alternative in unique:
        if not any(set(other) < set(alternative)
                   for other in unique if other != alternative):
            result.append(alternative)
    return tuple(result)


def _fit_zone(ops: Sequence[tuple[tuple[int, ...], tuple[int, ...]]],
              zone: _Zone, period: int, centering: str
              ) -> tuple[tuple[tuple[tuple[int, int, int], int], ...], ...]:
    """Подбирает условия зоны по операциям группы.

    Работа идёт по классам вычетов: условия периодичны, поэтому достаточно
    одного представителя класса. Сначала ищется пересечение правил, а если
    его не хватает — объединение альтернатив (как у d-скользящих).
    """
    points = _zone_sample(zone, period)
    if not points:
        return ()
    allowed_mask = 0
    for index, point in enumerate(points):
        if _allowed_with_ops(point, ops):
            allowed_mask |= 1 << index
    full_mask = (1 << len(points)) - 1
    if allowed_mask == full_mask:
        return ()                            # в зоне нет погашений
    rules = _zone_rules(points)
    needed = [rule for rule in rules if (rule[2] & allowed_mask) == allowed_mask]
    inter = full_mask
    for _, _, mask in needed:
        inter &= mask
    if inter != allowed_mask:
        return _fit_zone_dnf(rules, allowed_mask, full_mask)
    selected = _minimize_rules(needed, full_mask, allowed_mask)
    selected = _simplify_rules(selected, rules)
    # условия, следующие из центрировки, отдельно не выводим
    centering_mask = 0
    for index, point in enumerate(points):
        if _centering_allows(point, centering):
            centering_mask |= 1 << index
    selected = [rule for rule in selected
                if (rule[2] & centering_mask) != centering_mask]
    if not selected:
        return ()
    return (tuple((coeffs, modulus) for coeffs, modulus, _ in selected),)


def _derived_conditions(
    number: int, setting: int = 0
) -> tuple[tuple[tuple[str, tuple[tuple[tuple[tuple[int, int, int], int], ...], ...], ...], ...], tuple[_Zone, ...]]:
    """Условия погашений, выведенные из операций группы.

    Отражения разбиваются на стратумы (оси, плоскости, общая зона): внутри
    стратумы условия одинаковы, а сами стратумы задаются операциями
    группы — то есть условия выводятся из данных, а не задаются списком.
    """
    ops = operations(number, setting)
    item = settings_for(int(number))[int(setting)]
    period = _group_period(ops)
    zones = _derived_zones(ops)
    result = []
    for zone in zones:
        alternatives = _fit_zone(ops, zone, period, item.centering)
        if alternatives:
            result.append((zone.name, alternatives))
    return tuple(result), zones


# --- план условий: обычный подбор и вывод из операций ------------------------

#: Группы, для которых обычный путь подбора (классические зоны
#: International Tables) даёт неполные условия: часть погашений в них
#: относится к зонам, которые классическими зонами не описываются.
#: Для этих групп условия выводятся из операций напрямую — по стратумам
#: (осям, плоскостям и общей зоне); сами правила не задаются списком.
_EXTENDED_GROUPS = frozenset({
    109, 110, 122, 159, 163, 184, 186, 190, 192, 194,
    218, 219, 220, 222, 223, 226, 228,
})

#: Установки отдельных групп, для которых обычный путь подбора тоже неполон:
#: классические зоны International Tables не описывают их погашения.
#: Ключ — пара «номер группы, номер установки».
_EXTENDED_SETTINGS = frozenset({
    (90, 1),
})

def _allowed_by_plan(hkl: Sequence[int], number: int, setting: int, plan) -> bool:
    """Разрешает ли отражение набор условий плана (без операций группы).

    План — список троек «семейство, альтернативы, предикат зоны».
    """
    item = settings_for(int(number))[int(setting)]
    if not _centering_allows(hkl, item.centering):
        return False
    for _, alternatives, applies in plan:
        if not applies(hkl):
            continue
        allowed = False
        for alternative in alternatives:
            if all(_rule_holds(coeffs, modulus, hkl) for coeffs, modulus in alternative):
                allowed = True
                break
        if not allowed:
            return False
    return True


def _conditions_match(plan, number: int, setting: int = 0, limit: int = 3) -> bool:
    """Совпадают ли условия плана с критерием по операциям на кубе индексов."""
    ops = operations(number, setting)
    for h in range(-limit, limit + 1):
        for k in range(-limit, limit + 1):
            for l in range(-limit, limit + 1):
                if h == 0 and k == 0 and l == 0:
                    continue
                hkl = (h, k, l)
                if _allowed_with_ops(hkl, ops) != _allowed_by_plan(hkl, number, setting, plan):
                    return False
    return True


@lru_cache(maxsize=256)
def _conditions_plan(number: int, setting: int = 0) -> tuple:
    """План условий группы: семейства, альтернативы и предикаты зон.

    Для большинства групп работает обычный путь подбора (условия в стиле
    International Tables для классических зон). Для групп из списка
    _EXTENDED_GROUPS он неполон — условия выводятся из операций напрямую,
    по стратумам, которые операции задают: осям, плоскостям и общей зоне.
    Выведенные условия сверяются с критерием по операциям; если сверка не
    проходит, остаётся обычный путь.
    """
    classic = _classic_conditions(number, setting)
    system = crystal_system_of(int(number))
    plan = tuple((name, alternatives,
                  (lambda family: lambda hkl: _rule_applies(family, hkl, system))(name))
                 for name, alternatives in classic)
    if (int(number) not in _EXTENDED_GROUPS
            and (int(number), int(setting)) not in _EXTENDED_SETTINGS):
        return plan
    derived, zones = _derived_conditions(number, setting)
    lookup = {zone.name: zone for zone in zones}
    derived_plan = tuple((name, alternatives, lookup[name].applies)
                         for name, alternatives in derived)
    if _conditions_match(derived_plan, number, setting, limit=6):
        return derived_plan
    return plan


@lru_cache(maxsize=256)
def parsed_conditions(
    number: int, setting: int = 0
) -> tuple[tuple[str, tuple[tuple[tuple[int, int, int], int], ...], ...], ...]:
    """Условия погашений по семействам в виде «семейство → альтернативы».

    Альтернатива — набор условий, которые выполняются одновременно.
    Отражение разрешено, если выполнена хотя бы одна альтернатива семейства.
    Так описываются и обычные условия (альтернатива одна), и условные
    погашения d-скользящих (альтернатив несколько).

    Правила подбираются по операциям группы: сначала проверяется обычная
    форма (пересечение условий), а если она не описывает семейство точно —
    форма объединения (DNF). Если и такая форма неточна, условия выводятся
    из операций напрямую — по стратумам (осям, плоскостям и общей зоне),
    которые операции группы задают.
    """
    return tuple((name, alternatives)
                 for name, alternatives, _ in _conditions_plan(number, setting))


@lru_cache(maxsize=256)
def parsed_rules(number: int, setting: int = 0) -> tuple[tuple[str, tuple[int, int, int], int], ...]:
    """Условия систематических погашений по семействам (в стиле ITA).

    Плоский список «(семейство, коэффициенты, модуль)» — все условия всех
    альтернатив. Группировка по альтернативам доступна через
    :func:`parsed_conditions`.
    """
    flat: list[tuple[str, tuple[int, int, int], int]] = []
    for family, alternatives in parsed_conditions(number, setting):
        for alternative in alternatives:
            for coeffs, modulus in alternative:
                flat.append((family, coeffs, modulus))
    return tuple(flat)


@lru_cache(maxsize=256)
def condition_rules(number: int, setting: int = 0) -> tuple[tuple[str, ...], ...]:
    """Условия систематических погашений по семействам (в стиле ITA)."""
    texts: list[str] = []
    for family, alternatives in parsed_conditions(number, setting):
        if len(alternatives) == 1:
            texts.append(f"{family}: {_alternative_text(alternatives[0])}")
            continue
        parts = " или ".join(f"({_alternative_text(alt)})" for alt in alternatives)
        texts.append(f"{family}: {parts}")
    return tuple(texts)


def _alternative_text(
    alternative: tuple[tuple[tuple[int, int, int], int], ...]
) -> str:
    """Текст одной альтернативы условий."""
    parts = [_rule_text(coeffs, modulus) for coeffs, modulus in alternative]
    parts = [part for part in parts if part]
    return ", ".join(parts) if parts else "без ограничений"


def _centering_allows(hkl: Sequence[int], centering: str) -> bool:
    """Условие центрировки решётки (P, A, B, C, I, F, R)."""
    h, k, l = (int(v) for v in hkl)
    letter = (centering or "P").upper()
    if letter == "A":
        return (k + l) % 2 == 0
    if letter == "B":
        return (h + l) % 2 == 0
    if letter == "C":
        return (h + k) % 2 == 0
    if letter == "I":
        return (h + k + l) % 2 == 0
    if letter == "F":
        return h % 2 == k % 2 == l % 2
    if letter == "R":
        return ((2 * h + k + l) % 3 == 0) and ((h + 2 * k + 2 * l) % 3 == 0)
    return True


def allowed_by_rules(hkl: Sequence[int], number: int, setting: int = 0) -> bool:
    """Разрешает ли отражение набор выведенных правил (без операций группы)."""
    return _allowed_by_plan(hkl, number, setting, _conditions_plan(number, setting))


@lru_cache(maxsize=256)
def conditions_complete(number: int, setting: int = 0, limit: int = 3) -> bool:
    """Описывают ли выведенные правила набор погашений полностью.

    Проверяется на кубе индексов ``[-limit…limit]``: для каждого отражения
    результат по правилам должен совпадать со строгим критерием. Если нет —
    условия в стиле International Tables не выразить одним правилом (так бывает
    у групп с условными погашениями, например у d-скользящих), и в интерфейсе
    это надо сказать прямо.
    """
    ops = operations(number, setting)
    for h in range(-limit, limit + 1):
        for k in range(-limit, limit + 1):
            for l in range(-limit, limit + 1):
                if h == 0 and k == 0 and l == 0:
                    continue
                hkl = (h, k, l)
                if _allowed_with_ops(hkl, ops) != allowed_by_rules(hkl, number, setting):
                    return False
    return True


def reflection_conditions(number: int, setting: int = 0) -> list[str]:
    """Человекочитаемый список применённых погашений (для интерфейса)."""
    items = settings_for(number)
    item = items[int(setting)]
    rules = list(condition_rules(number, setting))
    if item.centering == "R":
        rules.insert(0, "центрировка R (в гексагональных осях: -h+k+l кратно 3)")
    else:
        rules.insert(0, f"центрировка {item.centering}")
    return rules
