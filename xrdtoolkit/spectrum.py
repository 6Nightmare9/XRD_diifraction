"""Спектр излучения: одночастотный режим и дублет (контракт §1).

Модуль хранит правила, общие для конвейера, нативного окна и ядра C++:

* набор компонент спектра — массив объектов wavelength_A, intensity_ratio,
  role, source;
* пресет дублета Cu Kα1/Kα2 (1,5406 Å и 1,5444 Å, отношение 0,5);
* нормированные веса компонент: площадь отражения одна суммарная, а
  распределяется между компонентами пропорционально нормированным
  отношениям интенсивностей;
* правило чтения старых конфигов: поле wavelength_A без
  wavelength.components читается как одночастотный спектр.

Запись в конфигурацию аддитивна: прежнее поле wavelength_A сохраняется
(значение — длина волны основной компоненты), рядом появляется
wavelength.components.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Iterable, Sequence

#: Пресет дублета Cu Kα1/Kα2 (Å) и отношение интегральных интенсивностей.
CU_KA1_A = 1.5406
CU_KA2_A = 1.5444
KA2_RATIO = 0.5

#: Режимы выбора излучения в окне.
MODE_SINGLE = "single"
MODE_DOUBLET = "doublet"
MODE_CUSTOM = "custom"

MODE_LABELS = {
    MODE_SINGLE: "одночастотное",
    MODE_DOUBLET: "дублет Cu Kα1/Kα2",
    MODE_CUSTOM: "свой набор",
}

#: Происхождение значения длины волны (контракт §1).
SOURCE_HEADER = "header"
SOURCE_PRESET = "preset"
SOURCE_USER = "user"

SOURCE_LABELS = {
    SOURCE_HEADER: "из заголовка файла",
    SOURCE_PRESET: "пресет",
    SOURCE_USER: "вручную",
}

#: Подсказка окна: признак «Monochromator: ON» не означает одну линию.
MONOCHROMATOR_HINT = (
    "Признак «Monochromator: ON» в заголовке .mdi — это отдельная метка, "
    "а не «одна линия»: дублет на детекторе всё равно остаётся."
)


@dataclass(frozen=True)
class SpectrumComponent:
    """Одна компонента спектра излучения."""

    wavelength_A: float
    intensity_ratio: float = 1.0
    role: str = "primary"
    source: str = SOURCE_USER

    def as_dict(self) -> dict[str, Any]:
        """Представление компоненты в формате контракта §1."""
        return {
            "wavelength_A": float(self.wavelength_A),
            "intensity_ratio": float(self.intensity_ratio),
            "role": str(self.role),
            "source": str(self.source),
        }


def single_component(
    wavelength_A: float,
    source: str = SOURCE_USER,
) -> list[SpectrumComponent]:
    """Одночастотный спектр: одна компонента с отношением 1,0."""
    return [SpectrumComponent(float(wavelength_A), 1.0, "primary", source)]


def doublet_components(
    wavelength1_A: float = CU_KA1_A,
    wavelength2_A: float = CU_KA2_A,
    ratio: float = KA2_RATIO,
    source: str = SOURCE_PRESET,
) -> list[SpectrumComponent]:
    """Пресет дублета: основная и вторичная линия с заданным отношением."""
    return [
        SpectrumComponent(float(wavelength1_A), 1.0, "primary", source),
        SpectrumComponent(float(wavelength2_A), float(ratio), "secondary", source),
    ]


def normalized_weights(
    components: Sequence[SpectrumComponent],
) -> list[float]:
    """Нормированные веса компонент (пропорциональны intensity_ratio).

    При нулевой сумме отношений веса равны — компоненты делят площадь поровну
    (так же поступает ядро C++).
    """
    if not components:
        return []
    ratios = [max(float(item.intensity_ratio), 0.0) for item in components]
    total = sum(ratios)
    if total <= 0.0:
        share = 1.0 / len(components)
        return [share] * len(components)
    return [value / total for value in ratios]


def primary_component(
    components: Sequence[SpectrumComponent],
) -> SpectrumComponent:
    """Основная компонента спектра.

    Приоритет у компоненты с ролью primary; среди них — с наибольшей
    нормированной долей. Если ролей нет, берётся самая сильная.
    """
    if not components:
        return SpectrumComponent(CU_KA1_A, 1.0, "primary", SOURCE_USER)
    weights = normalized_weights(components)
    marked = [i for i, item in enumerate(components) if item.role == "primary"]
    pool = marked or list(range(len(components)))
    best = max(pool, key=lambda i: (weights[i], -i))
    return components[best]


def components_from_config(cfg: dict | None) -> list[SpectrumComponent]:
    """Компоненты спектра из конфигурации.

    Старый конфиг (есть только wavelength_A) читается как одночастотный
    спектр; wavelength.components — новый аддитивный раздел.
    """
    cfg = cfg or {}
    block = cfg.get("wavelength")
    raw: Iterable[Any] = ()
    if isinstance(block, dict):
        candidate = block.get("components")
        if isinstance(candidate, list):
            raw = candidate
    components: list[SpectrumComponent] = []
    for item in raw:
        if not isinstance(item, dict):
            continue
        wavelength = item.get("wavelength_A")
        try:
            value = float(wavelength)
        except (TypeError, ValueError):
            continue
        if not math.isfinite(value) or value <= 0.0:
            continue
        try:
            ratio = float(item.get("intensity_ratio", 1.0))
        except (TypeError, ValueError):
            ratio = 1.0
        components.append(SpectrumComponent(
            value,
            max(ratio, 0.0),
            str(item.get("role") or "primary"),
            str(item.get("source") or SOURCE_USER),
        ))
    if components:
        return components
    try:
        wavelength = float(cfg.get("wavelength_A", CU_KA1_A))
    except (TypeError, ValueError):
        wavelength = CU_KA1_A
    if not math.isfinite(wavelength) or wavelength <= 0.0:
        wavelength = CU_KA1_A
    return single_component(wavelength, SOURCE_USER)


def apply_to_config(
    cfg: dict,
    components: Sequence[SpectrumComponent],
) -> dict:
    """Записывает спектр в конфигурацию (аддитивно).

    Сохраняется прежнее поле wavelength_A (длина волны основной компоненты)
    и добавляется wavelength.components по контракту §1.
    """
    items = list(components) or single_component(CU_KA1_A)
    main = primary_component(items)
    cfg["wavelength_A"] = float(main.wavelength_A)
    block = cfg.get("wavelength")
    if not isinstance(block, dict):
        block = {}
    block = dict(block)
    block["components"] = [item.as_dict() for item in items]
    cfg["wavelength"] = block
    return cfg


def components_for_mode(
    mode: str,
    wavelength_A: float,
    wavelength2_A: float | None = None,
    ratio: float | None = None,
    single_source: str = SOURCE_USER,
) -> list[SpectrumComponent]:
    """Компоненты спектра по режиму выбора в окне.

    single — одна линия (длина волны из файла или вручную);
    doublet — пресет Cu Kα1/Kα2 с редактируемыми длинами волн и
    отношением; custom — тот же набор, но введённый пользователем.
    """
    if mode == MODE_DOUBLET:
        return doublet_components(
            wavelength_A,
            wavelength2_A if wavelength2_A else CU_KA2_A,
            ratio if ratio is not None else KA2_RATIO,
            SOURCE_PRESET,
        )
    if mode == MODE_CUSTOM:
        return doublet_components(
            wavelength_A,
            wavelength2_A if wavelength2_A else CU_KA2_A,
            ratio if ratio is not None else KA2_RATIO,
            SOURCE_USER,
        )
    return single_component(wavelength_A, single_source)


def describe(components: Sequence[SpectrumComponent]) -> str:
    """Короткое описание спектра для интерфейса и отчёта."""
    if not components:
        return "излучение не задано"
    if len(components) == 1:
        item = components[0]
        label = SOURCE_LABELS.get(item.source, item.source)
        return f"одночастотное λ = {item.wavelength_A:.4f} Å ({label})"
    parts = []
    for item in components:
        parts.append(f"{item.wavelength_A:.4f} Å × {item.intensity_ratio:.3f}")
    return "дублет: " + " + ".join(parts)


def to_json(components: Sequence[SpectrumComponent]) -> list[dict[str, Any]]:
    """Список компонент в формате контракта §1."""
    return [item.as_dict() for item in components]
