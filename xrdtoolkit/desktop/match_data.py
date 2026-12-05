"""Данные для сопоставления в стиле Match!: профиль, линии фаз, кандидаты.

Загрузчик читает каталог результатов конвейера (``pre``, ``ref``, ``an``,
``ident``) и превращает его в структуру, удобную для рисования:

* измеренный профиль (2θ → интенсивность) и, если есть, расчётный сигнал;
* расчётные линии каждой найденной фазы (положение, интенсивность, d, hkl);
* кандидаты из базы эталонов — принятые и отклонённые, со score.

Ничего не вычисляется «на глаз»: все числа берутся из файлов конвейера,
поэтому вид в окне совпадает с отчётами и с командной строкой.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path

from ..utils import read_csv_rows

#: Палитра слоёв: каждой фазе — свой цвет (как цветные полосы в Match!).
LAYER_COLORS = [
    "#1f77b4", "#d62728", "#2ca02c", "#ff7f0e",
    "#9467bd", "#17becf", "#8c564b", "#e377c2",
]


def to_float(value, default=None):
    """Число из строки CSV; NaN и «пусто» дают ``default``."""
    if value is None:
        return default
    if isinstance(value, (int, float)):
        number = float(value)
    else:
        try:
            number = float(str(value).strip().replace(",", "."))
        except (TypeError, ValueError):
            return default
    if math.isnan(number) or math.isinf(number):
        return default
    return number


def to_int(value, default=0):
    """Целое из строки CSV (число совпавших линий, индексы hkl)."""
    number = to_float(value)
    return default if number is None else int(round(number))


@dataclass
class MatchLine:
    """Одна расчётная линия фазы."""

    two_theta: float
    intensity: float = 0.0
    d: float | None = None
    hkl: str = ""

    @property
    def hkl_label(self) -> str:
        """Индексы в виде (h k l) — так их показывает Match!."""
        return self.hkl


@dataclass
class MatchPhase:
    """Фаза: линии, доля, score и признак показа в виде."""

    phase_id: str
    name: str = ""
    color: str = LAYER_COLORS[0]
    lines: list[MatchLine] = field(default_factory=list)
    weight: float | None = None
    score: float | None = None
    rir: float | None = None
    quant_status: str = ""
    quant_reason: str = ""
    source: str = ""
    cell: dict = field(default_factory=dict)
    notes: str = ""
    visible: bool = True

    @property
    def max_intensity(self) -> float:
        """Сильнейшая линия фазы — по ней полоса нормируется."""
        values = [abs(line.intensity) for line in self.lines]
        return max(values) if values else 0.0


@dataclass
class MatchCandidate:
    """Кандидат из базы эталонов (принятый или отклонённый)."""

    phase_id: str
    name: str = ""
    score: float | None = None
    n_matched: int = 0
    accepted: bool = False
    rir: float | None = None
    cell: dict = field(default_factory=dict)
    source: str = ""


@dataclass
class MatchData:
    """Всё, что нужно для рисования сопоставления."""

    sample_id: str = ""
    wavelength: float = 1.5406
    x: list[float] = field(default_factory=list)
    y: list[float] = field(default_factory=list)
    raw: list[float] = field(default_factory=list)
    calculated: list[float] = field(default_factory=list)
    phases: list[MatchPhase] = field(default_factory=list)
    candidates: list[MatchCandidate] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    has_refinement: bool = False
    title: str = ""

    @property
    def x_min(self) -> float:
        return min(self.x) if self.x else 0.0

    @property
    def x_max(self) -> float:
        return max(self.x) if self.x else 1.0

    def visible_phases(self) -> list[MatchPhase]:
        return [phase for phase in self.phases if phase.visible]


# --- чтение файлов ----------------------------------------------------------

def _read_profile(path: Path) -> tuple[list[float], list[float], list[float]]:
    """Профиль: 2θ, интенсивность после фона, исходная интенсивность."""
    xs: list[float] = []
    corrected: list[float] = []
    raw: list[float] = []
    if not path.exists():
        return xs, corrected, raw
    for row in read_csv_rows(path):
        x = to_float(row.get("two_theta_deg"))
        if x is None:
            continue
        value = to_float(row.get("intensity_corrected"))
        if value is None:
            value = to_float(row.get("intensity_detection"))
        if value is None:
            value = to_float(row.get("intensity_raw"))
        if value is None:
            continue
        xs.append(x)
        corrected.append(value)
        raw.append(to_float(row.get("intensity_raw"), value))
    return xs, corrected, raw


def _read_calculated(path: Path) -> list[float]:
    """Расчётный сигнал уточнения (fit.csv) — накладка на измеренный профиль."""
    values: list[float] = []
    if not path.exists():
        return values
    for row in read_csv_rows(path):
        value = to_float(row.get("intensity_calculated"))
        values.append(0.0 if value is None else value)
    return values


def _read_wavelength(root: Path) -> float:
    """Длина волны из метаданных анализа (по умолчанию Cu Kα1)."""
    for name in ("an/analysis.json", "ident/analysis.json", "pre/preprocess.json"):
        path = root / name
        if not path.exists():
            continue
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):  # pragma: no cover - битый JSON
            continue
        value = to_float(payload.get("wavelength_A"))
        if value:
            return value
    return 1.5406


def _merge_refined_phases(root: Path, rows: list[dict]) -> list[dict]:
    """Дополняет состав фаз данными уточнения.

    Фаза, добавленная пользователем в модель образца, может не иметь строки
    в phases.csv — тогда она берётся из отчёта уточнения.
    """
    known = {str(row.get("phase_id") or "") for row in rows}
    path = root / "ref" / "refinement.json"
    if not path.exists():
        return rows
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):  # pragma: no cover - битый JSON
        return rows
    for phase in payload.get("phases") or []:
        phase_id = str(phase.get("phase_id") or "")
        if not phase_id or phase_id in known:
            continue
        cell = phase.get("cell") or {}
        rows.append({
            "phase_id": phase_id,
            "name": phase.get("name") or phase_id,
            "source": phase.get("source") or "",
            "w_percent": None,
            "score": None,
            "rir": None,
            "quant_status": "не рассчитано",
            "quant_reason": ("фаза включена в модель уточнения; количественный "
                             "анализ по ней не выполнен"),
            "a": cell.get("a"), "b": cell.get("b"), "c": cell.get("c"),
            "alpha": cell.get("alpha"), "beta": cell.get("beta"),
            "gamma": cell.get("gamma"),
            "volume_A3": phase.get("volume_A3"),
            "notes": "фаза включена в модель уточнения",
        })
        known.add(phase_id)
    return rows


def _read_phases(root: Path) -> list[dict]:
    """Строки phases.csv (итоговый анализ, иначе — поиск фаз)."""
    for name in ("an/phases.csv", "ident/phases.csv"):
        path = root / name
        if path.exists():
            return _merge_refined_phases(root, read_csv_rows(path))
    return _merge_refined_phases(root, [])


def _hkl_text(row: dict) -> str:
    """Индексы отражения строкой (111) — как в Match!."""
    parts = []
    for key in ("h", "k", "l"):
        value = to_int(row.get(key), 0)
        parts.append(str(value))
    if parts == ["0", "0", "0"]:
        return ""
    return "(" + "".join(parts) + ")"


def _read_reflections(root: Path) -> dict[str, list[MatchLine]]:
    """Расчётные линии по фазам: сначала уточнение (ref/reflections.csv)."""
    lines: dict[str, list[MatchLine]] = {}
    reflections = root / "ref" / "reflections.csv"
    if reflections.exists():
        for row in read_csv_rows(reflections):
            phase_id = (row.get("phase_id") or "").strip()
            two_theta = to_float(row.get("two_theta_calc_deg"))
            if not phase_id or two_theta is None:
                continue
            relative = to_float(row.get("group_relative_intensity"), 0.0) or 0.0
            integrated = to_float(row.get("intensity_integrated"), 0.0) or 0.0
            intensity = relative if relative > 0 else integrated
            lines.setdefault(phase_id, []).append(MatchLine(
                two_theta=two_theta,
                intensity=intensity,
                d=to_float(row.get("d_A")),
                hkl=_hkl_text(row),
            ))
        if lines:
            return lines

    # без уточнения линии берём из сопоставления наблюдённых и расчётных
    for name in ("an/matched_lines.csv", "ident/matched_lines.csv"):
        path = root / name
        if not path.exists():
            continue
        for row in read_csv_rows(path):
            phase_id = (row.get("phase_id") or "").strip()
            two_theta = to_float(row.get("ref_two_theta_deg"))
            if two_theta is None:
                two_theta = to_float(row.get("obs_two_theta_deg"))
            if not phase_id or two_theta is None:
                continue
            lines.setdefault(phase_id, []).append(MatchLine(
                two_theta=two_theta,
                intensity=to_float(row.get("ref_intensity"), 0.0) or 0.0,
                d=to_float(row.get("d_A")),
                hkl=_hkl_text(row),
            ))
        if lines:
            break
    return lines


def _read_candidates(root: Path) -> list[MatchCandidate]:
    """Кандидаты базы эталонов: принятые и отклонённые (alternatives)."""
    for name in ("an/candidates.json", "ident/candidates.json"):
        path = root / name
        if not path.exists():
            continue
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):  # pragma: no cover - битый JSON
            continue
        candidates: list[MatchCandidate] = []
        for item in payload.get("candidates") or []:
            candidates.append(MatchCandidate(
                phase_id=str(item.get("phase_id") or ""),
                name=str(item.get("name") or ""),
                score=to_float(item.get("score")),
                n_matched=len(item.get("matched_lines") or []),
                accepted=True,
                rir=to_float(item.get("rir")),
                cell=item.get("cell") or {},
                source=str(item.get("reference_source") or item.get("source") or ""),
            ))
        for item in payload.get("alternatives") or []:
            phase_id = str(item.get("phase_id") or "")
            if any(candidate.phase_id == phase_id for candidate in candidates):
                continue
            candidates.append(MatchCandidate(
                phase_id=phase_id,
                name=str(item.get("name") or ""),
                score=to_float(item.get("score")),
                n_matched=to_int(item.get("n_matched"), 0),
                accepted=False,
            ))
        return candidates
    return []


CELL_KEYS = ("a", "b", "c", "alpha", "beta", "gamma", "volume_A3")


def load_match_data(result_dir: str | Path) -> MatchData:
    """Собирает данные сопоставления по каталогу результатов образца.

    Пустой :class:`MatchData` (без профиля и фаз) возвращается, если
    результатов ещё нет: вызывающий код покажет это в окне, а не упадёт.
    """
    root = Path(result_dir)
    data = MatchData()
    if not root.exists():
        data.notes.append(f"Каталог результатов не найден: {root}")
        return data

    data.x, data.y, data.raw = _read_profile(root / "pre" / "profile.csv")
    data.calculated = _read_calculated(root / "ref" / "fit.csv")
    data.wavelength = _read_wavelength(root)
    data.has_refinement = (root / "ref" / "refinement.json").exists()

    lines_by_phase = _read_reflections(root)
    phase_rows = _read_phases(root)
    for index, row in enumerate(phase_rows):
        phase_id = (row.get("phase_id") or "").strip()
        if not phase_id:
            continue
        phase = MatchPhase(
            phase_id=phase_id,
            name=(row.get("name") or "").strip(),
            color=LAYER_COLORS[index % len(LAYER_COLORS)],
            lines=lines_by_phase.get(phase_id, []),
            weight=to_float(row.get("w_percent")),
            score=to_float(row.get("score")),
            rir=to_float(row.get("rir")),
            quant_status=(row.get("quant_status") or "").strip(),
            quant_reason=(row.get("quant_reason") or "").strip(),
            source=(row.get("source") or "").strip(),
            cell={key: to_float(row.get(key)) for key in CELL_KEYS
                  if to_float(row.get(key)) is not None},
            notes=(row.get("notes") or "").strip(),
        )
        data.phases.append(phase)

    # фазы без строк в phases.csv (например, найдены, но не приняты) —
    # показываем в списке, чтобы видеть полный набор кандидатов
    known = {phase.phase_id for phase in data.phases}
    for phase_id, phase_lines in lines_by_phase.items():
        if phase_id in known:
            continue
        data.phases.append(MatchPhase(
            phase_id=phase_id,
            color=LAYER_COLORS[len(data.phases) % len(LAYER_COLORS)],
            lines=phase_lines,
        ))

    data.candidates = _read_candidates(root)
    data.sample_id = _sample_id(root)
    data.title = data.sample_id or root.name
    if not data.x:
        data.notes.append("Профиль образца не найден (pre/profile.csv отсутствует).")
    if not data.phases:
        data.notes.append("Фазы не определены: сначала выполните поиск по базе эталонов.")
    return data


def _sample_id(root: Path) -> str:
    """Идентификатор образца из метаданных анализа."""
    for name in ("an/analysis.json", "ident/analysis.json"):
        path = root / name
        if not path.exists():
            continue
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):  # pragma: no cover - битый JSON
            continue
        sample_id = payload.get("sample_id")
        if sample_id:
            return str(sample_id)
    return ""
