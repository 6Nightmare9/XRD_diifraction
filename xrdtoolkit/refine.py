"""Полнопрофильное разложение: режимы Le Bail и Pawley.

Модель профиля:
    y_calc(2θ) = background(2θ) + Σ_фазы Σ_отражения I_k · P(2θ − 2θ_calc,k)

где P — нормированная на единичную площадь профильная функция, а I_k —
интегральная интенсивность (площадь) отражения. Режимы различаются способом
определения I_k:

* **Pawley** — площади отражений (или их групп при перекрытии) являются
  параметрами взвешенного МНК;
* **Le Bail** — площади итеративно перераспределяются между перекрывающимися
  отражениями (разделение наблюдаемой интенсивности пропорционально вкладу
  расчётных отражений), а параметры ячейки и профиля уточняются МНК.

Ссылки: IUCr, Acta Cryst. A55, 617–623 (1999) — рекомендации по R-факторам;
Acta Cryst. A56, 922–924 (2000) — информация в перекрывающихся отражениях.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Sequence

import numpy as np
from scipy.optimize import least_squares

from . import SCHEMA_VERSION, __version__
from . import spectrum as spectrum_module
from .background import compute_background
from .crystal import (
    CRYSTAL_CELL_PARAMS,
    cell_parameters,
    cell_volume,
    d_spacing,
    profile_function,
    two_theta_bragg,
    williamson_hall_fwhm,
)
from .utils import trapezoid

PROFILE_WINDOW_FWHM = 12.0   # во сколько FWHM считать «окном» отражения


# ---------------------------------------------------------------------------
# Описание фаз и параметров
# ---------------------------------------------------------------------------

@dataclass
class PhaseSpec:
    phase_id: str
    name: str
    crystal_system: str
    cell: dict
    refine_params: dict           # имя параметра -> {refine, min, max}
    hkl: list[tuple[int, int, int]]
    reference_intensities: list[float] | None = None
    centering: str | None = None
    extinction: str | None = None
    source: str = "user"
    profile: dict = field(default_factory=dict)


class EvaluationJournal:
    """Журнал вычислений невязки: по нему восстанавливается история итераций.

    ``scipy.optimize.least_squares`` не сообщает о ходе итераций, поэтому
    журнал накапливает все вычисления невязки. После каждой принятой
    итерации оптимизатор вычисляет якобиан — это N последовательных оценок
    невязки в точках, отличающихся от текущей точки ровно одной координатой
    (конечные разности). Такие блоки и отмечают принятые итерации.
    """

    def __init__(self, n_params: int) -> None:
        self.n_params = int(n_params)
        self.evaluations: list[tuple[np.ndarray, np.ndarray]] = []

    def record(self, x, residual) -> None:
        self.evaluations.append((
            np.asarray(x, dtype=float).copy(),
            np.asarray(residual, dtype=float).copy(),
        ))

    def is_jacobian_block(self, index: int, n: int | None = None) -> bool:
        """Проверяет, что следом за оценкой ``index`` идёт блок якобиана."""
        count = self.n_params if n is None else int(n)
        if count <= 0:
            return False
        if len(self.evaluations) < index + 1 + count:
            return False
        base = self.evaluations[index][0]
        touched: set[int] = set()
        for step in range(1, count + 1):
            point = self.evaluations[index + step][0]
            if point.shape != base.shape:
                return False
            diff = np.abs(point - base)
            nonzero = np.nonzero(diff > 0.0)[0]
            if len(nonzero) != 1:
                return False
            coordinate = int(nonzero[0])
            if coordinate in touched:
                return False
            scale = max(1.0, abs(float(base[coordinate])))
            if float(diff[coordinate]) > 1e-6 * scale:
                return False
            touched.add(coordinate)
        return len(touched) == count


@dataclass
class ParamSpec:
    name: str
    kind: str                     # zero_shift | cell | mixing | fwhm | size | strain
    value: float
    refine: bool
    lower: float
    upper: float
    phase_index: int | None = None
    key: str = ""


def _cell_refine_specs(phase: dict, cell: dict) -> dict:
    """Нормализует описание уточняемых параметров ячейки."""
    raw = phase.get("cell_refine", phase.get("refine_cell"))
    out: dict[str, dict] = {}
    if raw is None:
        return out
    if isinstance(raw, list):
        for name in raw:
            base = float(cell.get(name, 1.0))
            out[name] = {"refine": True, "min": base * 0.95, "max": base * 1.05}
        return out
    if isinstance(raw, dict):
        for name, spec in raw.items():
            if spec is True:
                base = float(cell.get(name, 1.0))
                out[name] = {"refine": True, "min": base * 0.95, "max": base * 1.05}
            elif isinstance(spec, dict):
                base = float(cell.get(name, 1.0))
                out[name] = {
                    "refine": bool(spec.get("refine", True)),
                    "min": float(spec.get("min", base * 0.95)),
                    "max": float(spec.get("max", base * 1.05)),
                }
        return out
    raise ValueError("cell_refine должен быть списком или объектом")


def build_phase_specs(phases: Sequence[dict], cfg: dict) -> list[PhaseSpec]:
    """Собирает спецификации фаз из JSON-модели и конфигурации уточнения."""
    specs: list[PhaseSpec] = []
    for raw in phases:
        cell = {k: float(v) for k, v in (raw.get("cell") or {}).items() if v is not None}
        if "a" not in cell:
            raise ValueError(
                f"фаза {raw.get('phase_id')!r}: в модели обязателен параметр ячейки 'a'"
            )
        hkl = [tuple(int(v) for v in h) for h in (raw.get("hkl") or [])]
        if not hkl:
            raise ValueError(
                f"фаза {raw.get('phase_id')!r}: пустой список hkl — уточнение невозможно"
            )
        ref_int = raw.get("reference_intensities")
        if ref_int is not None:
            ref_int = [float(v) for v in ref_int]
            if len(ref_int) != len(hkl):
                raise ValueError(
                    f"фаза {raw.get('phase_id')!r}: reference_intensities "
                    f"({len(ref_int)}) не совпадает с числом hkl ({len(hkl)})"
                )
        specs.append(PhaseSpec(
            phase_id=str(raw.get("phase_id") or raw.get("id") or "phase"),
            name=str(raw.get("name") or raw.get("phase_id") or "phase"),
            crystal_system=str(raw.get("crystal_system") or "cubic").lower(),
            cell=cell,
            refine_params=_cell_refine_specs(raw, cell),
            hkl=hkl,
            reference_intensities=ref_int,
            centering=raw.get("centering"),
            extinction=raw.get("extinction"),
            source=str(raw.get("source") or raw.get("reference") or "user"),
            profile=dict(raw.get("profile") or {}),
        ))
    if not specs:
        raise ValueError("модель не содержит ни одной фазы")
    return specs


def build_parameter_space(phases: Sequence[PhaseSpec], cfg: dict) -> tuple[list[ParamSpec], list[int]]:
    """Описывает вектор параметров уточнения и индексы свободных параметров."""
    rcfg = cfg.get("refine", {}) or {}
    specs: list[ParamSpec] = []

    zero = rcfg.get("zero_shift", {}) or {}
    specs.append(ParamSpec(
        name="zero_shift_deg", kind="zero_shift",
        value=float(zero.get("value", 0.0)),
        refine=bool(zero.get("refine", False)),
        lower=float(zero.get("min", -0.3)),
        upper=float(zero.get("max", 0.3)),
    ))

    profile_cfg = rcfg.get("profile", {}) or {}
    width_cfg = rcfg.get("width", {}) or {}
    for index, phase in enumerate(phases):
        # уточняются только параметры, значимые для кристаллической системы
        relevant = CRYSTAL_CELL_PARAMS.get(phase.crystal_system, ("a",))
        for name in relevant:
            if name not in phase.cell:
                continue
            value = float(phase.cell[name])
            spec = phase.refine_params.get(name)
            if spec is None:
                specs.append(ParamSpec(
                    name=f"{phase.phase_id}.cell.{name}", kind="cell", value=value,
                    refine=False, lower=value, upper=value, phase_index=index, key=name,
                ))
            else:
                specs.append(ParamSpec(
                    name=f"{phase.phase_id}.cell.{name}", kind="cell", value=value,
                    refine=bool(spec.get("refine", True)),
                    lower=float(spec.get("min", value * 0.95)),
                    upper=float(spec.get("max", value * 1.05)),
                    phase_index=index, key=name,
                ))
        mixing = float(phase.profile.get("mixing", profile_cfg.get("mixing", 0.5)))
        mixing_refine = bool(phase.profile.get("mixing_refine", profile_cfg.get("mixing_refine", False)))
        specs.append(ParamSpec(
            name=f"{phase.phase_id}.mixing", kind="mixing", value=mixing,
            refine=mixing_refine, lower=0.0, upper=1.0, phase_index=index,
        ))
        width = dict(width_cfg)
        width.update(phase.profile.get("width") or {})
        model = str(width.get("model", "constant_fwhm")).lower()
        if model == "constant_fwhm":
            specs.append(ParamSpec(
                name=f"{phase.phase_id}.fwhm_deg", kind="fwhm",
                value=float(width.get("fwhm_deg", 0.15)),
                refine=bool(width.get("refine", True)),
                lower=float(width.get("min", 0.02)),
                upper=float(width.get("max", 0.8)),
                phase_index=index,
            ))
        else:  # williamson_hall
            specs.append(ParamSpec(
                name=f"{phase.phase_id}.size_nm", kind="size",
                value=float(width.get("size_nm", 60.0)),
                refine=bool(width.get("size_refine", False)),
                lower=float(width.get("size_min", 2.0)),
                upper=float(width.get("size_max", 2000.0)),
                phase_index=index,
            ))
            specs.append(ParamSpec(
                name=f"{phase.phase_id}.strain", kind="strain",
                value=float(width.get("strain", 0.0)),
                refine=bool(width.get("strain_refine", False)),
                lower=float(width.get("strain_min", 0.0)),
                upper=float(width.get("strain_max", 0.01)),
                phase_index=index,
            ))
    free = [i for i, s in enumerate(specs) if s.refine and s.upper > s.lower]
    return specs, free


# ---------------------------------------------------------------------------
# Расчёт профиля
# ---------------------------------------------------------------------------

class Engine:
    """Расчёт модели и уточнение параметров."""

    def __init__(
        self,
        x: np.ndarray,
        y: np.ndarray,
        phases: Sequence[PhaseSpec],
        cfg: dict,
        sigma: np.ndarray | None = None,
        background: np.ndarray | None = None,
        background_offset: np.ndarray | None = None,
        weights_source: np.ndarray | None = None,
        noise_gain: float = 1.0,
    ) -> None:
        self.x = np.asarray(x, dtype=float)
        self.y = np.asarray(y, dtype=float)
        self.phases = list(phases)
        self.cfg = cfg
        self.rcfg = cfg.get("refine", {}) or {}
        self.sigma = None if sigma is None else np.asarray(sigma, dtype=float)
        self.background = (np.zeros_like(self.y) if background is None
                           else np.asarray(background, dtype=float))
        # фон, вычтенный на этапе xrd-preprocess: нужен, чтобы R-факторы
        # считались в шкале исходного сигнала (где действует статистика счёта)
        self.background_offset = (np.zeros_like(self.y) if background_offset is None
                                  else np.asarray(background_offset, dtype=float))
        # сигнал, по которому определяется статистика счёта: для входа
        # «smoothed» это несглаженный профиль с вычтенным фоном — пуассоновские
        # веса должны опираться на исходные счётчики, а не на сглаженный сигнал
        self.weights_source = (self.y if weights_source is None
                               else np.asarray(weights_source, dtype=float))
        # во сколько раз сглаживание подавило шум (≤ 1): дисперсия
        # сглаженного сигнала в g² раз меньше, поэтому веса делятся на g²
        self.noise_gain = float(noise_gain) if noise_gain else 1.0
        # --- спектр излучения (контракт §1) ---------------------------------
        # Компоненты спектра: одна — одночастотный режим, две — дублет.
        # Старый конфиг (только wavelength_A) читается как одночастотный.
        self.spectrum = spectrum_module.components_from_config(cfg)
        self.spectrum_weights = spectrum_module.normalized_weights(self.spectrum)
        self.wavelength = float(
            spectrum_module.primary_component(self.spectrum).wavelength_A)
        self.method = str(self.rcfg.get("method", "le_bail")).lower()
        if self.method not in {"le_bail", "pawley"}:
            raise ValueError(f"неизвестный метод уточнения '{self.method}'")
        self.profile_model = str((self.rcfg.get("profile", {}) or {}).get("model", "pseudo_voigt"))
        self.profile_fn = profile_function(self.profile_model)
        self.overlap_tol = float(self.rcfg.get("overlap_tolerance_deg", 0.15))
        self.inner_iterations = int(self.rcfg.get("le_bail_inner_iterations", 8))
        self.output_threshold = float(self.rcfg.get("output_threshold", 0.2))
        self.params, self.free_idx = build_parameter_space(self.phases, cfg)
        self.bg_mode = str((self.rcfg.get("background", {}) or {}).get("mode", "subtracted")).lower()
        self.bg_design = None
        if self.bg_mode == "residual":
            degree = int((self.rcfg.get("background", {}) or {}).get("residual_degree", 1))
            self.bg_design = _legendre_design(self.x, degree)
            bound = float(max(np.max(np.abs(self.y)), 1.0))
            for i in range(self.bg_design.shape[1]):
                self.params.append(ParamSpec(
                    name=f"background.c{i}", kind="background", value=0.0,
                    refine=True, lower=-bound, upper=bound,
                ))
            self.free_idx = [i for i, s in enumerate(self.params)
                             if s.refine and s.upper > s.lower]
        # дисперсия сигнала для схемы «счётчики» (заполняется в _make_weights)
        self.counts_variance: np.ndarray | None = None
        self.weights, self.weights_scheme = self._make_weights()
        self.last_state: dict = {}
        # журнал вычислений невязки → история итераций уточнения
        self._journal: EvaluationJournal | None = None
        # история итераций уточнения (пишется в iterations.csv)
        self.iterations: list[dict] = []

    # -- веса ---------------------------------------------------------------
    def _make_weights(self) -> tuple[np.ndarray, str]:
        """Веса невязок.

        Порядок выбора:

        1. столбец σ в данных — веса Пуассона 1/σ²;
        2. данные помечены как счётчики (`refine.counts`) — веса 1/λ, где λ —
           исходное число счётчиков (восстановленное как «профиль с вычтенным
           фоном» + «фон, вычтенный в xrd-preprocess»); для сглаженного входа
           веса дополнительно делятся на g², потому что сглаживание уменьшает
           дисперсию в g² раз;
        3. иначе — равные веса, статистические величины недоступны.
        """
        if self.sigma is not None and np.all(np.isfinite(self.sigma)) and np.all(self.sigma > 0):
            return 1.0 / self.sigma ** 2, "poisson_from_sigma"
        if bool(self.rcfg.get("counts", False)):
            counts = self.weights_source + self.background_offset
            # дисперсия наблюдаемого сигнала: у сглаженного входа она в g² раз
            # меньше дисперсии исходных счётчиков
            variance = np.maximum(counts, 1.0) * (self.noise_gain ** 2)
            self.counts_variance = variance
            return 1.0 / variance, "poisson_from_counts"
        return np.ones_like(self.y), "unit"

    # -- параметры ----------------------------------------------------------
    def unpack(self, x_free: np.ndarray) -> np.ndarray:
        """Собирает полный вектор параметров из вектора свободных."""
        full = np.array([p.value for p in self.params], dtype=float)
        if len(self.free_idx):
            full[self.free_idx] = x_free
        return full
    def _phase_params(self, full: np.ndarray, phase_index: int) -> dict:
        cell = {}
        mixing = 0.5
        fwhm = None
        size = None
        strain = None
        for i, spec in enumerate(self.params):
            if spec.phase_index != phase_index:
                continue
            if spec.kind == "cell":
                cell[spec.key] = float(full[i])
            elif spec.kind == "mixing":
                mixing = float(full[i])
            elif spec.kind == "fwhm":
                fwhm = float(full[i])
            elif spec.kind == "size":
                size = float(full[i])
            elif spec.kind == "strain":
                strain = float(full[i])
        return {"cell": cell, "mixing": mixing, "fwhm": fwhm, "size": size, "strain": strain}

    def _zero_shift_value(self, full: np.ndarray) -> float:
        for i, spec in enumerate(self.params):
            if spec.kind == "zero_shift":
                return float(full[i])
        return 0.0

    # -- геометрия ----------------------------------------------------------
    def compute_reflections(self, full: np.ndarray) -> list[dict]:
        """Положения, ширины и профили отражений при текущих параметрах.

        Все компоненты спектра одного hkl считаются из общего d_hkl:
        площадь отражения ОДНА суммарная, а распределяется между
        компонентами пропорционально НОРМИРОВАННЫМ intensity_ratio
        (контракт §1). Общий сдвиг нуля и общая модель ширины — на все
        компоненты отражения.
        """
        zero_shift = self._zero_shift_value(full)
        reflections: list[dict] = []
        for phase_index, phase in enumerate(self.phases):
            pp = self._phase_params(full, phase_index)
            cell = dict(phase.cell)
            cell.update(pp["cell"])
            for hkl in phase.hkl:
                d = d_spacing(phase.crystal_system, cell, hkl)
                components: list[dict] = []
                for comp, weight in zip(self.spectrum, self.spectrum_weights):
                    tt = two_theta_bragg(d, comp.wavelength_A)
                    if tt is None:
                        continue
                    tt += zero_shift
                    fwhm = self._width_for(phase, pp, tt, comp.wavelength_A)
                    if fwhm is None or not np.isfinite(fwhm) or fwhm <= 0:
                        continue
                    lo, hi = self._window(tt, fwhm)
                    if lo >= hi:
                        continue
                    xw = self.x[lo:hi]
                    profile = self.profile_fn(xw, tt, fwhm, pp["mixing"])
                    components.append({
                        "wavelength_A": float(comp.wavelength_A),
                        "intensity_ratio": float(comp.intensity_ratio),
                        "weight": float(weight),
                        "role": str(comp.role),
                        "two_theta_deg": float(tt),
                        "fwhm_deg": float(fwhm),
                        "lo": lo,
                        "hi": hi,
                        "profile": profile,
                    })
                if not components:
                    continue
                components.sort(key=lambda item: item["two_theta_deg"])
                # единое окно отражения и объединённый профиль: сумма
                # нормированных профилей компонент с нормированными весами
                lo = min(item["lo"] for item in components)
                hi = max(item["hi"] for item in components)
                combined = np.zeros(hi - lo, dtype=float)
                for item in components:
                    sl = slice(item["lo"] - lo, item["hi"] - lo)
                    combined[sl] += item["weight"] * item["profile"]
                main = max(components,
                           key=lambda item: (item["weight"], -item["two_theta_deg"]))
                reflections.append({
                    "phase_index": phase_index,
                    "phase_id": phase.phase_id,
                    "hkl": list(hkl),
                    "d_A": d,
                    "two_theta_calc_deg": main["two_theta_deg"],
                    "two_theta_calc_no_shift_deg": main["two_theta_deg"] - zero_shift,
                    "fwhm_deg": main["fwhm_deg"],
                    "mixing": pp["mixing"],
                    "lo": lo,
                    "hi": hi,
                    "profile": combined,
                    "components": components,
                    "multiplicity": _multiplicity(hkl, phase.crystal_system),
                })
        # порядок — по самой низкой линии спектра отражения (как в ядре C++)
        reflections.sort(key=lambda r: r["components"][0]["two_theta_deg"])
        self._assign_overlap_groups(reflections)
        return reflections

    def _width_for(self, phase: PhaseSpec, pp: dict, two_theta: float,
                   wavelength: float | None = None) -> float | None:
        width_cfg = dict(self.rcfg.get("width", {}) or {})
        width_cfg.update(phase.profile.get("width") or {})
        model = str(width_cfg.get("model", "constant_fwhm")).lower()
        if model == "constant_fwhm":
            # ширина одна на отражение: все компоненты спектра имеют её
            return pp["fwhm"]
        if model == "williamson_hall":
            size = pp["size"] if pp["size"] is not None else float(width_cfg.get("size_nm", 60.0))
            strain = pp["strain"] if pp["strain"] is not None else float(width_cfg.get("strain", 0.0))
            inst = width_cfg.get("instrument", {}) or {}
            return float(williamson_hall_fwhm(
                two_theta, size, strain,
                wavelength if wavelength else self.wavelength,
                K=float(width_cfg.get("K", 0.9)),
                instrument_fwhm_deg=float(inst.get("fwhm_deg", 0.0)),
                instrument_model=str(inst.get("model", "none")),
                instrument_params=inst,
            ))
        raise ValueError(f"неизвестная модель ширины '{model}'")

    def _window(self, center: float, fwhm: float) -> tuple[int, int]:
        half = PROFILE_WINDOW_FWHM * fwhm
        lo = int(np.searchsorted(self.x, center - half, side="left"))
        hi = int(np.searchsorted(self.x, center + half, side="right"))
        return max(0, lo), min(self.x.size, hi)

    def _assign_overlap_groups(self, reflections: list[dict]) -> None:
        """Группирует практически совпадающие отражения (в т.ч. разных фаз).

        Группировка идёт по всем линиям спектра — так же, как в ядре C++:
        каждая компонента дублета отдельная линия со своим 2θ. Если
        компоненты одного отражения разнесены шире допуска, отражение
        попадает в несколько групп.
        """
        lines: list[tuple[float, dict]] = []
        for refl in reflections:
            for comp in refl["components"]:
                lines.append((float(comp["two_theta_deg"]), refl))
        lines.sort(key=lambda item: item[0])
        groups: list[dict] = []
        for two_theta, refl in lines:
            placed = False
            for group in groups:
                if abs(two_theta - group["two_theta_first"]) <= self.overlap_tol:
                    # отражение входит в группу один раз (сравнение по
                    # идентичности: в словаре лежат массивы numpy)
                    if not any(item is refl for item in group["members"]):
                        group["members"].append(refl)
                    group["lines"].append(refl)
                    placed = True
                    break
            if not placed:
                groups.append({
                    "id": f"g{len(groups) + 1}",
                    "two_theta_first": two_theta,
                    "members": [refl],
                    "lines": [refl],
                })
        for group in groups:
            for refl in group["members"]:
                refl["overlap_group"] = group["id"]
                refl["overlap_size"] = len(group["lines"])
        self.groups = groups

    # -- модели -------------------------------------------------------------
    def _background_model(self, full: np.ndarray) -> np.ndarray:
        """Фон в расчётном профиле: остаточный полином или фиксированный."""
        if self.bg_mode != "residual" or self.bg_design is None:
            return self.background
        coeffs = np.zeros(self.bg_design.shape[1])
        for i, spec in enumerate(self.params):
            if spec.kind == "background":
                coeffs[i - (len(self.params) - self.bg_design.shape[1])] = full[i]
        return self.bg_design @ coeffs

    def _model_from_intensities(self, reflections, intensities, background=None) -> np.ndarray:
        if background is None:
            background = self.background
        model = np.array(background, dtype=float, copy=True)
        for refl, value in zip(reflections, intensities):
            if value == 0:
                continue
            model[refl["lo"]:refl["hi"]] += value * refl["profile"]
        return model

    def _group_profiles(self, reflections) -> list[np.ndarray]:
        """Профили групп перекрытия (сумма профилей членов группы)."""
        out = []
        for group in getattr(self, "groups", []):
            members = group["members"]
            lo = min(m["lo"] for m in members)
            hi = max(m["hi"] for m in members)
            arr = np.zeros(hi - lo)
            for m in members:
                arr[m["lo"] - lo:m["hi"] - lo] += m["profile"]
            out.append(arr)
        return out

    def _le_bail_intensities(self, reflections, intensities, model, background=None) -> tuple[np.ndarray, np.ndarray]:
        """Итеративное перераспределение наблюдаемой интенсивности (алгоритм Le Bail).

        В числителе — наблюдаемое за вычетом фона; в знаменателе — только
        расчётный вклад отражений (фон в модель входит один раз, иначе он был
        бы учтён дважды и площади систематически занижались).
        """
        if background is None:
            background = self.background
        y_obs = np.clip(self.y - background, 0.0, None)
        w = self.weights
        for _ in range(max(1, self.inner_iterations)):
            updated = np.array(intensities, dtype=float)
            calc_crystal = model - background
            for i, refl in enumerate(reflections):
                if intensities[i] <= 0:
                    continue
                sl = slice(refl["lo"], refl["hi"])
                p = refl["profile"]
                num = float(np.sum(w[sl] * y_obs[sl] * p))
                den = float(np.sum(w[sl] * calc_crystal[sl] * p))
                if den > 0 and num > 0:
                    updated[i] = intensities[i] * num / den
            intensities = updated
            model = self._model_from_intensities(reflections, intensities, background)
        return intensities, model

    def _initial_intensities(self, reflections) -> np.ndarray:
        """Начальные площади: из эталонных интенсивностей (если есть) или 1.0."""
        values = np.ones(len(reflections), dtype=float)
        for phase_index, phase in enumerate(self.phases):
            if not phase.reference_intensities:
                continue
            for refl in reflections:
                if refl["phase_index"] != phase_index:
                    continue
                try:
                    pos = phase.hkl.index(tuple(refl["hkl"]))
                except ValueError:
                    continue
                values[reflections.index(refl)] = max(phase.reference_intensities[pos], 1e-3)
        return values

    # -- уточнение ----------------------------------------------------------
    def run(self) -> dict:
        full0 = np.array([p.value for p in self.params], dtype=float)
        warnings: list[str] = []
        n_obs = int(self.x.size)

        reflections0 = self.compute_reflections(full0)
        if not reflections0:
            raise ValueError(
                "ни одно отражение не попадает в измеряемый диапазон 2θ — "
                "проверьте длину волны и параметры ячейки"
            )

        if self.method == "le_bail":
            x0 = full0[self.free_idx]
            intensities_state = self._initial_intensities(reflections0)
            state = {"intensities": intensities_state, "reflections": reflections0}

            def model_for(x_free):
                full = self.unpack(x_free)
                reflections = self.compute_reflections(full)
                if len(reflections) != len(state["intensities"]):
                    state["intensities"] = self._initial_intensities(reflections)
                background = self._background_model(full)
                model = self._model_from_intensities(
                    reflections, state["intensities"], background)
                intensities, model = self._le_bail_intensities(
                    reflections, state["intensities"], model, background)
                state["intensities"] = intensities
                state["reflections"] = reflections
                return full, reflections, model

            def residual(x_free):
                full, reflections, model = model_for(x_free)
                values = np.sqrt(self.weights) * (self.y - model)
                if self._journal is not None:
                    self._journal.record(x_free, values)
                return values

            self._journal = EvaluationJournal(int(x0.size))
            result = self._optimise(x0, residual) if len(self.free_idx) else None
            if result is None:
                # свободных параметров нет: только разделение интенсивности
                full = full0
                reflections = reflections0
                background = self._background_model(full)
                model = self._model_from_intensities(
                    reflections, state["intensities"], background)
                intensities, model = self._le_bail_intensities(
                    reflections, state["intensities"], model, background)
                state["intensities"] = intensities
                class _Fixed:  # минимальная замена результата оптимизации
                    success = True
                    message = "свободные параметры не уточнялись"
                    nfev = 0
                    x = np.zeros(0)
                result = _Fixed()
            else:
                full, reflections, model = model_for(result.x)
            intensities = state["intensities"]
            # финальная сходимость разбиения
            intensities, model = self._le_bail_intensities(
                reflections, intensities, model, self._background_model(full))
            intensity_parameters = 0
        else:  # pawley
            groups = getattr(self, "groups", [])
            n_groups = len(groups)
            # структура групп фиксируется по начальным параметрам: состав
            # отражений не меняется, меняются только их положения и профили
            group_keys = [
                [(m["phase_id"], tuple(m["hkl"])) for m in group["members"]]
                for group in groups
            ]
            # начальные площади групп: нормировка по максимуму расчётного профиля
            unit_model = np.zeros_like(self.y)
            for group in groups:
                lo = min(m["lo"] for m in group["members"])
                hi = max(m["hi"] for m in group["members"])
                arr = np.zeros(hi - lo)
                for m in group["members"]:
                    arr[m["lo"] - lo:m["hi"] - lo] += m["profile"]
                arr /= max(len(group["members"]), 1)
                unit_model[lo:hi] += arr
            observed_peak = float(np.max(self.y - self.background))
            unit_peak = float(np.max(unit_model)) if unit_model.size else 0.0
            scale0 = (observed_peak / unit_peak) if unit_peak > 0 else 1.0
            x_init_groups = np.full(n_groups, max(scale0, 1e-6))

            def unpack_full(x_free):
                full = self.unpack(x_free[:len(self.free_idx)])
                return full

            def group_model(full, intensities):
                """Расчётный профиль групп перекрытия (фиксированный состав групп)."""
                reflections = self.compute_reflections(full)
                by_key = {(r["phase_id"], tuple(r["hkl"])): r for r in reflections}
                model = self._background_model(full).copy()
                for gi, keys in enumerate(group_keys):
                    members = [by_key[k] for k in keys if k in by_key]
                    if not members:
                        continue
                    lo = min(m["lo"] for m in members)
                    hi = max(m["hi"] for m in members)
                    arr = np.zeros(hi - lo)
                    for m in members:
                        arr[m["lo"] - lo:m["hi"] - lo] += m["profile"]
                    # параметр группы — суммарная интегральная интенсивность,
                    # поэтому профили членов усредняются
                    arr /= max(len(members), 1)
                    model[lo:hi] += intensities[gi] * arr
                return reflections, model

            def residual(x_free):
                full = unpack_full(x_free)
                intensities = x_free[len(self.free_idx):]
                _, model = group_model(full, intensities)
                values = np.sqrt(self.weights) * (self.y - model)
                if self._journal is not None:
                    self._journal.record(x_free, values)
                return values

            x0 = np.concatenate([full0[self.free_idx], x_init_groups])
            self._journal = EvaluationJournal(int(x0.size))
            lower = np.concatenate([
                np.array([self.params[i].lower for i in self.free_idx]),
                np.zeros(n_groups),
            ])
            upper = np.concatenate([
                np.array([self.params[i].upper for i in self.free_idx]),
                np.full(n_groups, np.inf),
            ])
            result = self._optimise(x0, residual, lower=lower, upper=upper)
            full = self.unpack(result.x[:len(self.free_idx)])
            intensities = result.x[len(self.free_idx):]
            reflections, model = group_model(full, intensities)
            self._assign_overlap_groups(reflections)
            intensity_parameters = n_groups

        # --- R-факторы -----------------------------------------------------
        r_factors = self._r_factors(model, intensity_parameters)
        parameters_out = self._parameters_report(full)
        at_bounds = self._at_bounds(full)
        self.iterations = self._journal_entries()
        self._finalise_history(model)
        objective_final = float(np.sum(self.weights * (self.y - model) ** 2))
        # фон, реально присутствующий в расчётном профиле (для отчёта fit.csv)
        background_final = np.asarray(self._background_model(full), dtype=float)

        groups_report = []
        for gi, g in enumerate(getattr(self, "groups", [])):
            if self.method == "pawley":
                total = float(intensities[gi]) if gi < len(intensities) else None
            else:
                member_ids = {id(m) for m in g["members"]}
                total = float(sum(
                    value for refl, value in zip(reflections, intensities)
                    if id(refl) in member_ids
                ))
            groups_report.append({
                "id": g["id"],
                "two_theta_first_deg": g["two_theta_first"],
                "n_members": len(g["members"]),
                "intensity_total": total,
                "members": [
                    {"phase_id": m["phase_id"], "hkl": m["hkl"],
                     "two_theta_calc_deg": m["two_theta_calc_deg"]}
                    for m in g["members"]
                ],
            })

        return {
            "method": self.method,
            "spectrum": spectrum_module.to_json(self.spectrum),
            "converged": bool(result.success),
            "status": "converged" if result.success else "max_iterations",
            "message": str(result.message),
            "stop_reason": self._stop_reason(result),
            "n_iterations": len(self.iterations),
            "n_function_evaluations": int(getattr(result, "nfev", 0)),
            "objective_chi2": objective_final,
            "iterations": list(self.iterations),
            "reflections": reflections,
            "intensities": np.asarray(intensities, dtype=float),
            "model": model,
            "background_model": background_final,
            "parameters": parameters_out,
            "parameters_at_bounds": at_bounds,
            "r_factors": r_factors,
            "n_observations": n_obs,
            "n_independent_parameters": len(self.free_idx) + intensity_parameters,
            "weights_scheme": self.weights_scheme,
            "zero_shift_deg": self._zero_shift_value(full),
            "warnings": warnings,
            "groups": groups_report,
        }

    def _optimise(self, x0, residual, lower=None, upper=None):
        max_iter = int(self.rcfg.get("max_iterations", 200))
        tol = float(self.rcfg.get("tolerance", 1e-8))
        kwargs = dict(method="trf", max_nfev=max_iter, xtol=tol, ftol=tol, gtol=tol)
        if lower is not None:
            kwargs["bounds"] = (lower, upper)
        else:
            kwargs["bounds"] = (-np.inf, np.inf)
        try:
            return least_squares(residual, x0, **kwargs)
        except Exception as exc:  # pragma: no cover
            raise RuntimeError(f"уточнение не выполнено: {exc}") from exc

    def _free_parameters_text(self, x_free) -> str:
        """Компактная строка со значениями уточняемых параметров."""
        x = np.asarray(x_free, dtype=float)
        parts = []
        for pos, idx in enumerate(self.free_idx):
            if pos >= x.size:
                break
            parts.append(f"{self.params[idx].name}={x[pos]:.6g}")
        return "; ".join(parts)

    def _journal_entries(self) -> list[dict]:
        """Восстанавливает историю итераций по журналу вычислений невязок.

        ``scipy.optimize.least_squares`` не сообщает о ходе итераций, поэтому
        журнал собирается по структуре вычислений: после каждой принятой
        итерации оптимизатор вычисляет якобиан — это N последовательных
        оценок невязки в точках, отличающихся от текущей точки ровно одной
        координатой (конечные разности). Такие блоки и отмечают принятые
        итерации; прочие вычисления — отклонённые шаги доверительной
        области — в историю не попадают.
        """
        if self._journal is None:
            return []
        evaluations = self._journal.evaluations
        n = self._journal.n_params
        denom_wp = float(np.sum(self.weights * (self.y + self.background_offset) ** 2))
        entries: list[dict] = []
        previous_objective = None
        index = 0
        total = len(evaluations)
        while index < total:
            if not self._journal.is_jacobian_block(index, n):
                index += 1
                continue
            x_point = evaluations[index][0]
            objective = float(np.sum(evaluations[index][1] ** 2))
            # принятый шаг доверительной области не может увеличить целевую функцию
            if (previous_objective is not None
                    and objective > previous_objective * (1.0 + 1e-9) + 1e-12):
                index += 1
                continue
            rwp = float("nan")
            if denom_wp > 0:
                rwp = float(math.sqrt(objective / denom_wp))
            entries.append({
                "iteration": len(entries) + 1,
                "objective_chi2": objective,
                "rwp": rwp,
                "delta_objective": (
                    None if previous_objective is None else objective - previous_objective
                ),
                "parameters": self._free_parameters_text(x_point),
            })
            previous_objective = objective
            index += n + 1
        return entries

    def _finalise_history(self, model: np.ndarray) -> None:
        """Приводит последнюю запись истории к итоговому профилю."""
        objective = float(np.sum(self.weights * (self.y - model) ** 2))
        denom_wp = float(np.sum(self.weights * (self.y + self.background_offset) ** 2))
        rwp = float("nan")
        if denom_wp > 0:
            rwp = float(math.sqrt(objective / denom_wp))
        if self.iterations:
            last = self.iterations[-1]
            previous = last["objective_chi2"]
            last["objective_chi2"] = objective
            last["rwp"] = rwp
            last["delta_objective"] = objective - previous
        else:
            self.iterations.append({
                "iteration": 1,
                "objective_chi2": objective,
                "rwp": rwp,
                "delta_objective": None,
                "parameters": self._free_parameters_text(np.zeros(0)),
            })

    @staticmethod
    def _stop_reason(result) -> str:
        """Причина остановки оптимизации (по статусу scipy)."""
        status = getattr(result, "status", None)
        message = str(getattr(result, "message", "")).strip()
        table = {
            0: "достигнуто предельное число вычислений целевой функции (max_nfev)",
            1: "выполнено условие сходимости по изменению целевой функции (ftol)",
            2: "выполнено условие сходимости по изменению параметров (xtol)",
            3: "выполнено условие сходимости по градиенту (gtol)",
            4: "оптимизация остановлена по требованию обратного вызова",
        }
        reason = table.get(status, "причина остановки не определена")
        return f"{reason}: {message}" if message else reason

    def _r_factors(self, model: np.ndarray, intensity_parameters: int) -> dict:
        """Профильные R-факторы.

        Наблюдаемый и расчётный профили приводятся к шкале исходного сигнала
        (возвращается фон, вычтенный на этапе xrd-preprocess): это делает
        знаменатель Σw·y² и статистику счёта взаимно согласованными.

        Rexp использует формулу IUCr с учётом статистики счёта:
            Rexp² = ((N−P)/N)·Σ(w·σ²)/Σ(w·y_obs²).
        Для пуассоновских весов (w = 1/σ²) это даёт Rexp = √((N−P)/Σ(w·y_obs²)).
        """
        offset = self.background_offset
        y_obs = self.y + offset
        y_calc = model + offset
        w = self.weights
        denom_wp = float(np.sum(w * y_obs ** 2))
        denom_rp = float(np.sum(np.abs(y_obs)))
        rwp = float("nan")
        rp = float("nan")
        if denom_wp > 0:
            rwp = float(math.sqrt(np.sum(w * (y_obs - y_calc) ** 2) / denom_wp))
        if denom_rp > 0:
            rp = float(np.sum(np.abs(y_obs - y_calc)) / denom_rp)
        n = int(self.x.size)
        p = int(len(self.free_idx) + intensity_parameters)
        rexp = None
        gof = None
        reason = None
        if self.weights_scheme == "unit":
            reason = (
                "статистические веса отсутствуют (нет столбца σ и данные не помечены "
                "как счётчики) — Rexp и GOF статистически не интерпретируемы"
            )
        elif n <= p:
            reason = (
                f"число точек N={n} не превышает число независимых параметров P={p}; "
                "Rexp и GOF не определены"
            )
        else:
            if self.weights_scheme == "poisson_from_sigma":
                sum_w_var = float(np.sum(w * self.sigma ** 2))
            else:  # poisson_from_counts: σ² — дисперсия исходных счётчиков
                variance = (self.counts_variance if self.counts_variance is not None
                            else np.maximum(self.y + offset, 1.0))
                sum_w_var = float(np.sum(w * variance))
            if denom_wp > 0 and sum_w_var > 0:
                rexp = float(math.sqrt((n - p) / n * sum_w_var / denom_wp))
                if rexp > 0:
                    gof = float(rwp / rexp)
        # χ² — взвешенная сумма квадратов разностей в шкале исходного сигнала.
        # Статистической интерпретации она имеет только при наличии
        # неопределённостей интенсивностей (столбец σ) или данных-счётчиков.
        sum_of_squares = float(np.sum((y_obs - y_calc) ** 2))
        chi2 = None
        chi2_red = None
        chi2_reason = None
        if self.weights_scheme == "unit":
            chi2_reason = (
                "Для χ² нужны стандартные неопределённости интенсивностей: "
                "в данных нет столбца σ и они не помечены как счётчики "
                "(включите refine.counts или добавьте столбец intensity_sigma)"
            )
        elif n <= p:
            chi2_reason = (
                f"число точек N={n} не превышает число независимых параметров P={p}; "
                "приведённое χ² не определено"
            )
        else:
            chi2 = float(np.sum(w * (y_obs - y_calc) ** 2))
            chi2_red = float(chi2 / (n - p))

        return {
            "Rp": rp,
            "Rwp": rwp,
            "Rexp": rexp,
            "GOF": gof,
            "chi2": chi2,
            "chi2_red": chi2_red,
            "chi2_reason": chi2_reason,
            "sum_of_squares": sum_of_squares,
            "unavailable_reason": reason,
            "n_observations": n,
            "n_independent_parameters": p,
            "weights_scheme": self.weights_scheme,
            "scale": "исходный сигнал (фон возвращён)",
        }

    def _parameters_report(self, full: np.ndarray) -> list[dict]:
        out = []
        for i, spec in enumerate(self.params):
            out.append({
                "name": spec.name,
                "kind": spec.kind,
                "value": float(full[i]),
                "initial": float(spec.value),
                "refined": bool(i in self.free_idx),
                "bounds": [float(spec.lower), float(spec.upper)],
            })
        return out

    def _at_bounds(self, full: np.ndarray) -> list[dict]:
        out = []
        for i, spec in enumerate(self.params):
            if i not in self.free_idx:
                continue
            value = float(full[i])
            span = spec.upper - spec.lower
            if span <= 0:
                continue
            if (value - spec.lower) / span < 0.01 or (spec.upper - value) / span < 0.01:
                out.append({
                    "name": spec.name,
                    "value": value,
                    "bound_reached": "min" if value < spec.lower + 0.01 * span else "max",
                })
        return out


def _multiplicity(hkl, crystal_system: str) -> int:
    from .crystal import multiplicity

    return multiplicity(hkl, crystal_system)


# ---------------------------------------------------------------------------
# Верхнеуровневые функции
# ---------------------------------------------------------------------------

def _legendre_design(x: np.ndarray, degree: int) -> np.ndarray:
    """Матрица полиномов Лежандра на [-1, 1] (для остаточного фона)."""
    x = np.asarray(x, dtype=float)
    span = float(x[-1] - x[0])
    u = 2.0 * (x - x[0]) / span - 1.0 if span > 0 else np.zeros(x.size)
    out = np.empty((x.size, degree + 1), dtype=float)
    out[:, 0] = 1.0
    if degree >= 1:
        out[:, 1] = u
    for k in range(2, degree + 1):
        out[:, k] = ((2 * k - 1) * u * out[:, k - 1] - (k - 1) * out[:, k - 2]) / k
    return out


def refine_pattern(
    x: np.ndarray,
    y: np.ndarray,
    phases: Sequence[dict],
    cfg: dict,
    sigma: np.ndarray | None = None,
    background: np.ndarray | None = None,
    background_offset: np.ndarray | None = None,
    weights_source: np.ndarray | None = None,
    noise_gain: float = 1.0,
) -> dict:
    """Выполняет полнопрофильное разложение и возвращает подробный отчёт.

    ``weights_source`` — сигнал, по которому определяется статистика счёта
    (для входа «smoothed» — несглаженный профиль с вычтенным фоном);
    ``noise_gain`` — во сколько раз сглаживание подавило шум (≤ 1).
    """
    specs = build_phase_specs(phases, cfg)
    rcfg = cfg.get("refine", {}) or {}
    bg_cfg = rcfg.get("background", {}) or {}
    bg_mode = str(bg_cfg.get("mode", "auto")).lower()
    if bg_mode == "auto":
        bg_mode = "model" if background is not None else "residual"
    bg = None
    warnings: list[str] = []
    if bg_mode == "model":
        method = bg_cfg.get("method", "snip")
        if background is not None:
            bg = np.asarray(background, dtype=float)
        else:
            bg, bg_warnings = compute_background(
                x, y, method, bg_cfg)
            warnings.extend(bg_warnings)
        warnings.append(
            "фон включён в расчётный профиль и не уточняется (определён заранее "
            f"методом '{method}')"
        )
    elif bg_mode == "residual":
        warnings.append(
            "фон вычтен на этапе xrd-preprocess; в модели уточняется остаточный "
            f"полином степени {int(bg_cfg.get('residual_degree', 1))}"
        )
    else:
        if background is not None:
            bg = np.asarray(background, dtype=float)
        warnings.append(
            "фон вычтен на этапе xrd-preprocess и в расчётный профиль не входит"
        )
        bg = np.zeros_like(np.asarray(y, dtype=float))

    cfg = dict(cfg)
    cfg["refine"] = dict(rcfg)
    cfg["refine"]["background"] = dict(bg_cfg)
    cfg["refine"]["background"]["mode"] = bg_mode

    engine = Engine(x, y, specs, cfg, sigma=sigma, background=bg,
                    background_offset=background_offset,
                    weights_source=weights_source, noise_gain=noise_gain)
    result = engine.run()
    result["warnings"].extend(warnings)
    result["background_mode"] = bg_mode
    result["profile_model"] = engine.profile_model
    result["engine"] = engine
    result["phase_specs"] = specs
    return result


def reflections_table(
    result: dict,
    phases: Sequence[PhaseSpec],
    output_threshold: float = 0.0,
) -> list[dict]:
    """Строки reflections.csv: площади, положения, группы перекрытия."""
    intensities = np.asarray(result["intensities"], dtype=float)
    reflections = result["reflections"]
    groups = {g["id"]: g for g in result.get("groups", [])}
    group_total: dict[str, float] = {}
    if result["method"] == "pawley":
        # в Pawley интенсивности — параметры групп
        group_total = {g["id"]: float(v) for g, v in zip(result["groups"], intensities)}
    else:
        for refl, value in zip(reflections, intensities):
            group_total[refl["overlap_group"]] = group_total.get(refl["overlap_group"], 0.0) + float(value)

    max_int = max([abs(v) for v in group_total.values()] + [1e-12])
    rows = []
    for i, (refl, value) in enumerate(zip(reflections, intensities)):
        group_id = refl["overlap_group"]
        group = groups.get(group_id)
        size = len(group["members"]) if group else 1
        if result["method"] == "pawley":
            intensity_value = float(value) if size == 1 else None
            status = "individual" if size == 1 else "group_sum_only"
            group_sum = group_total.get(group_id)
        else:
            intensity_value = float(value)
            status = "individual" if size == 1 else "partition_estimated"
            group_sum = group_total.get(group_id)
        if size == 1:
            group_sum = intensity_value
        components = refl.get("components") or []
        main_component = (max(components, key=lambda item: item["weight"])
                          if components else None)
        rows.append({
            "phase_id": refl["phase_id"],
            "h": int(refl["hkl"][0]),
            "k": int(refl["hkl"][1]),
            "l": int(refl["hkl"][2]),
            "two_theta_calc_deg": float(refl["two_theta_calc_deg"]),
            "d_A": float(refl["d_A"]),
            "intensity_integrated": intensity_value,
            "fwhm_deg": float(refl["fwhm_deg"]),
            "overlap_group": group_id,
            "intensity_status": status,
            "group_intensity_total": group_sum,
            "group_relative_intensity": (group_sum / max_int) if group_sum is not None else None,
            "multiplicity": refl["multiplicity"],
            "below_output_threshold": bool(
                group_sum is not None and (group_sum / max_int) < output_threshold
            ),
            # --- спектр излучения (контракт §1): одна суммарная площадь,
            #     распределённая между компонентами по нормированным весам
            "wavelength_A": (float(main_component["wavelength_A"])
                               if main_component else None),
            "n_components": len(components),
            "component_two_theta_deg": ";".join(
                f"{item['two_theta_deg']:.6f}" for item in components) or None,
            "component_weights": ";".join(
                f"{item['weight']:.6f}" for item in components) or None,
        })
    return rows


def phase_report(result: dict, phases: Sequence[PhaseSpec]) -> list[dict]:
    """Сводка по фазам: ячейка, объём, профильные параметры."""
    out = []
    for phase in phases:
        params = [p for p in result["parameters"] if p["name"].startswith(phase.phase_id + ".")]
        cell = {p["name"].split(".")[-1]: p["value"] for p in params if p["kind"] == "cell"}
        profile = {}
        for p in params:
            if p["kind"] == "mixing":
                profile["mixing"] = p["value"]
            elif p["kind"] == "fwhm":
                profile["fwhm_deg"] = p["value"]
            elif p["kind"] == "size":
                profile["size_nm"] = p["value"]
            elif p["kind"] == "strain":
                profile["strain"] = p["value"]
        full_cell = dict(phase.cell)
        full_cell.update(cell)
        try:
            volume = cell_volume(phase.crystal_system, full_cell)
        except Exception:  # pragma: no cover
            volume = float("nan")
        out.append({
            "phase_id": phase.phase_id,
            "name": phase.name,
            "crystal_system": phase.crystal_system,
            "cell": cell_parameters(phase.crystal_system, full_cell),
            "cell_refined": cell,
            "volume_A3": volume,
            "profile": profile,
            "centering": phase.centering,
            "extinction": phase.extinction,
            "n_hkl": len(phase.hkl),
            "source": phase.source,
        })
    return out
