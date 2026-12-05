"""Анализ результатов: поиск фаз, количественный анализ, размер кристаллитов,
микроискажения, DOC.

Схема поиска фаз (для каждого кандидата из локальной базы эталонов):

    score = 100 · (0.40·coverage_ref + 0.20·coverage_obs
                   + 0.30·intensity_agreement − 0.30·unmatched_penalty)

    coverage_ref      — доля сильных линий эталона, нашедших наблюдаемый пик;
    coverage_obs      — доля значимых наблюдаемых пиков, объяснённых эталоном;
    intensity_agreement = exp(−rms), где rms — нормированная среднеквадратичная
                          ошибка отношения наблюдаемых и эталонных интенсивностей
                          после подгонки масштабного коэффициента S;
    unmatched_penalty — доля сильных линий эталона без наблюдаемого соответствия.

Диапазон score — от 0 до 100; порог задаётся конфигом (``analyze.min_score``).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Sequence

import numpy as np
from scipy.optimize import least_squares

from .crystal import (
    cell_parameters,
    cell_volume,
    d_spacing,
    instrument_fwhm_deg,
    two_theta_bragg,
)
from .database import ReferencePhase, phase_to_model
from .utils import trapezoid

SCORE_WEIGHTS = {
    "coverage_ref": 0.40,
    "coverage_obs": 0.20,
    "intensity_agreement": 0.30,
    "unmatched_penalty": 0.30,
}


@dataclass
class MatchedLine:
    phase_id: str
    obs_index: int
    obs_two_theta_deg: float
    obs_intensity: float
    obs_area: float | None
    ref_hkl: tuple
    ref_d_A: float
    ref_two_theta_deg: float
    ref_intensity: float
    delta_deg: float
    exclusive: bool = False
    used_for_scale: bool = True
    overlap: bool = False      # линия эталона попала в перекрытый пик


@dataclass
class CandidateScore:
    phase: ReferencePhase
    score: float
    matched: list[MatchedLine]
    unmatched_ref: list[dict]
    unmatched_obs: list[int]
    coverage_ref: float
    coverage_obs: float
    intensity_agreement: float
    unmatched_penalty: float
    scale: float = 1.0
    exclusive_lines: int = 0

    def as_dict(self) -> dict:
        return {
            "phase_id": self.phase.phase_id,
            "name": self.phase.name,
            "score": round(self.score, 3),
            "coverage_ref": round(self.coverage_ref, 4),
            "coverage_obs": round(self.coverage_obs, 4),
            "intensity_agreement": round(self.intensity_agreement, 4),
            "unmatched_penalty": round(self.unmatched_penalty, 4),
            "n_matched": len(self.matched),
            "exclusive_lines": self.exclusive_lines,
            "scale": self.scale,
        }


# ---------------------------------------------------------------------------
# Сопоставление пиков с эталоном
# ---------------------------------------------------------------------------

def _assign_pairs(
    peaks: Sequence[dict],
    ref_lines: Sequence[dict],
    tolerance: float,
) -> list[tuple[int, int, float]]:
    """Жадное сопоставление «наблюдаемый пик ↔ линия эталона» по |Δ2θ|."""
    pairs = []
    for i, peak in enumerate(peaks):
        for j, ref in enumerate(ref_lines):
            delta = peak["two_theta_deg"] - ref["two_theta_deg"]
            if abs(delta) <= tolerance:
                pairs.append((i, j, delta))
    pairs.sort(key=lambda p: abs(p[2]))
    used_obs, used_ref = set(), set()
    out = []
    for i, j, delta in pairs:
        if i in used_obs or j in used_ref:
            continue
        used_obs.add(i)
        used_ref.add(j)
        out.append((i, j, delta))
    return out


def score_phase(
    phase: ReferencePhase,
    peaks: Sequence[dict],
    wavelength_A: float,
    cfg: dict,
) -> CandidateScore:
    """Оценивает, насколько эталон объясняет наблюдаемый профиль."""
    acfg = cfg.get("analyze", {}) or {}
    tol = float(acfg.get("position_tolerance_deg", 0.06))
    strong_fraction = float(acfg.get("strong_line_fraction", 0.20))
    obs_fraction = float(acfg.get("observed_significant_fraction", 0.02))

    ref_lines = []
    for refl in phase.reflections:
        tt = two_theta_bragg(refl.d_A, wavelength_A)
        if tt is None:
            continue
        ref_lines.append({
            "hkl": refl.hkl,
            "d_A": refl.d_A,
            "two_theta_deg": tt,
            "intensity": refl.relative_intensity,
        })
    if not ref_lines or not peaks:
        return CandidateScore(phase, 0.0, [], [], list(range(len(peaks))), 0.0, 0.0, 0.0, 1.0)

    max_obs = max((p["intensity"] for p in peaks), default=0.0)
    significant = [i for i, p in enumerate(peaks) if p["intensity"] >= obs_fraction * max_obs]
    strong_ref = [
        j for j, r in enumerate(ref_lines) if r["intensity"] >= strong_fraction * max(
            (x["intensity"] for x in ref_lines), default=0.0)
    ]

    pairs = _assign_pairs(peaks, ref_lines, tol)
    matched: list[MatchedLine] = []
    for i, j, delta in pairs:
        peak = peaks[i]
        ref = ref_lines[j]
        matched.append(MatchedLine(
            phase_id=phase.phase_id,
            obs_index=i,
            obs_two_theta_deg=float(peak["two_theta_deg"]),
            obs_intensity=float(peak["intensity"]),
            obs_area=peak.get("area"),
            ref_hkl=tuple(ref["hkl"]),
            ref_d_A=float(ref["d_A"]),
            ref_two_theta_deg=float(ref["two_theta_deg"]),
            ref_intensity=float(ref["intensity"]),
            delta_deg=float(delta),
        ))

    matched_ref_idx = {j for _, j, _ in pairs}
    matched_obs_idx = {i for i, _, _ in pairs}

    # Второй проход: сильные линии эталона, не найденные по точному допуску,
    # могут соответствовать пику, перекрытому с линией другой фазы. Такое
    # совпадение помечается как перекрытие и не используется для подгонки
    # масштабного коэффициента (интенсивность пика суммарная).
    overlap_tol = float(acfg.get("overlap_position_tolerance_deg", 0.15))
    for j in strong_ref:
        if j in matched_ref_idx:
            continue
        ref = ref_lines[j]
        best_i, best_delta = None, None
        for i, peak in enumerate(peaks):
            delta = peak["two_theta_deg"] - ref["two_theta_deg"]
            if abs(delta) <= overlap_tol and (best_delta is None or abs(delta) < abs(best_delta)):
                best_i, best_delta = i, delta
        if best_i is None:
            continue
        peak = peaks[best_i]
        matched.append(MatchedLine(
            phase_id=phase.phase_id,
            obs_index=best_i,
            obs_two_theta_deg=float(peak["two_theta_deg"]),
            obs_intensity=float(peak["intensity"]),
            obs_area=peak.get("area"),
            ref_hkl=tuple(ref["hkl"]),
            ref_d_A=float(ref["d_A"]),
            ref_two_theta_deg=float(ref["two_theta_deg"]),
            ref_intensity=float(ref["intensity"]),
            delta_deg=float(best_delta),
            used_for_scale=False,
            overlap=True,
        ))
        matched_ref_idx.add(j)
        matched_obs_idx.add(best_i)

    unmatched_ref = [
        {**ref_lines[j], "reason": "нет наблюдаемого пика в пределах допуска"}
        for j in strong_ref if j not in matched_ref_idx
    ]
    unmatched_obs = [i for i in significant if i not in matched_obs_idx]

    coverage_ref = (len([j for j in strong_ref if j in matched_ref_idx]) / len(strong_ref)
                    if strong_ref else 0.0)
    coverage_obs = (len([i for i in significant if i in matched_obs_idx]) / len(significant)
                    if significant else 0.0)

    scale = 1.0
    rms = float("nan")
    agreement = 0.0
    if matched:
        num = sum(m.obs_intensity * m.ref_intensity for m in matched)
        den = sum(m.ref_intensity ** 2 for m in matched)
        if den > 0:
            scale = num / den
        if scale > 0:
            ref_max = max((m.ref_intensity for m in matched), default=1.0)
            ref_max = ref_max if ref_max > 0 else 1.0
            rms = math.sqrt(
                sum(((m.obs_intensity / scale) - m.ref_intensity) ** 2 for m in matched)
                / len(matched)
            ) / ref_max
            agreement = math.exp(-rms)
    penalty = (len(unmatched_ref) / len(strong_ref)) if strong_ref else 1.0

    score = 100.0 * (
        SCORE_WEIGHTS["coverage_ref"] * coverage_ref
        + SCORE_WEIGHTS["coverage_obs"] * coverage_obs
        + SCORE_WEIGHTS["intensity_agreement"] * agreement
        - SCORE_WEIGHTS["unmatched_penalty"] * penalty
    )
    score = max(0.0, min(100.0, score))
    return CandidateScore(
        phase=phase, score=score, matched=matched, unmatched_ref=unmatched_ref,
        unmatched_obs=unmatched_obs, coverage_ref=coverage_ref, coverage_obs=coverage_obs,
        intensity_agreement=agreement, unmatched_penalty=penalty, scale=scale,
    )


def _combined_score(candidates: Sequence[CandidateScore], n_significant: int) -> float:
    """Совокупный балл набора фаз."""
    if not candidates:
        return 0.0
    explained = set()
    for cand in candidates:
        explained.update(m.obs_index for m in cand.matched)
    coverage_obs = len(explained) / n_significant if n_significant else 0.0
    mean_agreement = float(np.mean([c.intensity_agreement for c in candidates]))
    mean_coverage_ref = float(np.mean([c.coverage_ref for c in candidates]))
    return max(0.0, min(100.0, 100.0 * (
        0.50 * coverage_obs + 0.30 * mean_agreement + 0.20 * mean_coverage_ref
    )))


def select_phases(
    candidates: Sequence[CandidateScore],
    peaks: Sequence[dict],
    cfg: dict,
) -> tuple[list[CandidateScore], list[CandidateScore]]:
    """Жадный поиск комбинации фаз. Возвращает (принятые, альтернативы).

    Один общий пик не является достаточным основанием для принятия нескольких
    фаз: каждая дополнительно принятая фаза должна иметь не менее
    ``min_unique_peaks`` линий, не объяснённых уже принятыми фазами.
    """
    acfg = cfg.get("analyze", {}) or {}
    min_score = float(acfg.get("min_score", 60.0))
    min_gain = float(acfg.get("min_gain", 3.0))
    min_unique = int(acfg.get("min_unique_peaks", 2))
    max_phases = int(acfg.get("max_phases", 3))

    max_obs = max((p["intensity"] for p in peaks), default=0.0)
    n_significant = len([p for p in peaks if p["intensity"] >= 0.02 * max_obs]) or len(peaks)

    ranked = sorted(candidates, key=lambda c: -c.score)
    accepted: list[CandidateScore] = []
    for cand in ranked:
        if cand.score < min_score or len(cand.matched) < int(acfg.get("min_matches", 3)):
            continue
        if len(accepted) >= max_phases:
            break
        explained = set()
        for acc in accepted:
            explained.update(m.obs_index for m in acc.matched)
        unique = [m for m in cand.matched if m.obs_index not in explained]
        if accepted and len(unique) < min_unique:
            continue
        trial = accepted + [cand]
        if accepted and _combined_score(trial, n_significant) < _combined_score(accepted, n_significant) + min_gain:
            continue
        cand.exclusive_lines = len(unique)
        for m in cand.matched:
            m.exclusive = m.obs_index not in explained
        accepted = trial
    alternatives = [c for c in ranked if c not in accepted]
    return accepted, alternatives


def pin_phases(
    accepted: Sequence[CandidateScore],
    scored: Sequence[CandidateScore],
    phase_ids: Sequence[str],
) -> list[CandidateScore]:
    """Гарантирует включение подтверждённых фаз в результат анализа.

    Фазы из phase_ids добавлены пользователем (или подтверждены пробной
    подгонкой) и обязаны попасть в итоговый состав, даже если их score
    ниже порога analyze.min_score: порог отбора не должен отменять
    уже принятое решение. Эксклюзивность линий пересчитывается.
    """
    wanted = {str(item) for item in phase_ids or []}
    result = list(accepted)
    explained: set[int] = set()
    for cand in result:
        explained.update(m.obs_index for m in cand.matched)
    for cand in scored:
        if cand.phase.phase_id not in wanted:
            continue
        if any(item is cand for item in result):
            continue
        unique = [m for m in cand.matched if m.obs_index not in explained]
        cand.exclusive_lines = len(unique)
        for m in cand.matched:
            m.exclusive = m.obs_index not in explained
        result.append(cand)
        explained.update(m.obs_index for m in cand.matched)
    return result


# ---------------------------------------------------------------------------
# Количественный анализ
# ---------------------------------------------------------------------------

def _phase_scale(
    cand: CandidateScore,
    measure: str,
) -> tuple[float, list[MatchedLine]]:
    """Масштабный коэффициент S: подгонка наблюдаемых интенсивностей к эталонным."""
    usable = [m for m in cand.matched if m.used_for_scale]
    if not usable:
        return 0.0, []
    if measure == "area":
        pairs = [(m.obs_area, m.ref_intensity) for m in usable if m.obs_area]
    else:
        pairs = [(m.obs_intensity, m.ref_intensity) for m in usable]
    if not pairs:
        return 0.0, []
    num = sum(o * r for o, r in pairs)
    den = sum(r * r for _, r in pairs)
    if den <= 0:
        return 0.0, usable
    return num / den, usable


def quantify(
    accepted: Sequence[CandidateScore],
    cfg: dict,
    measure: str = "height",
    refinement_rows: Sequence[dict] | None = None,
) -> dict:
    """Массовые доли по Хиллу—Хоуарду в сумме включённых кристаллических фаз.

    ``w_i = (S_i / RIR_i) / Σ_j (S_j / RIR_j)``

    Здесь ``S_i`` — масштабный коэффициент фазы (подгонка наблюдаемых
    интенсивностей к эталонным, нормированным на 100 в пределах фазы), а
    ``RIR_i`` — коэффициент рассеяния фазы в соглашении I/Ic (корунд = 100):
    это рассеивающая способность фазы на единицу массы, и именно она связывает
    наблюдаемую интенсивность с массовой долей.

    Формула ``S_i / RIR_i`` верна при любом RIR, заданном относительно
    корундума: общий множитель в знаменателе сокращается. Значение ``RIR``
    должно быть именно коэффициентом рассеяния *между* фазами; относительные
    интенсивности внутри одной фазы (I/Ic) для этого не годятся.
    """
    acfg = cfg.get("analyze", {}) or {}
    qcfg = acfg.get("quant", {}) or {}
    mode = str(qcfg.get("mode", "rir")).lower()
    scale_mode = str(qcfg.get("scale_fit", "least_squares")).lower()

    rows = []
    numerator_terms = {}
    missing_rir = []
    notes = []
    rir_sources: set[str] = set()

    for cand in accepted:
        phase = cand.phase
        scale, usable = _phase_scale(cand, measure)
        if scale_mode == "strongest_line" and usable:
            scale = max(m.obs_intensity for m in usable)
        rir = phase.rir
        if rir is None or not np.isfinite(rir) or rir <= 0:
            missing_rir.append(phase.phase_id)
            rows.append({
                "phase_id": phase.phase_id,
                "name": phase.name,
                "w_percent": None,
                "status": "unavailable",
                "reason": (
                    "в базе эталонов нет коэффициента рассеяния (I/Ic) для этой "
                    "фазы — её массовая доля недоступна; коэффициент можно "
                    "добавить из POW COD или рассчитать по структуре"
                ),
                "scale": scale,
                "rir": None,
                "rir_source": phase.rir_source or None,
                "method": mode,
            })
            continue
        numerator_terms[phase.phase_id] = scale / rir
        if phase.rir_source:
            rir_sources.add(phase.rir_source)
        rows.append({
            "phase_id": phase.phase_id,
            "name": phase.name,
            "w_percent": None,
            "status": "pending",
            "reason": None,
            "scale": scale,
            "rir": float(rir),
            "rir_source": phase.rir_source or None,
            "method": mode,
        })

    denominator = sum(numerator_terms.values())
    for row in rows:
        if row["status"] == "pending":
            if denominator > 0:
                row["w_percent"] = 100.0 * numerator_terms[row["phase_id"]] / denominator
                row["status"] = "ok"
            else:
                row["status"] = "unavailable"
                row["reason"] = "нулевой знаменатель нормировки — доли не определены"

    if missing_rir:
        notes.append(
            "доли нормированы на сумму фаз с известным коэффициентом рассеяния; "
            "для фаз " + ", ".join(missing_rir)
            + " коэффициент отсутствует, их массовая доля не определена"
        )
    if len(rir_sources) > 1:
        notes.append(
            "коэффициенты рассеяния взяты из разных источов ("
            + ", ".join(sorted(rir_sources))
            + "): их абсолютные масштабы могут различаться, результат "
              "следует считать ориентировочным"
        )
    if mode == "le_bail_quant" and measure != "area":
        notes.append(
            "режим le_bail_quant требует извлечённых площадей (уточнение) — "
            "использованы высоты пиков"
        )
    return {
        "mode": mode,
        "measure": measure,
        "scale_fit": scale_mode,
        "denominator": denominator,
        "denominator_definition": (
            "сумма включённых кристаллических фаз (с известным коэффициентом "
            "рассеяния)"),
        "basis": (
            "Хилл—Хоуард: w_i ∝ S_i / RIR_i, где RIR — коэффициент рассеяния "
            "в соглашении I/Ic (корунд = 100)"),
        "rir_sources": sorted(rir_sources),
        "rows": rows,
        "notes": notes,
        "complete": not missing_rir,
    }


# ---------------------------------------------------------------------------
# Параметры ячейки
# ---------------------------------------------------------------------------

def estimate_cell_from_matched(
    phase: ReferencePhase,
    matched: Sequence[MatchedLine],
    wavelength_A: float,
    tolerance_deg: float = 0.06,
) -> dict:
    """Уточняет параметры ячейки по сопоставленным индексированным линиям."""
    if not matched:
        return {
            "cell": cell_parameters(phase.crystal_system, phase.cell),
            "volume_A3": cell_volume(phase.crystal_system, phase.cell),
            "source": "reference",
            "status": "underdetermined",
            "reason": "нет сопоставленных линий для уточнения ячейки",
            "n_lines": 0,
        }
    cs = phase.crystal_system
    n_params = {"cubic": 1, "tetragonal": 2, "orthorhombic": 3,
                "hexagonal": 2, "rhombohedral": 4, "monoclinic": 4}.get(cs, 1)
    if len(matched) < n_params:
        return {
            "cell": cell_parameters(cs, phase.cell),
            "volume_A3": cell_volume(cs, phase.cell),
            "source": "reference",
            "status": "underdetermined",
            "reason": (
                f"сопоставлено {len(matched)} линий, для независимых параметров "
                f"ячейки нужно не менее {n_params}"
            ),
            "n_lines": len(matched),
        }

    names = {
        "cubic": ["a"],
        "tetragonal": ["a", "c"],
        "orthorhombic": ["a", "b", "c"],
        "hexagonal": ["a", "c"],
        "rhombohedral": ["a", "alpha"],
        "monoclinic": ["a", "b", "c", "beta"],
    }[cs]
    x0 = np.array([float(phase.cell.get(n, 1.0)) for n in names])

    def residuals(params):
        cell = dict(phase.cell)
        for name, value in zip(names, params):
            cell[name] = float(value)
        out = []
        for m in matched:
            d = d_spacing(cs, cell, m.ref_hkl)
            tt = two_theta_bragg(d, wavelength_A)
            out.append((tt - m.obs_two_theta_deg) if tt is not None else 1.0)
        return np.array(out)

    span = 0.02
    lower = x0 * (1 - span)
    upper = x0 * (1 + span)
    result = least_squares(residuals, x0, bounds=(lower, upper))
    cell = dict(phase.cell)
    for name, value in zip(names, result.x):
        cell[name] = float(value)
    return {
        "cell": cell_parameters(cs, cell),
        "volume_A3": cell_volume(cs, cell),
        "source": "matched_lines",
        "status": "refined",
        "reason": None,
        "n_lines": len(matched),
        "residual_rms_deg": float(np.sqrt(np.mean(residuals(result.x) ** 2))),
    }


# ---------------------------------------------------------------------------
# Размер кристаллитов и микроискажения
# ---------------------------------------------------------------------------

def scherrer_size(
    two_theta_deg: float,
    fwhm_deg: float,
    wavelength_A: float,
    K: float,
    instrument_model: str,
    instrument_params: dict,
    resolution_deg: float = 0.0,
) -> dict:
    """Размер по Шерреру: D = K·λ/(β·cosθ), β в радианах 2θ.

    Инструментальная поправка:
      * ``gaussian_quadrature`` — β = √(β_изм² − β_инстр²);
      * ``lorentzian_subtraction`` — β = β_изм − β_инстр;
      * ``none`` — поправка не применяется.
    """
    theta = math.radians(two_theta_deg / 2.0)
    beta_obs = math.radians(max(fwhm_deg, 0.0))
    model = (instrument_model or "none").lower()
    if model == "constant":
        beta_inst = math.radians(float(instrument_params.get("fwhm_deg", 0.0)))
    elif model == "caglioti":
        u = float(instrument_params.get("U", 0.0))
        v = float(instrument_params.get("V", 0.0))
        w = float(instrument_params.get("W", 0.0))
        beta_inst = math.sqrt(max(u * math.tan(theta) ** 2 + v * math.tan(theta) + w, 0.0))
    elif model == "none":
        beta_inst = 0.0
    else:
        raise ValueError(f"неизвестная модель инструментального уширения '{model}'")

    if model == "lorentzian_subtraction":
        beta = beta_obs - beta_inst
    else:
        beta2 = beta_obs ** 2 - beta_inst ** 2
        beta = math.sqrt(beta2) if beta2 > 0 else float("nan")

    if not np.isfinite(beta) or beta <= 0:
        return {
            "value": None,
            "unit": "nm",
            "method": "scherrer",
            "reason": (
                "измеренная ширина не превышает инструментальную в пределах "
                "разрешения — размер по Шерреру недоступен"
            ),
            "beta_corrected_deg": None,
            "beta_observed_deg": fwhm_deg,
        }
    if resolution_deg and beta_obs < resolution_deg:
        return {
            "value": None,
            "unit": "nm",
            "method": "scherrer",
            "reason": (
                f"измеренная ширина {fwhm_deg:.4f}° меньше предела разрешения "
                f"{resolution_deg:.4f}°"
            ),
            "beta_corrected_deg": None,
            "beta_observed_deg": fwhm_deg,
        }
    size_A = K * wavelength_A / (beta * math.cos(theta))
    return {
        "value": float(size_A / 10.0),          # Å → нм
        "unit": "nm",
        "method": "scherrer",
        "reason": None,
        "beta_corrected_deg": math.degrees(beta),
        "beta_observed_deg": fwhm_deg,
        "instrument_model": model,
    }


def williamson_hall(
    reflections: Sequence[dict],
    wavelength_A: float,
    K: float,
    min_lines: int = 3,
    min_r2: float = 0.9,
    instrument_model: str = "none",
    instrument_params: dict | None = None,
) -> dict:
    """Совместная оценка размера и микроискажений (модель Уильямсона–Холла).

    Используется квадратичная (гауссова) форма:
        (β·cosθ)² = (K·λ/D)² + (4·ε·sinθ)²,
    то есть Y = A + B·X при X = 4·sin²θ, A = (K·λ/D)², B = 4·ε².
    Отсюда D = K·λ/√A (нм), ε = √B/2 (безразмерное Δd/d).
    """
    instrument_params = instrument_params or {}
    usable = []
    for refl in reflections:
        fwhm = refl.get("fwhm_deg")
        tt = refl.get("two_theta_calc_deg")
        if fwhm is None or tt is None or not np.isfinite(fwhm) or fwhm <= 0:
            continue
        usable.append((float(tt), float(fwhm)))
    if len(usable) < min_lines:
        return {
            "CSize": None, "GStrain": None, "unit_size": "nm", "unit_strain": "Δd/d (безразмерно)",
            "reason": (
                f"для регрессии Уильямсона–Холла нужно не менее {min_lines} "
                f"разрешённых линий одной фазы, доступно {len(usable)}"
            ),
            "n_lines": len(usable), "r2": None, "reflections": [],
        }

    theta = np.radians(np.array([u[0] for u in usable]) / 2.0)
    beta_obs = np.radians(np.array([u[1] for u in usable]))
    inst = instrument_fwhm_deg(
        np.array([u[0] for u in usable]),
        model=instrument_model,
        params=instrument_params,
    )
    beta_inst = np.radians(inst)
    beta2 = beta_obs ** 2 - beta_inst ** 2
    if np.any(beta2 <= 0):
        return {
            "CSize": None, "GStrain": None, "unit_size": "nm",
            "unit_strain": "Δd/d (безразмерно)",
            "reason": (
                "после инструментальной поправки ширина неположительна хотя бы "
                "для одной линии — оценка размера и микроискажений недоступна"
            ),
            "n_lines": len(usable), "r2": None, "reflections": [],
        }
    beta = np.sqrt(beta2)
    x = 4.0 * np.sin(theta) ** 2
    y = (beta * np.cos(theta)) ** 2
    n = x.size
    design = np.column_stack([np.ones(n), x])
    coeffs, *_ = np.linalg.lstsq(design, y, rcond=None)
    a0, b0 = float(coeffs[0]), float(coeffs[1])
    y_pred = design @ coeffs
    ss_res = float(np.sum((y - y_pred) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    if b0 <= 0 or a0 <= 0 or not np.isfinite(r2):
        return {
            "CSize": None, "GStrain": None, "unit_size": "nm",
            "unit_strain": "Δd/d (безразмерно)",
            "reason": "регрессия даёт физически неприемлемые коэффициенты",
            "n_lines": n, "r2": r2, "reflections": [],
        }
    size_A = K * wavelength_A / math.sqrt(a0)
    strain = math.sqrt(b0) / 2.0
    result = {
        "CSize": float(size_A / 10.0),
        "GStrain": float(strain),
        "unit_size": "nm",
        "unit_strain": "Δd/d (безразмерно)",
        "reason": None,
        "n_lines": n,
        "r2": float(r2),
        "intercept": a0,
        "slope": b0,
        "reflections": [
            {"two_theta_calc_deg": u[0], "fwhm_deg": u[1]} for u in usable
        ],
    }
    if r2 < min_r2:
        result["reason"] = (
            f"качество регрессии низкое (R² = {r2:.3f} < {min_r2:.2f}) — оценка "
            "размера и микроискажений не подтверждена"
        )
    return result


# ---------------------------------------------------------------------------
# DOC (доля аморфной фазы)
# ---------------------------------------------------------------------------

def amorphous_doc(
    two_theta: np.ndarray,
    observed_raw: np.ndarray,
    crystalline_model: np.ndarray,
    halo_fwhm_deg: float,
    range_deg: tuple[float, float] | None = None,
    background_degree: int = 3,
    center_range_deg: tuple[float, float] | None = None,
) -> dict:
    """Оценка доли аморфной фазы (DOC) по разделению модели.

    Модель разделения (в шкале исходного сигнала):
        I(2θ) = кристаллический вклад + гало аморфной фазы + фон (полином).

    Гало — гауссова функция; его площадь A_ам = amp·σ·√(2π). Параметры
    (амплитуда, центр, ширина) подбираются так, чтобы остаток после вычитания
    кристаллической модели и гало описывался гладким фоном.

    DOC = A_ам / (A_кр + A_ам) · 100 %.
    """
    x = np.asarray(two_theta, dtype=float)
    obs = np.asarray(observed_raw, dtype=float)
    cryst = np.asarray(crystalline_model, dtype=float)
    mask = np.ones_like(x, dtype=bool)
    if range_deg:
        mask = (x >= range_deg[0]) & (x <= range_deg[1])
    if np.sum(mask) < 20:
        return {
            "doc_percent": None,
            "reason": "в заданном диапазоне интегрирования слишком мало точек",
            "area_crystalline": None, "area_amorphous": None, "range_deg": None,
        }
    xr = x[mask]
    yr = obs[mask]
    cr = cryst[mask]
    trapz = getattr(np, "trapezoid", None) or np.trapz
    crystalline_area = float(trapz(cr, xr))

    span = float(xr[-1] - xr[0]) or 1.0
    u = 2.0 * (xr - xr[0]) / span - 1.0
    design = np.empty((xr.size, background_degree + 1), dtype=float)
    design[:, 0] = 1.0
    for k in range(1, background_degree + 1):
        design[:, k] = u ** k

    sigma_try = [halo_fwhm_deg / 2.3548, halo_fwhm_deg / 3.0, halo_fwhm_deg / 2.0]
    if center_range_deg:
        centers = np.linspace(center_range_deg[0], center_range_deg[1], 25)
    else:
        centers = np.linspace(xr.min(), xr.max(), 25)
    best = None
    for sigma in sigma_try:
        if sigma <= 0:
            continue
        for mu in centers:
            halo = np.exp(-0.5 * ((xr - mu) / sigma) ** 2)
            A = np.column_stack([halo, design])
            coeffs, *_ = np.linalg.lstsq(A, yr, rcond=None)
            resid = yr - A @ coeffs
            sse = float(np.sum(resid ** 2))
            if best is None or sse < best[0]:
                best = (sse, sigma, float(mu), float(coeffs[0]), coeffs[1:], resid)
    if best is None:
        return {
            "doc_percent": None,
            "reason": "не удалось подогнать гало аморфной фазы к остатку",
            "area_crystalline": None, "area_amorphous": None, "range_deg": None,
        }
    sse, sigma, mu, amp, bg_coeffs, resid = best
    area_am = float(amp * sigma * math.sqrt(2.0 * math.pi))
    total = crystalline_area + area_am
    doc = 100.0 * area_am / total if total > 0 else None
    return {
        "doc_percent": doc,
        "reason": None,
        "area_crystalline": crystalline_area,
        "area_amorphous": area_am,
        "halo_center_deg": mu,
        "halo_sigma_deg": sigma,
        "halo_fwhm_deg": float(2.3548 * sigma),
        "halo_amplitude": amp,
        "background_coefficients": [float(c) for c in bg_coeffs],
        "residual_rms": float(np.sqrt(np.mean(resid ** 2))),
        "range_deg": [float(xr.min()), float(xr.max())],
        "formula": "DOC = A_ам / (A_кр + A_ам) · 100 %",
        "model": "I(2θ) = кристаллический вклад + гауссово гало + полином фона",
    }
