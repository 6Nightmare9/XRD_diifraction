"""Оценка кандидатов по пробной подгонке (контракт §6).

Решение о фазе принимается НЕ по одному score совпадения линий, а по
улучшению совместной подгонки: для каждого кандидата выполняется пробная
подгонка набора «активные фазы + кандидат» при одинаковых маске, диапазоне
2θ, модели фона, спектре излучения и схеме весов. Сравниваются:

* ΔRwp — улучшение взвешенного профильного R-фактора (в п.п.);
* новые объяснённые пики — сколько наблюдаемых пиков объяснил кандидат и
  не объясняли активные фазы;
* эксклюзивные совпадения — совпадения, не занятые активными фазами.

Движков два:

* команда rank ядра C++ — используется, если бинарник собран и поддерживает
  эту команду;
* эталонный расчёт на Python — те же правила, что и в ядре.

Использованный движок возвращается вместе с результатом: интерфейс
показывает его пользователю.
"""

from __future__ import annotations

import json
import os
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

import numpy as np

#: Порог улучшения Rwp (п.п.) — как в ядре C++.
MIN_DELTA_RWP_PERCENT_POINTS = 1.0
#: Минимальное число уникальных (эксклюзивных) совпадений.
MIN_EXCLUSIVE_MATCHES = 2
#: Допуск сопоставления линии с пиком, ° 2θ.
MATCH_TOLERANCE_DEG = 0.06
#: Минимальная дистанция между соседними пиками, ° 2θ.
MIN_PEAK_DISTANCE_DEG = 0.3
#: Окно скользящей медианы для оценки фона, ° 2θ.
BASELINE_WINDOW_DEG = 0.5

#: Куда искать исполняемый файл ядра (относительно корня пакета).
CORE_BINARY_PATHS = ("core/bin/xrd-core", "core/build/xrd-core")
#: Переменная окружения с явным путём к ядру.
CORE_BINARY_ENV = "XRD_CORE_BIN"

ENGINE_CORE = "xrd-core rank"
ENGINE_PYTHON = "эталон Python"

_core_binary_cache: tuple[Path | None, bool] | None = None


@dataclass
class RankedCandidate:
    """Оценка кандидата по пробной подгонке (контракт §6)."""

    phase_id: str
    decision: str = "ambiguous"
    decision_reason: str = ""
    status: str = "evaluated"
    exclusion_reason: str | None = None
    rwp_before: float | None = None
    rwp_after: float | None = None
    delta_rwp: float | None = None
    delta_rwp_percent_points: float | None = None
    n_newly_explained: int = 0
    n_matched: int = 0
    n_exclusive: int = 0
    unmatched_ref: list[dict] = field(default_factory=list)
    unmatched_obs: list[dict] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        """Представление в формате контракта §6."""
        return {
            "phase_id": self.phase_id,
            "decision": self.decision,
            "decision_reason": self.decision_reason,
            "status": self.status,
            "exclusion_reason": self.exclusion_reason,
            "trial": {
                "rwp_before": self.rwp_before,
                "rwp_after": self.rwp_after,
                "delta_rwp": self.delta_rwp,
                "delta_rwp_percent_points": self.delta_rwp_percent_points,
                "n_newly_explained": self.n_newly_explained,
                "n_matched": self.n_matched,
                "n_exclusive": self.n_exclusive,
            },
            "unmatched_ref": list(self.unmatched_ref),
            "unmatched_obs": list(self.unmatched_obs),
        }


# ---------------------------------------------------------------------------
# Поиск ядра C++
# ---------------------------------------------------------------------------


def _supports_rank(binary: Path) -> bool:
    """Проверяет, что бинарник ядра умеет команду rank."""
    try:
        proc = subprocess.run([str(binary), "rank"], capture_output=True,
                              text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return False
    text = (proc.stdout or "") + (proc.stderr or "")
    return "--candidates" in text


def find_core_binary(root: Path | None = None) -> Path | None:
    """Ищет собранное ядро, поддерживающее команду rank.

    Проверяются: переменная окружения XRD_CORE_BIN, затем
    core/bin/xrd-core и core/build/xrd-core в корне пакета.
    """
    global _core_binary_cache
    if _core_binary_cache is not None:
        return _core_binary_cache[0]
    candidates: list[Path] = []
    env = os.environ.get(CORE_BINARY_ENV, "").strip()
    if env:
        candidates.append(Path(env))
    base = Path(root) if root else Path(__file__).resolve().parents[1]
    for relative in CORE_BINARY_PATHS:
        candidates.append(base / relative)
    found: Path | None = None
    for path in candidates:
        try:
            if path.is_file() and os.access(path, os.X_OK) and _supports_rank(path):
                found = path
                break
        except OSError:  # pragma: no cover - битый путь
            continue
    _core_binary_cache = (found, True)
    return found


def reset_core_binary_cache() -> None:
    """Сбрасывает запомненный результат поиска ядра (для тестов)."""
    global _core_binary_cache
    _core_binary_cache = None


# ---------------------------------------------------------------------------
# Модели фаз для ядра C++
# ---------------------------------------------------------------------------


def phase_model_to_cpp(phase: dict) -> dict:
    """Модель фазы (Python) → формат контракта §4 для ядра C++."""
    cell = phase.get("cell") or {}
    a = float(cell.get("a", 1.0) or 1.0)
    item = {
        "phase_id": str(phase.get("phase_id", "phase")),
        "name": str(phase.get("name", "")),
        "source": str(phase.get("source", "user")),
        "system": str(phase.get("crystal_system", "cubic")).lower(),
        "cell": {
            "a": a,
            "b": float(cell.get("b", a) or a),
            "c": float(cell.get("c", a) or a),
            "alpha": float(cell.get("alpha", 90.0) or 90.0),
            "beta": float(cell.get("beta", 90.0) or 90.0),
            "gamma": float(cell.get("gamma", 90.0) or 90.0),
        },
        "hkl": [[int(v) for v in h] for h in (phase.get("hkl") or [])],
        "reference_intensities": [float(v) for v in
                                  (phase.get("reference_intensities") or [])],
    }
    rir = phase.get("rir")
    if isinstance(rir, dict):
        rir = rir.get("value")
    if rir is not None:
        try:
            item["rir"] = {"value": float(rir)}
        except (TypeError, ValueError):
            pass
    return item


# ---------------------------------------------------------------------------
# Эталонный расчёт на Python (те же правила, что и в ядре)
# ---------------------------------------------------------------------------


def _estimate_noise_level(y: np.ndarray) -> float:
    """Устойчивая оценка шума по первым разностям (MAD)."""
    if y.size < 3:
        return 0.0
    diffs = np.diff(y)
    median = float(np.median(diffs))
    mad = float(np.median(np.abs(diffs - median)))
    return 1.4826 * mad / np.sqrt(2.0)


def _rolling_median(y: np.ndarray, half_window: int) -> np.ndarray:
    """Скользящая медиана — устойчивая оценка фона."""
    n = y.size
    out = np.zeros(n, dtype=float)
    for i in range(n):
        lo = max(0, i - half_window)
        hi = min(n, i + half_window + 1)
        out[i] = float(np.median(y[lo:hi]))
    return out


def detect_observed_peaks(
    x: np.ndarray,
    y: np.ndarray,
    noise: float,
    min_distance_deg: float = MIN_PEAK_DISTANCE_DEG,
) -> list[tuple[float, float]]:
    """Наблюдаемые пики над скользящей медианой (правила ядра C++)."""
    n = y.size
    if n < 5:
        return []
    step = 0.01
    if n > 1:
        steps = np.diff(x)
        step = float(np.median(steps)) if steps.size else 0.01
        if step <= 0.0:
            step = 0.01
    half_window = max(3, int(round(BASELINE_WINDOW_DEG / step)))
    baseline = _rolling_median(y, half_window)
    signal = y - baseline
    threshold = 4.0 * noise
    peaks: list[tuple[float, float]] = []
    for i in range(2, n - 2):
        if not (signal[i] >= signal[i - 1] and signal[i] > signal[i + 1]):
            continue
        if signal[i] <= threshold:
            continue
        left_min = signal[i]
        right_min = signal[i]
        j = i - 1
        while j >= 0:
            left_min = min(left_min, signal[j])
            if signal[j] <= 0.0:
                break
            j -= 1
        j = i + 1
        while j < n:
            right_min = min(right_min, signal[j])
            if signal[j] <= 0.0:
                break
            j += 1
        prominence = signal[i] - max(left_min, right_min)
        if prominence <= threshold:
            continue
        peaks.append((float(x[i]), float(signal[i])))
    merged: list[tuple[float, float]] = []
    for two_theta, intensity in peaks:
        if merged and two_theta - merged[-1][0] < min_distance_deg:
            if intensity > merged[-1][1]:
                merged[-1] = (two_theta, intensity)
            continue
        merged.append((two_theta, intensity))
    return merged


def _phase_lines(phase: dict, spectrum: Sequence[dict]) -> list[dict]:
    """Эталонные линии фазы: одна запись на hkl, позиции — по спектру."""
    from .crystal import d_spacing, two_theta_bragg

    cell = phase.get("cell") or {}
    system = str(phase.get("crystal_system", "cubic")).lower()
    hkl_list = phase.get("hkl") or []
    intensities = phase.get("reference_intensities") or []
    lines: list[dict] = []
    for index, hkl in enumerate(hkl_list):
        d = d_spacing(system, cell, tuple(int(v) for v in hkl))
        if not np.isfinite(d) or d <= 0:
            continue
        positions = []
        for comp in spectrum:
            two_theta = two_theta_bragg(d, float(comp["wavelength_A"]))
            if two_theta is None:
                continue
            positions.append(float(two_theta))
        if not positions:
            continue
        rel = 1.0
        if index < len(intensities):
            rel = float(intensities[index])
        lines.append({
            "hkl": [int(v) for v in hkl],
            "two_thetas": positions,
            "rel_intensity": rel,
        })
    return lines


def _match_peak(peaks: Sequence[tuple[float, float]], line: dict) -> int:
    """Индекс ближайшего наблюдаемого пика к линии эталона (или -1)."""
    best = -1
    best_distance = 0.0
    for two_theta in line["two_thetas"]:
        for index, (peak_two_theta, _intensity) in enumerate(peaks):
            distance = abs(peak_two_theta - two_theta)
            if distance <= MATCH_TOLERANCE_DEG and (best < 0 or distance < best_distance):
                best = index
                best_distance = distance
    return best


def _fmt(value: float, digits: int = 2) -> str:
    return f"{value:.{digits}f}".replace(".", ",")


def rank_candidates_python(
    x: np.ndarray,
    y: np.ndarray,
    active: Sequence[dict],
    candidates: Sequence[dict],
    cfg: dict,
    spectrum: Sequence[dict],
    min_delta_rwp: float = MIN_DELTA_RWP_PERCENT_POINTS,
    min_exclusive: int = MIN_EXCLUSIVE_MATCHES,
) -> list[RankedCandidate]:
    """Эталонная оценка кандидатов на Python (правила ядра C++)."""
    from .refine import refine_pattern

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if not candidates:
        return []
    if x.size != y.size or x.size < 5:
        return []

    noise = _estimate_noise_level(y)
    peaks = detect_observed_peaks(x, y, noise)
    active_lines: list[dict] = []
    for phase in active:
        active_lines.extend(_phase_lines(phase, spectrum))
    active_explains = [False] * len(peaks)
    for line in active_lines:
        index = _match_peak(peaks, line)
        if index >= 0:
            active_explains[index] = True

    refine_cfg = dict(cfg)
    refine_cfg["refine"] = dict(cfg.get("refine", {}) or {})
    refine_cfg["refine"].setdefault("method", "le_bail")
    refine_cfg["refine"]["background"] = {"mode": "subtracted"}
    # веса равные — так же, как в команде rank ядра C++
    refine_cfg["refine"]["counts"] = False

    def fit_rwp(phases: Sequence[dict]) -> float | None:
        if not phases:
            return None
        result = refine_pattern(x, y, list(phases), refine_cfg, sigma=None)
        value = result["r_factors"].get("Rwp")
        return None if value is None else float(value)

    rwp_before = fit_rwp(active)
    if rwp_before is None:
        # базовая модель «только фон»: остаточный сигнал без кристаллической части
        rwp_before = 1.0

    out: list[RankedCandidate] = []
    for candidate in candidates:
        item = RankedCandidate(phase_id=str(candidate.get("phase_id", "")))
        item.rwp_before = rwp_before
        lines = _phase_lines(candidate, spectrum)
        x_min = float(x[0])
        x_max = float(x[-1])
        visible = [line for line in lines
                   if any(x_min <= tt <= x_max for tt in line["two_thetas"])]
        if not visible:
            item.status = "excluded"
            item.exclusion_reason = (
                "все отражения кандидата лежат вне измеряемого диапазона 2θ — "
                "сопоставление не выполнялось")
            item.decision = "rejected"
            item.decision_reason = item.exclusion_reason
            out.append(item)
            continue

        joint = list(active) + [candidate]
        rwp_after = fit_rwp(joint)
        item.rwp_after = rwp_after
        if rwp_after is None:
            item.status = "excluded"
            item.exclusion_reason = "пробная подгонка не удалась"
            item.decision = "rejected"
            item.decision_reason = item.exclusion_reason
            out.append(item)
            continue
        item.delta_rwp = rwp_before - rwp_after
        item.delta_rwp_percent_points = 100.0 * item.delta_rwp

        candidate_explains = [False] * len(peaks)
        max_rel = max((line["rel_intensity"] for line in visible), default=0.0)
        threshold = float(cfg.get("refine", {}).get("output_threshold", 0.2))
        for line in visible:
            index = _match_peak(peaks, line)
            if index < 0:
                if max_rel > 0.0 and line["rel_intensity"] / max_rel >= threshold:
                    item.unmatched_ref.append({
                        "hkl": line["hkl"],
                        "two_theta_deg": line["two_thetas"][0],
                        "intensity": line["rel_intensity"],
                    })
                continue
            item.n_matched += 1
            candidate_explains[index] = True
            if not active_explains[index]:
                item.n_exclusive += 1
        for index, (two_theta, intensity) in enumerate(peaks):
            if candidate_explains[index] and not active_explains[index]:
                item.n_newly_explained += 1
            if not candidate_explains[index] and not active_explains[index]:
                item.unmatched_obs.append({
                    "two_theta_deg": float(two_theta),
                    "intensity": float(intensity),
                })

        improvement = _fmt(item.delta_rwp_percent_points)
        limit = _fmt(min_delta_rwp)
        already_active = any(str(phase.get("phase_id")) == item.phase_id
                             for phase in active)
        if already_active:
            item.decision = "active"
            item.decision_reason = (
                "фаза уже включена в активный набор — повторная оценка не проводилась")
        elif item.delta_rwp_percent_points < 0.0:
            item.decision = "rejected"
            item.decision_reason = (
                f"совместная подгонка ухудшила Rwp на {improvement} п.п. — "
                "кандидат не подтверждается")
        elif item.delta_rwp_percent_points < min_delta_rwp:
            item.decision = "ambiguous"
            item.decision_reason = (
                f"улучшение {improvement} п.п. ниже порога {limit} п.п.")
        elif item.n_exclusive < min_exclusive:
            item.decision = "ambiguous"
            item.decision_reason = (
                f"улучшение {improvement} п.п. получено перераспределением площади "
                f"перекрывающихся линий: уникальных совпадений {item.n_exclusive} "
                f"(минимум {min_exclusive})")
        else:
            item.decision = "recommended"
            item.decision_reason = (
                f"улучшение {improvement} п.п. выше порога {limit} п.п.; "
                f"уникальных совпадений {item.n_exclusive}, "
                f"вновь объяснённых пиков {item.n_newly_explained}")
        out.append(item)

    out.sort(key=lambda item: (item.delta_rwp_percent_points
                               if item.delta_rwp_percent_points is not None
                               else float("-inf")), reverse=True)
    return out


# ---------------------------------------------------------------------------
# Оценка ядром C++
# ---------------------------------------------------------------------------


def _write_profile(path: Path, x: np.ndarray, y: np.ndarray) -> None:
    lines = [f"{float(a):.6f} {float(b):.6f}" for a, b in zip(x, y)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def rank_candidates_core(
    binary: Path,
    x: np.ndarray,
    y: np.ndarray,
    active: Sequence[dict],
    candidates: Sequence[dict],
    work_dir: Path,
    cfg: dict,
    min_delta_rwp: float = MIN_DELTA_RWP_PERCENT_POINTS,
    min_exclusive: int = MIN_EXCLUSIVE_MATCHES,
) -> list[RankedCandidate]:
    """Оценка кандидатов ядром C++ (команда rank)."""
    work_dir.mkdir(parents=True, exist_ok=True)
    profile_path = work_dir / "rank_profile.xy"
    candidates_path = work_dir / "rank_candidates.json"
    active_path = work_dir / "rank_active.json"
    out_path = work_dir / "rank_result.json"
    _write_profile(profile_path, np.asarray(x, float), np.asarray(y, float))
    candidates_path.write_text(
        json.dumps({"phases": [phase_model_to_cpp(p) for p in candidates]},
                   ensure_ascii=False, indent=2),
        encoding="utf-8")
    if active:
        active_path.write_text(
            json.dumps({"phases": [phase_model_to_cpp(p) for p in active]},
                       ensure_ascii=False, indent=2),
            encoding="utf-8")
    refine_cfg = cfg.get("refine", {}) or {}
    width_cfg = refine_cfg.get("width", {}) or {}
    profile_cfg = refine_cfg.get("profile", {}) or {}
    args = [str(binary), "rank", "--input", str(profile_path),
            "--candidates", str(candidates_path),
            "--min-delta-rwp", str(min_delta_rwp),
            "--min-exclusive", str(min_exclusive),
            "--method", str(refine_cfg.get("method", "le_bail")),
            "--profile-model", str(profile_cfg.get("model", "pseudo_voigt")),
            "--width-model", str(width_cfg.get("model", "constant_fwhm")),
            "--fwhm", str(float(width_cfg.get("fwhm_deg", 0.15))),
            "--mixing", str(float(profile_cfg.get("mixing", 0.5))),
            "--background-mode", "subtracted",
            "--weights", "unit",
            "--out", str(out_path)]
    if active:
        args += ["--active", str(active_path)]
    proc = subprocess.run(args, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"ядро вернуло код {proc.returncode}: {(proc.stderr or '').strip()[:400]}")
    payload = json.loads(out_path.read_text(encoding="utf-8"))
    out: list[RankedCandidate] = []
    for item in payload.get("candidates") or []:
        trial = item.get("trial") or {}
        out.append(RankedCandidate(
            phase_id=str(item.get("phase_id", "")),
            decision=str(item.get("decision", "ambiguous")),
            decision_reason=str(item.get("decision_reason", "")),
            status=str(item.get("status", "evaluated")),
            exclusion_reason=item.get("exclusion_reason"),
            rwp_before=trial.get("rwp_before"),
            rwp_after=trial.get("rwp_after"),
            delta_rwp=trial.get("delta_rwp"),
            delta_rwp_percent_points=trial.get("delta_rwp_percent_points"),
            n_newly_explained=int(trial.get("n_newly_explained") or 0),
            n_matched=int(trial.get("n_matched") or 0),
            n_exclusive=int(trial.get("n_exclusive") or 0),
            unmatched_ref=list(item.get("unmatched_ref") or []),
            unmatched_obs=list(item.get("unmatched_obs") or []),
        ))
    return out


def rank_candidates(
    x: np.ndarray,
    y: np.ndarray,
    active: Sequence[dict],
    candidates: Sequence[dict],
    cfg: dict,
    spectrum: Sequence[dict],
    work_dir: Path | str | None = None,
    min_delta_rwp: float = MIN_DELTA_RWP_PERCENT_POINTS,
    min_exclusive: int = MIN_EXCLUSIVE_MATCHES,
    binary: Path | None = None,
) -> dict:
    """Оценивает кандидатов и возвращает результат с указанием движка.

    Возвращает словарь: engine (название движка), candidates (список
    RankedCandidate) и engine_note (пояснение для интерфейса).
    """
    work = Path(work_dir) if work_dir else Path(
        os.environ.get("TMPDIR", ".")) / "xrdtoolkit-rank"
    core = binary if binary is not None else find_core_binary()
    if core is not None:
        try:
            ranked = rank_candidates_core(
                core, np.asarray(x, float), np.asarray(y, float),
                active, candidates, work, cfg, min_delta_rwp, min_exclusive)
            return {
                "engine": ENGINE_CORE,
                "engine_note": f"оценка выполнена ядром C++ ({core.name}), команда rank",
                "candidates": ranked,
            }
        except (OSError, RuntimeError, ValueError) as error:
            note = f"ядро C++ недоступно для оценки ({error}) — расчёт выполнен на Python"
    else:
        note = ("исполняемый файл ядра C++ не найден — расчёт выполнен эталонным "
                "способом на Python")
    ranked = rank_candidates_python(
        np.asarray(x, float), np.asarray(y, float), active, candidates, cfg,
        spectrum, min_delta_rwp, min_exclusive)
    return {
        "engine": ENGINE_PYTHON,
        "engine_note": note,
        "candidates": ranked,
    }
