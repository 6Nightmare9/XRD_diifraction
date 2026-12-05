"""Расчётное ядро конвейера: подготовка профиля, уточнение, анализ.

Один и тот же код используют и три CLI (`xrd-preprocess`, `xrd-refine`,
`xrd-analyze`), и графический интерфейс — поэтому результаты GUI и CLI
совпадают при одном и том же конфиге.

Каждая функция принимает готовую (уже сведённую) конфигурацию, записывает
результаты в каталог образца и возвращает краткую сводку.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from . import SCHEMA_VERSION, __version__
from .background import METHOD_INFO, background_quality, compute_background
from .crystal import d_spacing, two_theta_bragg
from .database import filter_phases, load_reference_db, phase_to_model
from .io_profiles import crop_profile, describe_grid, read_profile
# matplotlib импортируется сразу: графики строятся в фоновом потоке, а
# импорт matplotlib.pyplot в этом потоке вместе с циклом событий Tk приводит
# к аварийному завершению (объекты Tk удаляются не в том потоке)
from .plots import plot_analysis, plot_jana_difference, plot_peaks, plot_profile, plot_refinement
from .refine import phase_report, reflections_table, refine_pattern
from .signal import (
    PEAK_COLUMNS,
    detect_peaks,
    estimate_noise_gain,
    signal_statistics,
    smooth_signal,
)
from .utils import run_metadata, utc_now_iso, write_csv, write_json

REFLECTION_COLUMNS = [
    "phase_id", "h", "k", "l", "two_theta_calc_deg", "d_A",
    "intensity_integrated", "fwhm_deg", "overlap_group",
    "intensity_status", "group_intensity_total", "group_relative_intensity",
    "multiplicity", "below_output_threshold",
    # спектр излучения отражения (контракт §1): новые колонки — в конце,
    # прежние названия и порядок не меняются
    "wavelength_A", "n_components", "component_two_theta_deg", "component_weights",
]

PHASE_COLUMNS = [
    "phase_id", "name", "source",
    "w_percent", "quant_method", "quant_status", "quant_reason",
    "scale", "rir",
    "score", "n_matched", "n_exclusive_lines",
    "cell_source", "cell_status", "cell_reason",
    "a", "b", "c", "alpha", "beta", "gamma", "volume_A3",
    "size_nm", "size_method", "size_reason",
    "strain", "strain_method", "strain_reason",
    "doc_percent", "notes",
]

MATCHED_COLUMNS = [
    "phase_id", "obs_two_theta_deg", "ref_two_theta_deg", "delta_deg",
    "h", "k", "l", "d_A", "obs_intensity", "obs_area", "ref_intensity",
    "exclusive", "used_for_scale",
]


# ---------------------------------------------------------------------------
# Подготовка профиля
# ---------------------------------------------------------------------------

def run_preprocess(
    source: Path,
    out_dir: Path,
    cfg: dict,
    plot: bool = False,
) -> dict:
    """Обрезка, вычитание фона, сглаживание, поиск пиков.

    Возвращает сводку: пути к файлам, число пиков, предупреждения.
    """
    pcfg = cfg.get("preprocess", {}) or {}
    two_theta_min = float(pcfg.get("two_theta_min_deg", 10.0))
    two_theta_max = float(pcfg.get("two_theta_max_deg", 80.0))
    warnings: list[str] = []

    data = read_profile(Path(source))
    x, y, sigma = crop_profile(
        data["x"], data["y"], data["sigma"], two_theta_min, two_theta_max,
        min_points=int(pcfg.get("min_points", 50)),
    )
    grid = describe_grid(x)
    if not grid["uniform"]:
        warnings.append(
            "сетка 2θ неравномерна: измерение ширины пиков и сглаживание "
            "Savitzky–Golay выполнены в координатах индексов, а не углов"
        )

    bg_cfg = pcfg.get("background", {}) or {}
    method = str(bg_cfg.get("method", "polynomial")).lower()
    background, bg_warnings = compute_background(x, y, method, bg_cfg)
    warnings.extend(bg_warnings)

    corrected = y - background
    detection, smooth_warnings = smooth_signal(
        x, corrected, pcfg.get("smoothing", {}) or {}, uniform=grid["uniform"]
    )
    warnings.extend(smooth_warnings)

    wavelength = float(cfg.get("wavelength_A", 1.5406))
    peaks = detect_peaks(
        x, detection, y, background,
        pcfg.get("peaks", {}) or {},
        wavelength_A=wavelength,
        snr_cfg=pcfg.get("snr", {}),
    )

    target = Path(out_dir)
    target.mkdir(parents=True, exist_ok=True)
    from .io_profiles import write_profile_csv

    write_profile_csv(
        target / "profile.csv", x, y, sigma,
        extra_columns={
            "background": background,
            "intensity_corrected": corrected,
            "intensity_detection": detection,
        },
    )
    write_csv(target / "peaks.csv", PEAK_COLUMNS, peaks)

    if plot:
        plot_profile(
            target / "profile_background.png", x, y, background, corrected,
            title=f"{target.name}: профиль и фон ({method})",
        )
        plot_peaks(
            target / "peaks.png", x, detection, peaks,
            title=f"{target.name}: найденные пики ({len(peaks)})",
        )

    meta = run_metadata(
        "xrd-preprocess",
        source_files=[Path(source)],
        config={"preprocess": pcfg, "wavelength_A": wavelength},
        wavelength_A=wavelength,
        wavelength_source=cfg.get("wavelength_source"),
        status="ok",
        warnings=warnings,
        extra={
            "sample_id": target.name,
            "background_method": method,
            "background_info": METHOD_INFO.get(method, {}),
            "background_quality": background_quality(x, y, background),
            "grid": grid,
            "signal_raw": signal_statistics(x, y),
            "signal_corrected": signal_statistics(x, corrected),
            "signal_detection": signal_statistics(x, detection),
            "n_peaks": len(peaks),
            "peaks": peaks,
            "two_theta_range_deg": [two_theta_min, two_theta_max],
        },
    )
    write_json(target / "preprocess.json", meta)
    return {
        "status": "ok",
        "n_peaks": len(peaks),
        "warnings": warnings,
        "files": {
            "profile_csv": str(target / "profile.csv"),
            "peaks_csv": str(target / "peaks.csv"),
            "preprocess_json": str(target / "preprocess.json"),
            "profile_png": str(target / "profile_background.png") if plot else None,
            "peaks_png": str(target / "peaks.png") if plot else None,
        },
        "background_method": method,
        "two_theta_range_deg": [two_theta_min, two_theta_max],
    }


# ---------------------------------------------------------------------------
# Полнопрофильное уточнение
# ---------------------------------------------------------------------------

def load_phase_model(path: Path) -> list[dict]:
    """Читает модель фаз: ключ ``phases`` (модель) или ``candidates`` (candidates.json)."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if isinstance(data, list):
        phases = data
    elif isinstance(data, dict):
        phases = data.get("phases") or data.get("candidates") or []
    else:
        phases = []
    if not phases:
        raise ValueError(f"в файле моделей {path} нет ни одной фазы")
    return phases


def _read_profile_csv(path: Path) -> dict:
    """Читает профиль xrd-preprocess со всеми сигналами.

    Возвращает сырой сигнал, сигнал с вычтенным фоном и сглаженный сигнал
    детекции — уточнение выбирает, какой из них использовать.
    """
    with Path(path).open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError(f"{path}: пустой профиль")
    x = np.array([float(r["two_theta_deg"]) for r in rows])

    def column(name: str) -> np.ndarray | None:
        if rows[0].get(name) in (None, ""):
            return None
        return np.array([float(r[name] or 0.0) for r in rows])

    raw = column("intensity_raw")
    corrected = column("intensity_corrected")
    if corrected is None:
        corrected = raw
    smoothed = column("intensity_detection")
    sigma = column("intensity_sigma")
    background = column("background")
    return {
        "x": x,
        "y": corrected,
        "raw": raw,
        "corrected": corrected,
        "smoothed": smoothed,
        "sigma": sigma,
        "background": background,
    }


def _input_note(input_kind: str, noise_gain: float, sigma_available: bool,
                weights_scheme: str | None) -> str:
    """Пояснение к блоку ``input`` отчёта уточнения.

    Отдельно разбираются три случая: есть столбец σ, σ отсутствует, но данные
    помечены как счётчики, и статистических весов нет вовсе.
    """
    if input_kind != "smoothed":
        return ("уточнение выполнено по профилю с вычтенным фоном без сглаживания; "
                "разность отсчётов определяется шумом исходного сигнала")
    if sigma_available:
        return ("уточнение выполнено по сглаженному профилю: неопределённости "
                f"интенсивностей пересчитаны в {noise_gain:.3f} от исходных "
                "(шум сглаженного сигнала меньше шума исходного)")
    if weights_scheme == "poisson_from_counts":
        return ("уточнение выполнено по сглаженному профилю; столбца σ в данных нет, "
                "поэтому неопределённости восстановлены из статистики счёта "
                f"(веса 1/λ) и пересчитаны на подавление шума ×{noise_gain:.3f}")
    return ("уточнение выполнено по сглаженному профилю; столбца σ в данных нет, "
            "неопределённости пересчитывать не по чему — статистические величины "
            "(χ², χ²red, Rexp, GOF) недоступны, если данные не помечены как "
            "счётчики (refine.counts)")


def run_refine(
    source: Path,
    out_dir: Path,
    cfg: dict,
    phases_path: Path | None,
    plot: bool = False,
    kind: str = "profile",
) -> dict:
    """Полнопрофильное разложение.

    ``kind='profile'`` — на входе каталог с profile.csv (результат
    xrd-preprocess); ``kind='raw'`` — на входе файл с исходными данными.
    """
    if not phases_path:
        raise ValueError(
            "не задана модель фаз: укажите JSON с фазами (--phases) либо "
            "candidates.json, полученный на этапе поиска фаз"
        )
    phases = load_phase_model(Path(phases_path))

    if kind == "raw":
        data = read_profile(Path(source))
        x, y, sigma = crop_profile(
            data["x"], data["y"], data["sigma"],
            float(cfg.get("preprocess", {}).get("two_theta_min_deg", 10.0)),
            float(cfg.get("preprocess", {}).get("two_theta_max_deg", 80.0)),
        )
        bg_cfg = cfg.get("refine", {}).get("background", {}) or {}
        background, _ = compute_background(
            x, y, bg_cfg.get("method", "polynomial"), bg_cfg)
        background_offset = None
        observed = y
        source_files = [Path(source)]
        input_kind = "raw"
        noise_gain = 1.0
        weights_source = None
    else:
        profile = _read_profile_csv(Path(source) / "profile.csv")
        x = profile["x"]
        sigma = profile["sigma"]
        background = None
        background_offset = profile["background"]
        source_files = [Path(source) / "profile.csv"]
        # Вход уточнения: по умолчанию — фон вычтен и сигнал сглажен, поэтому
        # разность в счётах определяется моделью, а не шумом пикселя.
        rcfg = cfg.get("refine", {}) or {}
        input_kind = str(rcfg.get("input", "smoothed")).lower()
        smoothed = profile["smoothed"]
        corrected = profile["corrected"]
        if input_kind == "smoothed" and smoothed is not None:
            observed = smoothed
        else:
            input_kind = "corrected"
            observed = corrected
        # Во сколько раз сглаживание подавило шум: оценивается по самим данным
        # и нужно независимо от того, есть ли в данных столбец σ.
        noise_gain = 1.0
        if input_kind == "smoothed" and smoothed is not None:
            noise_gain = estimate_noise_gain(corrected, smoothed)
            if sigma is not None:
                # неопределённости сглаженного сигнала меньше исходных
                sigma = sigma * noise_gain
        # статистика счёта всегда опирается на исходные (несглаженные) счётчики
        weights_source = corrected

    bg_cfg = cfg.setdefault("refine", {}).setdefault("background", {})
    mode = str(bg_cfg.get("mode", "auto")).lower()
    if mode == "model" and kind != "raw":
        mode = "residual"
        bg_cfg["mode"] = mode

    result = refine_pattern(x, observed, phases, cfg, sigma=sigma,
                            background=background, background_offset=background_offset,
                            weights_source=weights_source, noise_gain=noise_gain)

    target = Path(out_dir)
    target.mkdir(parents=True, exist_ok=True)
    rows = reflections_table(
        result, result["phase_specs"],
        output_threshold=float(cfg.get("refine", {}).get("output_threshold", 0.2)),
    )
    write_csv(target / "reflections.csv", REFLECTION_COLUMNS, rows)

    model = result["model"]
    background_vec = result.get("background_model")
    if background_vec is None:
        background_vec = result["engine"].background
    background_vec = np.asarray(background_vec, dtype=float)
    fit_rows = []
    for i in range(len(x)):
        fit_rows.append({
            "two_theta_deg": float(x[i]),
            "intensity_observed": float(observed[i]),
            "background": float(background_vec[i]),
            "intensity_crystal": float(model[i] - background_vec[i]),
            "intensity_calculated": float(model[i]),
            "residual": float(observed[i] - model[i]),
        })
    write_csv(
        target / "fit.csv",
        ["two_theta_deg", "intensity_observed", "background",
         "intensity_crystal", "intensity_calculated", "residual"],
        fit_rows,
    )

    # журнал итераций уточнения
    history = result.get("iterations") or []
    write_csv(
        target / "iterations.csv",
        ["iteration", "objective_chi2", "rwp", "delta_objective", "parameters"],
        history,
    )

    if plot:
        smoothing_points = int(cfg.get("refine", {}).get("plot_smoothing_points", 21))
        plot_refinement(
            target / "refinement.png", x, observed, model, observed - model, rows,
            phase_ids=[p.phase_id for p in result["phase_specs"]],
            title=f"{target.name}: {result['method']}, Rwp={result['r_factors']['Rwp']:.4f}",
            smoothing_points=smoothing_points,
        )
        plot_jana_difference(
            target / "refinement_jana.png", x, observed, model,
            reflections=rows,
            phase_ids=[p.phase_id for p in result["phase_specs"]],
            title=f"{target.name}: разностная кривая ΔI = Iнабл − Iрасч",
            smoothing_points=smoothing_points,
        )

    engine = result["engine"]
    meta = run_metadata(
        "xrd-refine",
        source_files=source_files,
        config=cfg,
        wavelength_A=float(cfg.get("wavelength_A", 1.5406)),
        wavelength_source=cfg.get("wavelength_source"),
        status="ok" if result["converged"] else "warning",
        warnings=result["warnings"],
        extra={
            "sample_id": target.name,
            "method": result["method"],
            # спектр излучения (контракт §1): одна компонента — одночастотный
            # режим, две — дублет
            "wavelength_spectrum": result.get("spectrum"),
            "profile_model": result["profile_model"],
            "background_mode": result["background_mode"],
            "converged": result["converged"],
            "input": {
                "kind": input_kind,
                "column": {
                    "smoothed": "intensity_detection (фон вычтен и сигнал сглажен)",
                    "corrected": "intensity_corrected (фон вычтен)",
                    "raw": "исходный сигнал",
                }.get(input_kind, input_kind),
                "noise_gain": noise_gain,
                "sigma_available": sigma is not None,
                "sigma_rescaled": bool(noise_gain != 1.0 and sigma is not None),
                "weights_scheme": result["r_factors"].get("weights_scheme"),
                "note": _input_note(input_kind, noise_gain, sigma is not None,
                                    result["r_factors"].get("weights_scheme")),
            },
            "refinement_status": result["status"],
            "message": result["message"],
            "n_iterations": result["n_iterations"],
            "n_function_evaluations": result.get("n_function_evaluations"),
            "objective_chi2": result.get("objective_chi2"),
            "iterations_recorded": len(history),
            "stop_reason": result.get("stop_reason"),
            "phases": phase_report(result, result["phase_specs"]),
            "parameters": result["parameters"],
            "parameters_at_bounds": result["parameters_at_bounds"],
            "r_factors": result["r_factors"],
            "n_observations": result["n_observations"],
            "n_independent_parameters": result["n_independent_parameters"],
            "weights_scheme": result["weights_scheme"],
            "zero_shift_deg": result["zero_shift_deg"],
            "overlap_groups": result["groups"],
            "reflections": rows,
            "model_background": (
                "фон рассчитан на этапе xrd-preprocess и вычтен"
                if result["background_mode"] == "subtracted"
                else "фон рассчитан внутри уточнения и включён в расчётный профиль"
            ),
        },
    )
    write_json(target / "refinement.json", meta)
    return {
        "status": "ok" if result["converged"] else "warning",
        "method": result["method"],
        "converged": result["converged"],
        "refinement_status": result["status"],
        "message": result["message"],
        "n_iterations": result["n_iterations"],
        "stop_reason": result.get("stop_reason"),
        "r_factors": result["r_factors"],
        "phases": phase_report(result, result["phase_specs"]),
        "warnings": result["warnings"],
        "files": {
            "refinement_json": str(target / "refinement.json"),
            "reflections_csv": str(target / "reflections.csv"),
            "fit_csv": str(target / "fit.csv"),
            "iterations_csv": str(target / "iterations.csv"),
            "refinement_png": str(target / "refinement.png") if plot else None,
            "jana_png": str(target / "refinement_jana.png") if plot else None,
        },
    }


# ---------------------------------------------------------------------------
# Поиск фаз и анализ
# ---------------------------------------------------------------------------

def default_cell_refine(phase) -> dict:
    """Границы уточнения ячейки вокруг эталонных значений (±3 %)."""
    out = {}
    for name in ("a", "b", "c", "alpha", "beta", "gamma"):
        value = phase.cell.get(name)
        if value is None:
            continue
        out[name] = {
            "refine": True,
            "min": float(value) * 0.97,
            "max": float(value) * 1.03,
        }
    return out


def _read_csv(path: Path) -> list[dict]:
    with Path(path).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _load_refinement(path: Path | None, sample_id: str) -> dict | None:
    """Загружает refinement.json: файл — общий для всех образцов, каталог — по id."""
    if path is None:
        return None
    path = Path(path)
    if path.is_file():
        data = json.loads(path.read_text(encoding="utf-8"))
        data["__path__"] = str(path.parent)
        return data
    candidate = path / sample_id / "refinement.json"
    if candidate.exists():
        data = json.loads(candidate.read_text(encoding="utf-8"))
        data["__path__"] = str(candidate.parent)
        return data
    return None


def _areas_by_key(refinement: dict | None) -> dict:
    out = {}
    if not refinement:
        return out
    for row in refinement.get("reflections", []):
        key = (row.get("phase_id"), int(row.get("h", 0)),
               int(row.get("k", 0)), int(row.get("l", 0)))
        value = row.get("intensity_integrated")
        if value is None:
            value = row.get("group_intensity_total")
        if value is not None:
            out[key] = float(value)
    return out


def _scherrer_for_phase(reflections, wavelength, acfg) -> dict:
    sch_cfg = acfg.get("scherrer", {}) or {}
    usable = [
        r for r in reflections
        if r.get("fwhm_deg") and r.get("two_theta_calc_deg")
        and np.isfinite(float(r["fwhm_deg"])) and float(r["fwhm_deg"]) > 0
    ]
    if not usable:
        return {
            "value": None, "unit": "nm", "method": "scherrer",
            "reason": "нет доступных измеренных ширин линий для оценки размера",
            "per_line": [],
        }
    results = []
    for refl in usable:
        res = _scherrer_size(
            float(refl["two_theta_calc_deg"]), float(refl["fwhm_deg"]), wavelength,
            K=float(sch_cfg.get("K", 0.9)),
            instrument_model=str(sch_cfg.get("instrument", {}).get("model", "none")),
            instrument_params=sch_cfg.get("instrument", {}),
        )
        results.append({"two_theta_calc_deg": refl["two_theta_calc_deg"], **res})
    valid = [r for r in results if r.get("value") is not None]
    if not valid:
        return {
            "value": None, "unit": "nm", "method": "scherrer",
            "reason": results[0].get("reason"), "per_line": results,
        }
    best = min(valid, key=lambda r: r["two_theta_calc_deg"])
    return {
        "value": best["value"], "unit": "nm", "method": "scherrer",
        "reason": best.get("reason"),
        "selected_line_two_theta_deg": best["two_theta_calc_deg"],
        "per_line": results,
    }


def _scherrer_size(*args, **kwargs):
    from .analyze import scherrer_size

    return scherrer_size(*args, **kwargs)


def _compute_doc(sample_dir: Path, refinement, acfg) -> dict:
    """Доля аморфной фазы: разделение модели на кристаллическую часть, гало и фон."""
    from .analyze import amorphous_doc

    if not refinement:
        return {
            "doc_percent": None,
            "reason": "оценка DOC требует результатов уточнения (--refinement)",
        }
    base = Path(refinement.get("__path__", ""))
    fit_path = base / "fit.csv"
    profile_path = Path(sample_dir) / "profile.csv"
    if not fit_path.exists() or not profile_path.exists():
        return {
            "doc_percent": None,
            "reason": "не найдены fit.csv и profile.csv для вычисления остатка",
        }
    fit_rows = _read_csv(fit_path)
    profile_rows = _read_csv(profile_path)
    n = min(len(fit_rows), len(profile_rows))
    x = np.array([float(r["two_theta_deg"]) for r in fit_rows[:n]])
    observed_raw = np.array([float(r["intensity_raw"]) for r in profile_rows[:n]])
    calculated = np.array([float(r["intensity_calculated"]) for r in fit_rows[:n]])
    background = np.array([float(r.get("background") or 0.0) for r in fit_rows[:n]])
    crystalline = calculated - background
    doc_cfg = acfg.get("doc", {}) or {}
    rng = doc_cfg.get("range_deg")
    range_deg = (float(rng[0]), float(rng[1])) if rng else None
    center = doc_cfg.get("halo_center_deg")
    center_range = (float(center) - 15.0, float(center) + 15.0) if center else None
    return amorphous_doc(
        x, observed_raw, crystalline,
        halo_fwhm_deg=float(doc_cfg.get("halo_fwhm_deg", 12.0)),
        range_deg=range_deg,
        background_degree=int(doc_cfg.get("background_degree", 3)),
        center_range_deg=center_range,
    )


def run_analyze(
    sample_dir: Path,
    out_dir: Path,
    cfg: dict,
    database: Path | None = None,
    refinement: Path | None = None,
    identify_only: bool = False,
    plot: bool = False,
    sample_id: str | None = None,
    pinned_phases: Sequence[str] | None = None,
) -> dict:
    """Поиск фаз и анализ результатов одного образца.

    Параметр pinned_phases — фазы, которые обязаны попасть в итоговый
    состав (добавлены пользователем в нативном окне); для них порог
    отбора по score не применяется.
    """
    from .analyze import (
        pin_phases,
        quantify,
        score_phase,
        select_phases,
        williamson_hall,
    )

    sample_dir = Path(sample_dir)
    acfg = cfg.setdefault("analyze", {})
    wavelength = float(cfg.get("wavelength_A", 1.5406))
    db_path = Path(database) if database else Path(acfg.get("database", "data/reference_db.csv"))
    if not db_path.is_absolute() and not db_path.exists():
        alt = Path.cwd() / db_path
        if alt.exists():
            db_path = alt
    phases_db = load_reference_db(db_path)

    elements = [e.strip() for e in (acfg.get("elements") or []) if e.strip()]
    wanted = [p.strip() for p in (acfg.get("candidates") or []) if p.strip()]
    candidates_db = filter_phases(
        phases_db, elements=elements or None, phase_ids=wanted or None)

    peaks_rows = _read_csv(sample_dir / "peaks.csv")
    peaks = [
        {
            "two_theta_deg": float(r["two_theta_deg"]),
            "intensity": float(r["intensity"]),
            "fwhm_deg": float(r["fwhm_deg"]) if r.get("fwhm_deg") else None,
        }
        for r in peaks_rows
    ]

    scored = [score_phase(phase, peaks, wavelength, cfg) for phase in candidates_db]
    accepted, alternatives = select_phases(scored, peaks, cfg)
    if pinned_phases:
        accepted = pin_phases(accepted, scored, pinned_phases)

    refinement_data = _load_refinement(refinement, sample_id or sample_dir.name)
    areas = _areas_by_key(refinement_data)

    for cand in accepted:
        for line in cand.matched:
            key = (line.phase_id, line.ref_hkl[0], line.ref_hkl[1], line.ref_hkl[2])
            if key in areas:
                line.obs_area = areas[key]

    measure_pref = str(acfg.get("quant", {}).get("measure", "auto")).lower()
    measure = "area" if (measure_pref == "area" or (measure_pref == "auto" and areas)) else "height"

    if identify_only:
        quant = {
            "mode": acfg.get("quant", {}).get("mode", "rir"),
            "measure": measure,
            "scale_fit": acfg.get("quant", {}).get("scale_fit", "least_squares"),
            "denominator": None,
            "denominator_definition": "сумма включённых кристаллических фаз",
            "rows": [
                {
                    "phase_id": cand.phase.phase_id, "name": cand.phase.name,
                    "w_percent": None, "status": "skipped",
                    "reason": "режим --identify-only: количественный анализ не выполнялся",
                    "scale": None, "rir": cand.phase.rir,
                    "method": acfg.get("quant", {}).get("mode", "rir"),
                }
                for cand in accepted
            ],
            "notes": ["количественный анализ пропущен (--identify-only)"],
            "complete": False,
        }
    else:
        quant = quantify(accepted, cfg, measure=measure)

    refined_cells = {}
    if refinement_data:
        for phase in refinement_data.get("phases", []):
            refined_cells[phase.get("phase_id")] = phase

    phase_rows = []
    analysis_phases = []
    matched_rows = []
    for cand in accepted:
        phase = cand.phase
        if phase.phase_id in refined_cells:
            rp = refined_cells[phase.phase_id]
            cell_info = {
                "cell": rp.get("cell"),
                "volume_A3": rp.get("volume_A3"),
                "source": "refinement",
                "status": "refined",
                "reason": None,
                "n_lines": rp.get("n_hkl"),
            }
        else:
            from .analyze import estimate_cell_from_matched

            cell_info = estimate_cell_from_matched(phase, cand.matched, wavelength)
        cell = cell_info.get("cell") or {}

        reflections_for_phase = []
        if refinement_data:
            for row in refinement_data.get("reflections", []):
                if row.get("phase_id") == phase.phase_id:
                    reflections_for_phase.append(row)
        if not reflections_for_phase:
            reflections_for_phase = [
                {
                    "two_theta_calc_deg": m.ref_two_theta_deg,
                    "fwhm_deg": peaks[m.obs_index].get("fwhm_deg"),
                    "hkl": list(m.ref_hkl),
                }
                for m in cand.matched
            ]
        sch = _scherrer_for_phase(reflections_for_phase, wavelength, acfg)
        wh = williamson_hall(
            reflections_for_phase, wavelength,
            K=float(acfg.get("williamson_hall", {}).get("K", 0.9)),
            min_lines=int(acfg.get("williamson_hall", {}).get("min_lines", 3)),
            min_r2=float(acfg.get("williamson_hall", {}).get("min_r2", 0.9)),
            instrument_model=str(
                acfg.get("williamson_hall", {}).get("instrument", {}).get("model", "none")),
            instrument_params=acfg.get("williamson_hall", {}).get("instrument", {}),
        )

        quant_row = next(r for r in quant["rows"] if r["phase_id"] == phase.phase_id)
        phase_rows.append({
            "phase_id": phase.phase_id,
            "name": phase.name,
            "source": phase.source,
            "w_percent": quant_row["w_percent"],
            "quant_method": quant_row["method"],
            "quant_status": quant_row["status"],
            "quant_reason": quant_row["reason"],
            "scale": quant_row["scale"],
            "rir": quant_row["rir"],
            "score": round(cand.score, 3),
            "n_matched": len(cand.matched),
            "n_exclusive_lines": cand.exclusive_lines,
            "cell_source": cell_info["source"],
            "cell_status": cell_info["status"],
            "cell_reason": cell_info.get("reason"),
            "a": cell.get("a"), "b": cell.get("b"), "c": cell.get("c"),
            "alpha": cell.get("alpha"), "beta": cell.get("beta"), "gamma": cell.get("gamma"),
            "volume_A3": cell_info.get("volume_A3"),
            "size_nm": sch["value"],
            "size_method": sch["method"],
            "size_reason": sch.get("reason"),
            "strain": wh.get("GStrain"),
            "strain_method": "williamson_hall" if wh.get("GStrain") is not None else None,
            "strain_reason": wh.get("reason"),
            "doc_percent": None,
            "notes": "",
        })
        analysis_phases.append({
            "phase_id": phase.phase_id,
            "name": phase.name,
            "elements": phase.elements,
            "crystal_system": phase.crystal_system,
            "cell": cell,
            "volume_A3": cell_info.get("volume_A3"),
            "cell_source": cell_info["source"],
            "cell_status": cell_info["status"],
            "cell_reason": cell_info.get("reason"),
            "score": cand.score,
            "score_detail": cand.as_dict(),
            "quantification": quant_row,
            "size_scherrer": sch,
            "williamson_hall": wh,
            "unmatched_reference_lines": cand.unmatched_ref,
            "matched_lines": [
                {
                    "obs_two_theta_deg": m.obs_two_theta_deg,
                    "ref_two_theta_deg": m.ref_two_theta_deg,
                    "delta_deg": m.delta_deg,
                    "hkl": list(m.ref_hkl),
                    "d_A": m.ref_d_A,
                    "obs_intensity": m.obs_intensity,
                    "obs_area": m.obs_area,
                    "ref_intensity": m.ref_intensity,
                    "exclusive": m.exclusive,
                }
                for m in cand.matched
            ],
        })
        for m in cand.matched:
            matched_rows.append({
                "phase_id": phase.phase_id,
                "obs_two_theta_deg": m.obs_two_theta_deg,
                "ref_two_theta_deg": m.ref_two_theta_deg,
                "delta_deg": m.delta_deg,
                "h": m.ref_hkl[0], "k": m.ref_hkl[1], "l": m.ref_hkl[2],
                "d_A": m.ref_d_A,
                "obs_intensity": m.obs_intensity,
                "obs_area": m.obs_area,
                "ref_intensity": m.ref_intensity,
                "exclusive": m.exclusive,
                "used_for_scale": m.used_for_scale,
            })

    explained = set()
    for cand in accepted:
        explained.update(m.obs_index for m in cand.matched)
    unexplained = [
        {"two_theta_deg": peaks[i]["two_theta_deg"], "intensity": peaks[i]["intensity"]}
        for i in range(len(peaks)) if i not in explained
    ]

    doc_result = None
    if acfg.get("doc", {}).get("enabled"):
        doc_result = _compute_doc(sample_dir, refinement_data, acfg)

    status = "ok" if accepted else "no_match"
    target = Path(out_dir)
    target.mkdir(parents=True, exist_ok=True)

    candidates_payload = {
        "schema_version": "xrdtoolkit.candidates/1",
        "program": "xrd-analyze",
        "program_version": __version__,
        "sample_id": sample_id or sample_dir.name,
        "status": status,
        "created_utc": utc_now_iso(),
        "wavelength_A": wavelength,
        "wavelength_source": cfg.get("wavelength_source"),
        "database": str(db_path),
        "candidates": [
            {
                **phase_to_model(cand.phase),
                "cell_refine": default_cell_refine(cand.phase),
                "score": round(cand.score, 3),
                "score_detail": cand.as_dict(),
                "matched_lines": [
                    {"obs_two_theta_deg": m.obs_two_theta_deg,
                     "ref_two_theta_deg": m.ref_two_theta_deg,
                     "delta_deg": m.delta_deg, "hkl": list(m.ref_hkl)}
                    for m in cand.matched
                ],
                "rir": cand.phase.rir,
                "intensity_type": cand.phase.intensity_type,
                "reference_source": cand.phase.source,
            }
            for cand in accepted
        ],
        "alternatives": [
            {"phase_id": c.phase.phase_id, "name": c.phase.name,
             "score": round(c.score, 3), "n_matched": len(c.matched)}
            for c in alternatives[:10]
        ],
        "unexplained_peaks": unexplained,
    }
    write_json(target / "candidates.json", candidates_payload)

    write_csv(target / "phases.csv", PHASE_COLUMNS, phase_rows)
    write_csv(target / "matched_lines.csv", MATCHED_COLUMNS, matched_rows)

    analysis = {
        "sample_id": sample_id or sample_dir.name,
        "status": status,
        "identify_only": bool(identify_only),
        "wavelength_A": wavelength,
        "wavelength_source": cfg.get("wavelength_source"),
        "database": str(db_path),
        "phases": analysis_phases,
        "quantification": quant,
        "unexplained_peaks": unexplained,
        "ambiguity": {
            "n_candidates_accepted": len(accepted),
            "best_alternative": (
                {"phase_id": alternatives[0].phase.phase_id,
                 "score": round(alternatives[0].score, 3),
                 "delta_to_best": round(accepted[0].score - alternatives[0].score, 3)}
                if alternatives and accepted else None
            ),
            "ambiguous": bool(
                alternatives and accepted
                and (accepted[0].score - alternatives[0].score) < 5.0
            ),
        },
        "doc": doc_result,
        "refinement_used": bool(refinement_data),
    }
    analysis.update(run_metadata(
        "xrd-analyze",
        source_files=[sample_dir / "peaks.csv"],
        config={"analyze": acfg},
        wavelength_A=wavelength,
        wavelength_source=cfg.get("wavelength_source"),
        status=status,
        warnings=[] if accepted else [
            "ни одна фаза не прошла порог score — образец не идентифицирован"
        ],
    ))
    write_json(target / "analysis.json", analysis)

    if plot:
        profile_path = sample_dir / "profile.csv"
        if profile_path.exists():
            rows = _read_csv(profile_path)
            x = np.array([float(r["two_theta_deg"]) for r in rows])
            y = np.array([float(r.get("intensity_corrected") or r["intensity_raw"])
                          for r in rows])
        else:
            x = np.array([p["two_theta_deg"] for p in peaks])
            y = np.array([p["intensity"] for p in peaks])
        plot_analysis(
            target / "analysis.png", x, y,
            accepted=[
                {
                    "phase_id": p["phase_id"],
                    "lines": [{"two_theta_deg": m["obs_two_theta_deg"]}
                              for m in p["matched_lines"]],
                }
                for p in analysis_phases
            ],
            title=f"{target.name}: принятые фазы ({len(analysis_phases)})",
        )

    return {
        "status": status,
        "n_phases": len(accepted),
        "phases": [
            {
                "phase_id": p["phase_id"],
                "name": p["name"],
                "w_percent": p["quantification"]["w_percent"],
                "score": p["score"],
                "cell": p["cell"],
                "cell_source": p["cell_source"],
                "cell_status": p["cell_status"],
                "volume_A3": p["volume_A3"],
                "size_nm": p["size_scherrer"]["value"],
                "strain": p["williamson_hall"]["GStrain"],
            }
            for p in analysis_phases
        ],
        "files": {
            "analysis_json": str(target / "analysis.json"),
            "phases_csv": str(target / "phases.csv"),
            "matched_lines_csv": str(target / "matched_lines.csv"),
            "candidates_json": str(target / "candidates.json"),
            "analysis_png": str(target / "analysis.png") if plot else None,
        },
    }
