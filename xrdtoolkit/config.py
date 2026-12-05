"""Конфигурация: значения по умолчанию → файл конфига → переопределения CLI.

Приоритет: CLI > конфиг > умолчания. Файл конфига — JSON (YAML поддерживается,
если установлен PyYAML). Переопределения CLI задаются парами ``--set a.b.c=value``.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any, Sequence

DEFAULT_CONFIG: dict[str, Any] = {
    # --- общие параметры измерения ---------------------------------------
    "wavelength_A": 1.5406,
    "wavelength_source": "по умолчанию: Cu Kα1 = 1.5406 Å",
    # --- xrd-preprocess ----------------------------------------------------
    "preprocess": {
        "two_theta_min_deg": 10.0,
        "two_theta_max_deg": 80.0,
        "background": {
            "method": "polynomial",
            "snip": {"iterations": 25, "window_deg": 1.0},
            "fft_savgol": {
                "cutoff": 0.05,
                "iterations": 8,
                "savgol_window_points": 21,
                "savgol_polyorder": 3,
            },
            # степень 8 лучше описывает гладкое «гало» (ошибка фона на демо-данных:
            # rms 8,2 -> 4,3 counts), порог 1.5 отсекает крылья пиков
            "polynomial": {"degree": 8, "iterations": 12, "exclude_sigma": 1.5},
            "manual": {"anchors": [], "interpolation": "linear"},
        },
        "smoothing": {
            "enabled": True,
            "method": "savgol",
            "window_points": 11,
            "polyorder": 3,
        },
        "peaks": {
            "threshold_mode": "fraction",   # fraction | absolute
            "min_height": 0.0,               # абсолютная высота (counts)
            "min_height_fraction": 0.02,     # доля максимума сигнала детекции
            "min_prominence": 0.02,          # абсолютная значимость
            "min_prominence_fraction": None,  # доля максимума (None → абсолютное)
            "min_distance_deg": 0.3,
            "fwhm_method": "half_height_local_base",
        },
        "snr": {"method": "mad"},
        "min_points": 50,
    },
    # --- xrd-refine --------------------------------------------------------
    "refine": {
        "method": "le_bail",                # le_bail | pawley
        # Вход уточнения: smoothed — фон вычтен и сигнал сглажен (шум подавлен,
        # разность в счётах становится меньше); corrected — только фон вычтен.
        "input": "smoothed",                # smoothed | corrected
        # Окно сглаживания разностной кривой на графике (точек).
        "plot_smoothing_points": 21,
        "background": {
            # auto      — выбирается программой: для профиля из xrd-preprocess
            #             «residual», для сырых данных — «model»;
            # subtracted — фон уже вычтен в xrd-preprocess (в модели фона нет);
            # residual  — к модели добавляется уточняемый полином низкой степени;
            # model     — фон рассчитывается по методу ниже и входит в модель.
            "mode": "auto",
            "method": "polynomial",         # используется при mode = model
            "degree": 6,                    # порядок многочлена Лежандра для mode = model
            "residual_degree": 1,           # порядок остаточного фона для mode = residual
        },
        "zero_shift": {
            "value": 0.0,
            "refine": False,
            "min": -0.3,
            "max": 0.3,
        },
        "profile": {
            "model": "pseudo_voigt",         # pseudo_voigt | tch
            "mixing": 0.5,                   # доля лоренцева компонента
            "mixing_refine": False,
        },
        "width": {
            "model": "constant_fwhm",        # constant_fwhm | williamson_hall
            "fwhm_deg": 0.15,
            "refine": True,
            "min": 0.02,
            "max": 0.8,
            "size_nm": 60.0,
            "size_refine": False,
            "strain": 0.0,                   # микроискажение Δd/d
            "strain_refine": False,
        },
        "overlap_tolerance_deg": 0.15,
        "le_bail_inner_iterations": 8,
        "max_iterations": 200,
        "tolerance": 1.0e-8,
        "output_threshold": 0.2,            # порог вывода слабых отражений (доля от max)
        "counts": False,                    # данные — счётчики (Poisson-веса)
    },
    # --- xrd-analyze --------------------------------------------------------
    "analyze": {
        "database": "data/reference_db.csv",
        "position_tolerance_deg": 0.06,
        "intensity_tolerance": 0.30,
        "min_score": 60.0,
        "min_matches": 3,
        "max_phases": 3,
        "min_unique_peaks": 2,
        "min_gain": 3.0,
        "strong_line_fraction": 0.20,       # «сильная» линия эталона (доля от max)
        "quant": {
            "mode": "rir",                  # rir | le_bail_quant
            "scale_fit": "least_squares",   # least_squares | strongest_line
        },
        "scherrer": {
            "K": 0.9,
            "instrument": {"model": "constant", "fwhm_deg": 0.0},
        },
        "williamson_hall": {
            "enabled": False,
            "K": 0.9,
            "min_lines": 3,
            "min_r2": 0.90,
            "instrument": {"model": "constant", "fwhm_deg": 0.0},
        },
        "doc": {
            "enabled": False,
            "range_deg": None,
            "halo_fwhm_deg": 12.0,
        },
    },
}


def deep_merge(base: dict, override: dict) -> dict:
    """Слияние словарей: значения override побеждают, вложенные словари сливаются.

    Вложенные словари копируются (глубокая копия), поэтому правка полученной
    конфигурации не влияет на ``DEFAULT_CONFIG`` — это важно для долгоживущего
    графического интерфейса, который переиспользует умолчания между запросами.
    """
    out = copy.deepcopy(base) if isinstance(base, dict) else {}
    for key, value in (override or {}).items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = deep_merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def load_config_file(path: Path) -> dict:
    """Читает JSON (или YAML, если доступен PyYAML)."""
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    if path.suffix.lower() in {".yaml", ".yml"}:
        try:
            import yaml  # type: ignore
        except ImportError as exc:  # pragma: no cover
            raise ValueError(
                "YAML-конфиг требует пакет PyYAML; установите его или используйте JSON"
            ) from exc
        data = yaml.safe_load(text)
    else:
        data = json.loads(text)
    if not isinstance(data, dict):
        raise ValueError(f"конфиг {path} должен содержать объект JSON верхнего уровня")
    return data


def _parse_value(text: str) -> Any:
    lowered = text.strip().lower()
    if lowered in {"true", "false"}:
        return lowered == "true"
    if lowered in {"null", "none"}:
        return None
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        return text


def set_in(tree: dict, dotted_key: str, value: Any) -> None:
    """Устанавливает значение по точечному пути ``a.b.c``."""
    parts = [p for p in dotted_key.split(".") if p]
    if not parts:
        raise ValueError("пустой ключ переопределения")
    node = tree
    for part in parts[:-1]:
        if not isinstance(node.get(part), dict):
            node[part] = {}
        node = node[part]
    node[parts[-1]] = value


def apply_overrides(config: dict, overrides: Sequence[str] | None) -> dict:
    """Применяет переопределения вида ``--set section.key=value``."""
    out = dict(config)
    for item in overrides or []:
        if "=" not in item:
            raise ValueError(
                f"неверный формат переопределения {item!r}; ожидается KEY=VALUE"
            )
        key, raw = item.split("=", 1)
        set_in(out, key.strip(), _parse_value(raw))
    return out


def build_config(
    config_path: Path | None = None,
    overrides: Sequence[str] | None = None,
    base: dict | None = None,
) -> dict:
    """Итоговая конфигурация: умолчания ← файл ← переопределения CLI."""
    cfg = deep_merge(base or DEFAULT_CONFIG, {})
    if config_path is not None:
        cfg = deep_merge(cfg, load_config_file(config_path))
    cfg = apply_overrides(cfg, overrides)
    return cfg


def get_in(tree: dict, dotted_key: str, default=None):
    node: Any = tree
    for part in dotted_key.split("."):
        if not isinstance(node, dict) or part not in node:
            return default
        node = node[part]
    return node
