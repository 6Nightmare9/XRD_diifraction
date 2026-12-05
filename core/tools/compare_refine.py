#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Сверка C++-движка полнопрофильного уточнения с эталонным Python-конвейером.

Инструмент запускает оба конвейера на одном и том же входе
(examples/data/demo_mix_70_30.xy + examples/config_example.json +
examples/models/model_mix.json) и печатает таблицу различий по этапам:

  1. модель при ФИКСИРОВАННЫХ параметрах — покадровое расхождение;
  2. метрики после уточнения — Rwp/Rp/χ² и параметры сходимости;
  3. ранжирование кандидатов на смеси 70/30 (приёмка §C).

Запуск:
    python3 core/tools/compare_refine.py [--root ПУТЬ] [--binary ПУТЬ] [--no-build]

Требования: python3 с numpy/scipy (эталон xrdtoolkit) и компилятор C++17.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))


# ---------------------------------------------------------------------------
# Входные данные
# ---------------------------------------------------------------------------

def load_xy(path):
    """Профиль в формате .xy: 2θ, интенсивность, σ (необязательно)."""
    x, y, sigma = [], [], []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            x.append(float(parts[0]))
            y.append(float(parts[1]))
            sigma.append(float(parts[2]) if len(parts) > 2 else float("nan"))
    return np.array(x), np.array(y), np.array(sigma)


def load_reference_db(path):
    """Эталоны из CSV-базы: phase_id -> описание фазы со списком hkl."""
    phases = {}
    with open(path, "r", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            pid = row["phase_id"]
            phase = phases.setdefault(pid, {
                "phase_id": pid,
                "name": row.get("name", ""),
                "crystal_system": row.get("crystal_system", "cubic"),
                "cell": {
                    "a": float(row["a"]), "b": float(row["b"]), "c": float(row["c"]),
                    "alpha": float(row["alpha"]), "beta": float(row["beta"]),
                    "gamma": float(row["gamma"]),
                },
                "hkl": [], "reference_intensities": [], "rir": float(row["rir"] or 0.0),
                "source": row.get("source", ""),
            })
            phase["hkl"].append([int(v) for v in row["hkl"].split(",")])
            phase["reference_intensities"].append(float(row["relative_intensity"]))
    return phases


# ---------------------------------------------------------------------------
# Входной файл для C++-движка (текстовый формат core/tools/refine_cli.cpp)
# ---------------------------------------------------------------------------

def build_cli_input(path, x, y, sigma, cfg, phases, extra=None, phase_overrides=None):
    """Записывает вход для C++-CLI: конфигурация, данные, фазы, спектр."""
    refine = cfg["refine"]
    width = refine["width"]
    profile = refine["profile"]
    zero = refine["zero_shift"]
    background = refine["background"]
    instrument = width.get("instrument", {}) or {}
    phase_overrides = phase_overrides or {}

    lines = ["# сгенерировано core/tools/compare_refine.py"]
    lines.append("[config]")
    lines.append("method " + str(refine.get("method", "le_bail")))
    lines.append("width_model " + str(width.get("model", "constant_fwhm")))
    lines.append("profile_model " + str(profile.get("model", "pseudo_voigt")))
    lines.append("background_mode " + str(background.get("mode", "auto")))
    lines.append("residual_degree %d" % int(background.get("residual_degree", 1)))
    lines.append("weights_scheme unit")
    lines.append("refine_zero_shift %s" % ("true" if zero.get("refine") else "false"))
    lines.append("zero_shift %g" % float(zero.get("value", 0.0)))
    lines.append("zero_min %g" % float(zero.get("min", -0.3)))
    lines.append("zero_max %g" % float(zero.get("max", 0.3)))
    lines.append("refine_cell true")
    lines.append("cell_rel_bounds 0.05")
    lines.append("refine_fwhm %s" % ("true" if width.get("refine", True) else "false"))
    lines.append("fwhm_deg %g" % float(width.get("fwhm_deg", 0.15)))
    lines.append("fwhm_min %g" % float(width.get("min", 0.02)))
    lines.append("fwhm_max %g" % float(width.get("max", 0.8)))
    lines.append("mixing %g" % float(profile.get("mixing", 0.5)))
    lines.append("refine_mixing %s" % ("true" if profile.get("mixing_refine") else "false"))
    lines.append("overlap_tolerance_deg %g" % float(refine.get("overlap_tolerance_deg", 0.15)))
    lines.append("inner_iterations %d" % int(refine.get("le_bail_inner_iterations", 8)))
    lines.append("max_iterations %d" % int(refine.get("max_iterations", 200)))
    tolerance = float(refine.get("tolerance", 1e-8))
    lines.append("xtol %g" % tolerance)
    lines.append("ftol %g" % tolerance)
    lines.append("gtol %g" % tolerance)
    lines.append("output_threshold %g" % float(refine.get("output_threshold", 0.2)))
    lines.append("enforce_bounds true")
    lines.append("size_nm %g" % float(width.get("size_nm", 60.0)))
    lines.append("strain %g" % float(width.get("strain", 0.0)))
    lines.append("refine_size %s" % ("true" if width.get("size_refine") else "false"))
    lines.append("refine_strain %s" % ("true" if width.get("strain_refine") else "false"))
    lines.append("size_min %g" % float(width.get("size_min", 2.0)))
    lines.append("size_max %g" % float(width.get("size_max", 2000.0)))
    lines.append("strain_min %g" % float(width.get("strain_min", 0.0)))
    lines.append("strain_max %g" % float(width.get("strain_max", 0.01)))
    lines.append("wh_K %g" % float(width.get("K", 0.9)))
    lines.append("instrument_model " + str(instrument.get("model", "none")))
    lines.append("instrument_fwhm_deg %g" % float(instrument.get("fwhm_deg", 0.0)))
    for key, value in (extra or {}).items():
        lines.append("%s %s" % (key, value))
    lines.append("[data]")
    for key, values in (("x", x), ("y", y), ("sigma", sigma)):
        lines.append(key)
        for value in values:
            lines.append("%.12g" % value)
    for phase in phases:
        lines.append("[phase %s]" % phase["phase_id"])
        lines.append("system " + str(phase.get("crystal_system", "cubic")))
        cell = phase.get("cell", {})
        lines.append("cell %.12g %.12g %.12g %.12g %.12g %.12g" % (
            cell.get("a", 1.0), cell.get("b", cell.get("a", 1.0)), cell.get("c", cell.get("a", 1.0)),
            cell.get("alpha", 90.0), cell.get("beta", 90.0), cell.get("gamma", 90.0)))
        override = phase_overrides.get(phase["phase_id"], {})
        if "cell_min" in override:
            lines.append("cell_min %.12g" % override["cell_min"])
        if "cell_max" in override:
            lines.append("cell_max %.12g" % override["cell_max"])
        if "size_nm" in override:
            lines.append("size %.12g" % override["size_nm"])
        if "strain" in override:
            lines.append("strain %.12g" % override["strain"])
        intensities = phase.get("reference_intensities", [])
        for index, hkl in enumerate(phase["hkl"]):
            value = intensities[index] if index < len(intensities) else 1.0
            lines.append("hkl %d %d %d %.12g" % (hkl[0], hkl[1], hkl[2], value))
    lines.append("[spectrum]")
    spectrum = cfg.get("spectrum")
    if isinstance(spectrum, list) and spectrum:
        for component in spectrum:
            lines.append("component %.12g %.12g %s" % (
                float(component.get("wavelength_A", cfg.get("wavelength_A", 1.5406))),
                float(component.get("intensity_ratio", 1.0)),
                str(component.get("role", "primary"))))
    else:
        lines.append("component %.12g 1.0 primary" % float(cfg.get("wavelength_A", 1.5406)))
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")
    return path


def parse_cli_output(path):
    """Читает вывод C++-CLI: key=value и секции [model], [residual], [history]."""
    data = {"scalars": {}, "model": [], "background": [], "residual": [], "history": [],
            "reflections": [], "candidates": [], "unmatched": []}
    section = None
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith("["):
                section = line.strip("[]")
                continue
            if section in ("model", "background", "residual"):
                data[section].append(float(line))
            elif section == "history":
                parts = line.split()
                data["history"].append((float(parts[0]), float(parts[1])))
            elif section == "reflections":
                data["reflections"].append(line.split())
            elif section in ("unmatched_ref", "unmatched_obs"):
                data.setdefault("unmatched", []).append((section, line.split()))
            else:
                parts = line.split(None, 1)
                if len(parts) == 2:
                    if parts[0] == "candidate":
                        rest = parts[1]
                        head, _, exclusion = rest.rpartition(" exclusion_reason=")
                        if not head:
                            head = rest
                        items = head.split()
                        fields = {"phase_id": items[0] if items else ""}
                        for item in items[1:]:
                            if "=" in item:
                                key, value = item.split("=", 1)
                                fields[key] = value
                        reason = ""
                        marker = "decision_reason="
                        position = head.find(marker)
                        if position >= 0:
                            reason = head[position + len(marker):].strip()
                        fields["decision_reason"] = reason
                        fields["exclusion_reason"] = exclusion.strip()
                        data["candidates"].append(fields)
                    else:
                        data["scalars"][parts[0]] = parts[1]
                elif parts:
                    data["scalars"][parts[0]] = ""
    return data


# ---------------------------------------------------------------------------
# Эталонный Python-конвейер
# ---------------------------------------------------------------------------

def python_metrics_from_factors(factors, result):
    """Метрики по набору R-факторов и отчёту об уточнении."""
    return {
        "Rwp": float(factors["Rwp"]),
        "Rp": float(factors["Rp"]),
        "Rexp": factors["Rexp"],
        "GOF": factors["GOF"],
        "chi2": factors["chi2"],
        "chi2_red": factors["chi2_red"],
        "SSE": float(factors["sum_of_squares"]),
        "RMSE": float(math.sqrt(factors["sum_of_squares"] / max(1, factors["n_observations"]))),
        "n_observations": int(factors["n_observations"]),
        "n_independent_parameters": int(factors["n_independent_parameters"]),
        "n_iterations": int(result["n_iterations"]),
        "n_function_evals": int(result["n_function_evaluations"]),
        "status": result["status"],
        "stop_reason": result["stop_reason"],
        "weights_scheme": factors["weights_scheme"],
    }


def python_metrics(result):
    """Ключевые метрики из результата эталонного refine_pattern."""
    return python_metrics_from_factors(result["r_factors"], result)


def run_python_variants(root, x, y, sigma, cfg, phases):
    """Три варианта прогона эталона (диагностика поведения scipy).

    as_is    — эталон без изменений (scipy trf, границы не передаются);
    bounded  — эталон с границами параметров (тот же scipy trf);
    clean    — эталон с «чистой» невязкой: площади Le Bail не переносятся
               между вызовами (как в C++-движке).
    """
    sys.path.insert(0, root)
    from xrdtoolkit import refine as R

    results = {"as_is": python_metrics(R.refine_pattern(x, y, phases, cfg, sigma=sigma))}

    original_optimise = R.Engine._optimise

    def bounded_optimise(self, x0, residual, lower=None, upper=None):
        if lower is None and upper is None:
            lower = np.array([self.params[i].lower for i in self.free_idx], dtype=float)
            upper = np.array([self.params[i].upper for i in self.free_idx], dtype=float)
        return original_optimise(self, x0, residual, lower=lower, upper=upper)

    R.Engine._optimise = bounded_optimise
    try:
        results["bounded"] = python_metrics(R.refine_pattern(x, y, phases, cfg, sigma=sigma))
    finally:
        R.Engine._optimise = original_optimise

    original_model = R.Engine._model_from_intensities
    original_le_bail = R.Engine._le_bail_intensities

    def clean_le_bail(self, reflections, intensities, model, background=None):
        """Итерация Le Bail без переноса состояния: стартовые площади —
        исходные (из эталонных интенсивностей) при каждой оценке невязки."""
        if background is None:
            background = self.background
        y_obs = np.clip(self.y - background, 0.0, None)
        weights = self.weights
        areas = self._initial_intensities(reflections)
        calc = original_model(self, reflections, areas, background)
        for _ in range(max(1, self.inner_iterations)):
            updated = areas.copy()
            crystal = calc - background
            for index, refl in enumerate(reflections):
                if areas[index] <= 0:
                    continue
                sl = slice(refl["lo"], refl["hi"])
                profile = refl["profile"]
                num = float(np.sum(weights[sl] * y_obs[sl] * profile))
                den = float(np.sum(weights[sl] * crystal[sl] * profile))
                if den > 0 and num > 0:
                    updated[index] = areas[index] * num / den
            areas = updated
            calc = original_model(self, reflections, areas, background)
        return areas, calc

    R.Engine._le_bail_intensities = clean_le_bail
    try:
        clean_result = R.refine_pattern(x, y, phases, cfg, sigma=sigma)
    finally:
        R.Engine._le_bail_intensities = original_le_bail
    results["clean"] = python_metrics(clean_result)
    return results


def residual_background_config(cfg):
    """Копия конфигурации с явно разрешённым режимом остаточного фона.

    refine_pattern() превращает «auto» в «residual», когда фон не задан
    заранее; при прямом создании Engine этого не происходит, поэтому режим
    разрешается здесь явно.
    """
    copy = json.loads(json.dumps(cfg))
    background = copy.setdefault("refine", {}).setdefault("background", {})
    if str(background.get("mode", "auto")).lower() == "auto":
        background["mode"] = "residual"
    return copy


def python_model_with_areas(root, x, y, sigma, cfg, phases, parameters, areas):
    """Модель эталона при заданных площадях отражений (без итерации Le Bail)."""
    sys.path.insert(0, root)
    from xrdtoolkit import refine as R

    cfg = residual_background_config(cfg)
    specs = R.build_phase_specs(phases, cfg)
    engine = R.Engine(x, y, specs, cfg, sigma=sigma, background=None,
                      background_offset=None, weights_source=None, noise_gain=1.0)
    for spec in engine.params:
        if spec.name in parameters:
            spec.value = float(parameters[spec.name])
        spec.refine = False
    engine.free_idx = []
    full = np.array([spec.value for spec in engine.params], dtype=float)
    reflections = engine.compute_reflections(full)
    background = engine._background_model(full)
    values = np.array([float(v) for v in areas], dtype=float)
    return np.asarray(engine._model_from_intensities(reflections, values, background), dtype=float)


def python_le_bail_areas(root, x, y, sigma, cfg, phases, parameters):
    """Площади отражений после итерации Le Bail при фиксированных параметрах."""
    sys.path.insert(0, root)
    from xrdtoolkit import refine as R

    cfg = residual_background_config(cfg)
    specs = R.build_phase_specs(phases, cfg)
    engine = R.Engine(x, y, specs, cfg, sigma=sigma, background=None,
                      background_offset=None, weights_source=None, noise_gain=1.0)
    for spec in engine.params:
        if spec.name in parameters:
            spec.value = float(parameters[spec.name])
        spec.refine = False
    engine.free_idx = []
    full = np.array([spec.value for spec in engine.params], dtype=float)
    reflections = engine.compute_reflections(full)
    background = engine._background_model(full)
    areas = engine._initial_intensities(reflections)
    model = engine._model_from_intensities(reflections, areas, background)
    areas, _ = engine._le_bail_intensities(reflections, areas, model, background)
    return np.asarray(areas, dtype=float)


def python_model_at_fixed(root, x, y, sigma, cfg, phases, parameters):
    """Модель эталона при фиксированных параметрах (тот же расчёт, что и в C++)."""
    sys.path.insert(0, root)
    from xrdtoolkit import refine as R

    cfg = residual_background_config(cfg)
    specs = R.build_phase_specs(phases, cfg)
    engine = R.Engine(x, y, specs, cfg, sigma=sigma, background=None,
                      background_offset=None, weights_source=None, noise_gain=1.0)
    for spec in engine.params:
        if spec.name in parameters:
            spec.value = float(parameters[spec.name])
        spec.refine = False
    engine.free_idx = []
    full = np.array([spec.value for spec in engine.params], dtype=float)
    reflections = engine.compute_reflections(full)
    background = engine._background_model(full)
    areas = engine._initial_intensities(reflections)
    model = engine._model_from_intensities(reflections, areas, background)
    areas, model = engine._le_bail_intensities(reflections, areas, model, background)
    return np.asarray(model, dtype=float)


def python_parameters(root, x, y, sigma, cfg, phases):
    """Имена и значения параметров после уточнения эталоном."""
    sys.path.insert(0, root)
    from xrdtoolkit import refine as R

    result = R.refine_pattern(x, y, phases, cfg, sigma=sigma)
    values = {}
    for item in result["parameters"]:
        values[item["name"]] = float(item["value"])
    return values


# ---------------------------------------------------------------------------
# C++-движок
# ---------------------------------------------------------------------------

def build_cpp_binary(root, workdir):
    """Собирает исполняемый файл движка из core/src/engine.cpp и core/tools/refine_cli.cpp."""
    binary = os.path.join(workdir, "xrd_refine_cli")
    command = [
        os.environ.get("CXX", "g++"), "-std=c++17", "-O2",
        "-Wall", "-Wextra", "-Wpedantic",
        os.path.join(root, "core", "src", "engine.cpp"),
        os.path.join(root, "core", "tools", "refine_cli.cpp"),
        "-I" + os.path.join(root, "core", "include"),
        "-o", binary,
    ]
    process = subprocess.run(command, capture_output=True, text=True)
    if process.returncode != 0:
        raise RuntimeError("не удалось собрать C++-движок:\n" + process.stdout + process.stderr)
    if process.stderr.strip():
        raise RuntimeError("при сборке C++-движка есть предупреждения:\n" + process.stderr)
    return binary


def run_cpp(binary, input_path, output_path):
    process = subprocess.run([binary, input_path, output_path],
                             capture_output=True, text=True)
    if process.returncode != 0:
        raise RuntimeError("C++-движок завершился с ошибкой:\n" + process.stdout + process.stderr)
    return parse_cli_output(output_path)


def cpp_metrics(data):
    """Метрики из вывода C++-CLI."""
    def number(key, default=float("nan")):
        try:
            return float(data["scalars"].get(key, default))
        except ValueError:
            return default

    return {
        "Rwp": number("Rwp"), "Rp": number("Rp"),
        "Rexp": number("Rexp") if data["scalars"].get("has_Rexp") == "1" else None,
        "GOF": number("GOF") if data["scalars"].get("has_GOF") == "1" else None,
        "chi2": number("chi2") if data["scalars"].get("has_chi2") == "1" else None,
        "chi2_red": number("chi2_red") if data["scalars"].get("has_chi2") == "1" else None,
        "SSE": number("SSE"), "RMSE": number("RMSE"),
        "n_observations": int(number("n_observations", 0)),
        "n_independent_parameters": int(number("n_independent_parameters", 0)),
        "n_iterations": int(number("n_iterations", 0)),
        "n_function_evals": int(number("n_function_evals", 0)),
        "status": data["scalars"].get("status", ""),
        "stop_reason": data["scalars"].get("stop_reason", ""),
    }


# ---------------------------------------------------------------------------
# Этапы сверки
# ---------------------------------------------------------------------------

def stage_model_fixed(root, binary, workdir, x, y, sigma, cfg, phases, parameters,
                        weights_scheme="poisson_from_sigma"):
    """Этап 1: модель при фиксированных параметрах (Python против C++)."""
    fixed_phases = []
    overrides = {}
    background_coefficients = []
    for phase in phases:
        item = dict(phase)
        item["cell"] = dict(phase.get("cell", {}))
        pid = phase["phase_id"]
        for name, value in parameters.items():
            prefix = pid + "."
            if not name.startswith(prefix):
                continue
            key = name[len(prefix):]
            if key == "cell.a":
                item["cell"]["a"] = value
            elif key == "size_nm":
                overrides.setdefault(pid, {})["size_nm"] = value
            elif key == "strain":
                overrides.setdefault(pid, {})["strain"] = value
        fixed_phases.append(item)
    for name, value in parameters.items():
        if name.startswith("background."):
            background_coefficients.append(value)

    extra = {
        "refine_zero_shift": "false",
        "refine_cell": "false",
        "refine_mixing": "false",
        "refine_fwhm": "false",
        "refine_size": "false",
        "refine_strain": "false",
        "refine_background": "false",
        "zero_shift": "%.12g" % parameters.get("zero_shift_deg", 0.0),
        "weights_scheme": weights_scheme,
    }
    if background_coefficients:
        extra["background_coefficients"] = " ".join("%.12g" % v for v in background_coefficients)

    input_path = os.path.join(workdir, "cli_fixed.txt")
    output_path = os.path.join(workdir, "cpp_fixed.txt")
    build_cli_input(input_path, x, y, sigma, cfg, fixed_phases, extra=extra,
                    phase_overrides=overrides)
    data = run_cpp(binary, input_path, output_path)
    model_cpp = np.array(data["model"], dtype=float)

    python_values = dict(parameters)
    model_py = python_model_at_fixed(root, x, y, sigma, cfg, fixed_phases, python_values)
    if model_py.size != model_cpp.size:
        raise RuntimeError("размер моделей не совпадает: %d и %d" % (model_py.size, model_cpp.size))
    difference = np.abs(model_py - model_cpp)
    scale = max(1.0, float(np.max(np.abs(model_py))))

    # Разложение расхождения: вклад площадей Le Bail и вклад профилей.
    cpp_areas = [float(row[7]) for row in data["reflections"]]
    python_areas = python_le_bail_areas(root, x, y, sigma, cfg, fixed_phases, python_values)
    if cpp_areas and len(cpp_areas) == python_areas.size:
        area_difference = np.abs(python_areas - np.array(cpp_areas))
        area_scale = max(1.0, float(np.max(np.abs(python_areas))))
        areas_max = float(area_difference.max())
        areas_rel = float(areas_max / area_scale)
    else:
        areas_max, areas_rel = float("nan"), float("nan")
    model_same_areas = python_model_with_areas(root, x, y, sigma, cfg, fixed_phases,
                                               python_values, cpp_areas)
    profile_difference = np.abs(model_same_areas - model_cpp)
    return {
        "max_abs": float(difference.max()),
        "max_rel": float(difference.max() / scale),
        "index": int(difference.argmax()),
        "model_max": scale,
        "areas_max": areas_max,
        "areas_rel": areas_rel,
        "profile_max": float(profile_difference.max()),
        "profile_rel": float(profile_difference.max() / scale),
    }


def stage_candidates(binary, workdir, x, y, sigma, cfg, phases, active_ids,
                     min_delta_rwp=1.0, min_exclusive=2):
    """Этап 3: ранжирование кандидатов по пробной подгонке."""
    extra = {
        "mode": "rank",
        "rank_active": ",".join(active_ids),
        "rank_min_delta_rwp": "%.12g" % min_delta_rwp,
        "rank_min_exclusive": str(min_exclusive),
    }
    input_path = os.path.join(workdir, "cli_rank.txt")
    output_path = os.path.join(workdir, "cpp_rank.txt")
    build_cli_input(input_path, x, y, sigma, cfg, phases, extra=extra)
    data = run_cpp(binary, input_path, output_path)
    evaluations = []
    for fields in data["candidates"]:
        evaluations.append({
            "phase_id": fields.get("phase_id", ""),
            "decision": fields.get("decision", ""),
            "status": fields.get("status", ""),
            "rwp_base": float(fields.get("rwp_base", "nan")),
            "rwp_before": float(fields.get("rwp_before", "nan")),
            "rwp_after": float(fields.get("rwp_after", "nan")),
            "delta_rwp": float(fields.get("delta_rwp", "nan")),
            "delta_rwp_percent_points": float(fields.get("delta_rwp_percent_points", "nan")),
            "n_newly_explained": int(fields.get("n_newly_explained", "0")),
            "n_matched": int(fields.get("n_matched", "0")),
            "n_exclusive": int(fields.get("n_exclusive", "0")),
            "decision_reason": fields.get("decision_reason", ""),
            "exclusion_reason": fields.get("exclusion_reason", ""),
        })
    return evaluations


def print_table(rows, headers, title):
    """Печать таблицы в моноширинном виде."""
    widths = [len(str(header)) for header in headers]
    for row in rows:
        for index, cell in enumerate(row):
            widths[index] = max(widths[index], len(str(cell)))
    print()
    print(title)
    print("-" * (sum(widths) + 2 * len(widths)))
    print(" | ".join(str(h).ljust(widths[i]) for i, h in enumerate(headers)))
    print("-" * (sum(widths) + 2 * len(widths)))
    for row in rows:
        print(" | ".join(str(c).ljust(widths[i]) for i, c in enumerate(row)))


# ---------------------------------------------------------------------------
# Главный сценарий
# ---------------------------------------------------------------------------

def format_number(value, digits=6):
    if value is None:
        return "—"
    if isinstance(value, float):
        if math.isnan(value):
            return "—"
        return ("%%.%dg" % digits) % value
    return str(value)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Сверка C++-движка уточнения с эталоном xrdtoolkit (Python).")
    parser.add_argument("--root", default=ROOT, help="корень репозитория")
    parser.add_argument("--binary", default=None, help="готовый исполняемый файл C++-движка")
    parser.add_argument("--no-build", action="store_true", help="не собирать C++-движок")
    parser.add_argument("--keep", action="store_true", help="не удалять временные файлы")
    args = parser.parse_args(argv)

    root = os.path.abspath(args.root)
    workdir = tempfile.mkdtemp(prefix="xrd-compare-")
    try:
        if args.binary:
            binary = args.binary
        elif args.no_build:
            raise SystemExit("нужен --binary: собранный исполняемый файл не найден")
        else:
            binary = build_cpp_binary(root, workdir)

        x, y, sigma = load_xy(os.path.join(root, "examples", "data", "demo_mix_70_30.xy"))
        with open(os.path.join(root, "examples", "config_example.json"), encoding="utf-8") as handle:
            cfg = json.load(handle)
        with open(os.path.join(root, "examples", "models", "model_mix.json"), encoding="utf-8") as handle:
            model_phases = json.load(handle)["phases"]
        database = load_reference_db(os.path.join(root, "data", "reference_db.csv"))

        has_sigma = bool(np.all(np.isfinite(sigma)) and np.all(sigma > 0))
        weights_scheme = "poisson_from_sigma" if has_sigma else "unit"

        print("=" * 78)
        print("Сверка C++-движка уточнения с эталоном xrdtoolkit/refine.py")
        print("вход: examples/data/demo_mix_70_30.xy + examples/config_example.json")
        print("      + examples/models/model_mix.json + data/reference_db.csv")
        print("схема весов: %s, точек: %d" % (weights_scheme, x.size))

        # --- этап 2: метрики после уточнения ---
        python_runs = run_python_variants(root, x, y, sigma, cfg, model_phases)

        extra = {"weights_scheme": weights_scheme}
        input_path = os.path.join(workdir, "cli_refine.txt")
        output_path = os.path.join(workdir, "cpp_refine.txt")
        build_cli_input(input_path, x, y, sigma, cfg, model_phases, extra=extra)
        cpp_data = run_cpp(binary, input_path, output_path)
        cpp_run = cpp_metrics(cpp_data)

        labels = [
            ("Python эталон (как есть)", python_runs["as_is"]),
            ("Python эталон (с границами)", python_runs["bounded"]),
            ("Python эталон (чистая невязка)", python_runs["clean"]),
            ("C++ движок (свой LM)", cpp_run),
        ]
        headers = ["вариант", "Rwp", "Rp", "chi2", "chi2_red", "SSE", "RMSE",
                   "N", "P", "итер.", "вызов.", "статус", "stop_reason"]
        rows = []
        for name, metrics in labels:
            rows.append([
                name, format_number(metrics["Rwp"], 8), format_number(metrics["Rp"], 8),
                format_number(metrics["chi2"], 8), format_number(metrics["chi2_red"], 8),
                format_number(metrics["SSE"], 8), format_number(metrics["RMSE"], 8),
                metrics["n_observations"], metrics["n_independent_parameters"],
                metrics["n_iterations"], metrics["n_function_evals"],
                metrics["status"], metrics["stop_reason"],
            ])
        print_table(rows, headers, "Этап 2. Метрики после полнопрофильного уточнения")

        print()
        print("Расхождение Rwp относительно эталонных вариантов:")
        for name, metrics in labels[:-1]:
            reference = metrics["Rwp"]
            delta = 100.0 * (cpp_run["Rwp"] - reference) / reference
            verdict = "в пределах 0,5 %" if abs(delta) <= 0.5 else "вне 0,5 %"
            print("  C++ - %-28s = %+8.4f %%  (%s)" % (name, delta, verdict))

        # --- этап 1: модель при фиксированных параметрах ---
        parameters = python_parameters(root, x, y, sigma, cfg, model_phases)
        fixed = stage_model_fixed(root, binary, workdir, x, y, sigma, cfg,
                                  model_phases, parameters, weights_scheme)
        print()
        print("Этап 1. Модель при ФИКСИРОВАННЫХ параметрах (параметры эталона):")
        print("  максимальное расхождение по координатам: %.3e (абс.), %.3e (отн. к max P)" %
              (fixed["max_abs"], fixed["max_rel"]))
        verdict = "ПРОЙДЕНО" if fixed["max_rel"] <= 1e-9 else "НЕ ПРОЙДЕНО"
        print("  критерий ≤ 1e-9 покоординатно (относительно): %s" % verdict)
        print("  вклад площадей Le Bail: %.3e (абс.), %.3e (отн.)" %
              (fixed["areas_max"], fixed["areas_rel"]))
        print("  вклад профилей при одинаковых площадях: %.3e (абс.), %.3e (отн.)" %
              (fixed["profile_max"], fixed["profile_rel"]))

        # --- этап 3: ранжирование кандидатов на смеси 70/30 ---
        active_ids = [model_phases[0]["phase_id"]]
        rank_phases = []
        for phase in model_phases:
            rank_phases.append(phase)
        for pid, phase in database.items():
            if pid not in [item["phase_id"] for item in model_phases]:
                rank_phases.append(phase)
        evaluations = stage_candidates(binary, workdir, x, y, sigma, cfg, rank_phases,
                                       active_ids)
        headers = ["кандидат", "решение", "ΔRwp, п.п.", "Rwp до", "Rwp после",
                   "новых пиков", "совпадений", "уникальных", "причина"]
        rows = []
        for item in evaluations:
            rows.append([
                item["phase_id"], item["decision"],
                format_number(item["delta_rwp_percent_points"], 4),
                format_number(item["rwp_before"], 6), format_number(item["rwp_after"], 6),
                item["n_newly_explained"], item["n_matched"], item["n_exclusive"],
                item["decision_reason"],
            ])
        print_table(rows, headers,
                    "Этап 3. Ранжирование кандидатов (активная фаза: %s)" % ", ".join(active_ids))
        return 0
    finally:
        if not args.keep:
            shutil.rmtree(workdir, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
