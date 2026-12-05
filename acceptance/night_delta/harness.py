#!/usr/bin/env python3
"""Оснастка контролируемых экспериментов с моделью (ночная смена, проект xrdtoolkit).

Используется ТОЛЬКО общий движок ядра: `build/core/engine/xrd_refine_cli`
(core/tools/refine_cli.cpp) вызывает ту же функцию xrd::refinePattern, что и
команда `xrd-core refine`, но даёт доступ ко всем параметрам RefineConfig
(ширина и её угловая зависимость, профиль, доля гауссовой компоненты, сдвиг
нуля, уточнение решёток, уточнение размера и деформации) и печатает найденные
значения (FWHM, mixing, size, strain) и список отражений с интенсивностями.

Вторая копия расчёта не создаётся: считает тот же движок из core/src/engine.cpp.

Входной файл — текстовый формат xrd_refine_cli:
    [config] ... [data] x/y/background ... [phase ID] ... [spectrum] ...
"""

from __future__ import annotations

import csv
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
WORK = HERE / "work"          # промежуточные файлы прогонов (в репозиторий не попадают)
REPORTS = HERE / "reports"    # сводные отчёты в JSON (в репозитории)
MEASUREMENT = ROOT / "data" / "measurements" / "SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi"
REFERENCE = ROOT / "acceptance" / "srw_n5_final"


def read_profile_csv(path: Path):
    """Читает CSV профиля (two_theta_deg, intensity[, background])."""
    x, y, bg = [], [], []
    with path.open(encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            x.append(float(row["two_theta_deg"]))
            y.append(float(row["intensity"]))
            if "background" in row:
                bg.append(float(row["background"]))
    return x, y, bg


def read_background_csv(path: Path):
    """Читает CSV фона: two_theta_deg, intensity, background, corrected."""
    with path.open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    return ([float(r["two_theta_deg"]) for r in rows],
            [float(r["intensity"]) for r in rows],
            [float(r["background"]) for r in rows])


def read_background_json(path: Path):
    """Читает фон из JSON-отчёта команды background (полная точность double)."""
    raw = json.loads(path.read_text(encoding="utf-8"))
    return (list(raw["two_theta_deg"]), list(raw["background_intensity"]),
            list(raw["corrected_intensity"]))


def load_phases() -> list[dict]:
    """Фазы из acceptance/srw_n5_final/phases.json (эталонный список)."""
    return json.loads((REFERENCE / "phases.json").read_text(encoding="utf-8"))["phases"]


def format_array(values, per_line: int = 8) -> str:
    lines = []
    for start in range(0, len(values), per_line):
        lines.append(" ".join("%.17g" % v for v in values[start:start + per_line]))
    return "\n".join(lines)


def build_input(config: dict[str, str], x, y, background, spectrum, out_path: Path) -> Path:
    """Пишет входной файл xrd_refine_cli."""
    parts = ["[config]"]
    for key, value in config.items():
        parts.append("%s %s" % (key, value))
    parts.append("[data]")
    parts.append("x")
    parts.append(format_array(x))
    parts.append("y")
    parts.append(format_array(y))
    if len(background) > 0:
        parts.append("background")
        parts.append(format_array(background))
    for phase in load_phases():
        parts.append("[phase %s]" % phase["phase_id"])
        parts.append("system %s" % phase.get("system", "cubic"))
        cell = phase["cell"]
        parts.append("cell %.17g %.17g %.17g %.17g %.17g %.17g" % (
            cell["a"], cell["b"], cell["c"],
            cell.get("alpha", 90.0), cell.get("beta", 90.0), cell.get("gamma", 90.0)))
        intensities = phase.get("reference_intensities") or []
        for index, hkl in enumerate(phase.get("hkl") or []):
            ref = 1.0
            if index < len(intensities):
                item = intensities[index]
                ref = float(item.get("value", item.get("intensity", 1.0))
                           if isinstance(item, dict) else (item or 1.0))
            parts.append("hkl %d %d %d %.17g" % (hkl[0], hkl[1], hkl[2], ref))
    parts.append("[spectrum]")
    for component in spectrum:
        parts.append("component %.17g %.17g %s" % (component["wavelength_A"],
                                                   component["intensity_ratio"],
                                                   component.get("role", "primary")))
    out_path.write_text("\n".join(parts) + "\n", encoding="utf-8")
    return out_path


def parse_output(path: Path) -> dict:
    """Разбирает вывод xrd_refine_cli в словарь."""
    text = path.read_text(encoding="utf-8")
    head, _, tail = text.partition("[parameters]")
    parameters_text, _, tail = tail.partition("[model]")
    model_text, _, tail = tail.partition("[background]")
    background_text, _, tail = tail.partition("[residual]")
    residual_text, _, tail = tail.partition("[reflections]")
    reflections_text, _, history_text = tail.partition("[history]")

    scalars = {}
    phases = []
    for line in head.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "phase":
            entry = {"phase_id": parts[1] if len(parts) > 1 else ""}
            for token in parts[2:]:
                if "=" in token:
                    key, _, value = token.partition("=")
                    entry[key] = float(value) if _is_float(value) else value
            phases.append(entry)
        elif parts[0] == "parameter_at_bound":
            scalars.setdefault("parameters_at_bounds", []).append(" ".join(parts[1:]))
        elif len(parts) >= 2:
            value = " ".join(parts[1:])
            scalars[parts[0]] = float(value) if _is_float(value) else value
    parameters = {}
    for line in parameters_text.splitlines():
        parts = line.split()
        if len(parts) == 2 and _is_float(parts[1]):
            parameters[parts[0]] = float(parts[1])
    result = {
        "scalars": scalars,
        "phases": phases,
        "parameters": parameters,
        "model": [float(v) for v in model_text.split()],
        "background": [float(v) for v in background_text.split()],
        "residual": [float(v) for v in residual_text.split()],
        "reflections": [],
        "history": [],
    }
    for line in reflections_text.splitlines():
        parts = line.split()
        if len(parts) >= 13:
            result["reflections"].append({
                "phase_id": parts[0],
                "hkl": (int(parts[1]), int(parts[2]), int(parts[3])),
                "two_theta_deg": float(parts[4]),
                "two_theta_no_shift_deg": float(parts[5]),
                "fwhm_deg": float(parts[6]),
                "intensity": float(parts[7]),
                "relative_intensity": float(parts[8]),
                "multiplicity": float(parts[9]),
                "overlap_group": float(parts[10]),
                "overlap_size": float(parts[11]),
                "lo": int(parts[12]),
            })
    for line in history_text.splitlines():
        parts = line.split()
        if len(parts) == 2:
            result["history"].append((float(parts[0]), float(parts[1])))
    return result


def _is_float(text: str) -> bool:
    try:
        float(text)
        return True
    except ValueError:
        return False


def run_experiment(binary: Path, config: dict[str, str], x, y, background, spectrum,
                  name: str) -> dict:
    """Прогоняет один эксперимент и возвращает разобранный результат."""
    WORK.mkdir(parents=True, exist_ok=True)
    input_path = WORK / ("exp_%s.in" % name)
    output_path = WORK / ("exp_%s.out" % name)
    build_input(config, x, y, background, spectrum, input_path)
    subprocess.run([str(binary), str(input_path), str(output_path)],
                   check=True, capture_output=True, text=True)
    result = parse_output(output_path)
    result["config"] = dict(config)
    result["name"] = name
    result["input_file"] = str(input_path.relative_to(ROOT))
    result["output_file"] = str(output_path.relative_to(ROOT))
    return result
