#!/usr/bin/env python3
"""Сверка количественного анализа: эталонный Python ↔ ядро C++.

Проверяется одна и та же формула Хиллу–Хоуарда:

    w_i = (S_i / RIR_i) / Σ_j (S_j / RIR_j),

где S_i — масштабный коэффициент фазы (подгонка уточнённых площадей
отражений к эталонным интенсивностям методом наименьших квадратов), а
RIR_i — коэффициент рассеяния фазы в соглашении I/Ic (корунд = 100).

Эталонная сторона — конвейер Python (xrdtoolkit.refine + формула из
xrdtoolkit.analyze), сторона ядра — команда `xrd-core refine`. Обе стороны
вычисляют доли из площадей собственных уточнений Le Bail, поэтому сравнивается
согласованность методов, а не совпадение чисел до последнего знака.

Запуск:
    .venv/bin/python tools/compare_quantify.py
    .venv/bin/python tools/compare_quantify.py --binary build/core/xrd-core
    .venv/bin/python tools/compare_quantify.py --out /tmp/quantify.json
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

import numpy as np  # noqa: E402

TOLERANCE_PP = 1.0   # допустимое расхождение массовых долей, процентные пункты


# --- Данные -------------------------------------------------------------------


def load_profile(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Читает текстовый профиль (2θ, интенсивность)."""
    from xrdtoolkit.io_profiles import read_text_profile

    data = read_text_profile(path)
    return np.asarray(data["x"], float), np.asarray(data["y"], float)


def load_model(path: Path) -> list[dict]:
    """Читает JSON-модель фаз."""
    raw = json.loads(path.read_text(encoding="utf-8"))
    phases = raw.get("phases", raw if isinstance(raw, list) else [])
    if not phases:
        raise SystemExit(f"В модели {path.name} нет фаз")
    return phases


def load_rir(database: Path) -> dict[str, tuple[float, str]]:
    """Коэффициент рассеяния (I/Ic) по базе эталонов: phase_id → (RIR, источник)."""
    out: dict[str, tuple[float, str]] = {}
    if not database.exists():
        return out
    with database.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            phase_id = (row.get("phase_id") or "").strip()
            raw = (row.get("rir") or "").strip()
            if not phase_id or not raw:
                continue
            try:
                value = float(raw)
            except ValueError:
                continue
            if value <= 0:
                continue
            # Источник не выдумывается: если колонки rir_source нет, он пустой.
            source = (row.get("rir_source") or "").strip()
            out.setdefault(phase_id, (value, source))
    return out


def truth_weights(truth_path: Path, sample: str) -> dict[str, float]:
    """Истинные массовые доли из файла истинных параметров (только для проверки)."""
    if not truth_path.exists():
        return {}
    data = json.loads(truth_path.read_text(encoding="utf-8"))
    item = (data.get("samples") or {}).get(sample) or {}
    out: dict[str, float] = {}
    for phase in item.get("phases", []):
        out[str(phase.get("phase_id"))] = 100.0 * float(phase.get("weight", 0.0))
    return out


def phases_for_cpp(phases: list[dict], rir: dict[str, tuple[float, str]]) -> dict:
    """Модель фаз в формате контракта §4 для ядра (с коэффициентом рассеяния)."""
    out = []
    for phase in phases:
        cell = phase.get("cell") or {}
        a = float(cell.get("a", 1.0))
        item = {
            "phase_id": str(phase.get("phase_id", "phase")),
            "name": str(phase.get("name", "")),
            "source": str(phase.get("source", "user")),
            "system": str(phase.get("crystal_system", "cubic")).lower(),
            "cell": {
                "a": a,
                "b": float(cell.get("b", a)),
                "c": float(cell.get("c", a)),
                "alpha": float(cell.get("alpha", 90.0)),
                "beta": float(cell.get("beta", 90.0)),
                "gamma": float(cell.get("gamma", 90.0)),
            },
            "hkl": [[int(v) for v in h] for h in (phase.get("hkl") or [])],
            "reference_intensities": [float(v) for v in
                                      (phase.get("reference_intensities") or [])],
        }
        phase_id = item["phase_id"]
        if phase_id in rir:
            value, source = rir[phase_id]
            item["rir"] = {"value": value}
            if source:
                item["rir"]["source"] = source
        else:
            item["rir"] = {"value": None, "reason": "нет коэффициента рассеяния"}
        out.append(item)
    return {"phases": out}


# --- Эталонная сторона (Python) ------------------------------------------------


def python_refine(x: np.ndarray, y: np.ndarray, phases: list[dict],
                  background: np.ndarray) -> dict:
    """Полнопрофильное уточнение эталонным конвейером Python."""
    from xrdtoolkit.refine import refine_pattern

    py_phases = []
    for phase in phases:
        item = dict(phase)
        item["cell_refine"] = {"a": {"refine": False}}
        py_phases.append(item)

    cfg = {
        "wavelength_A": 1.5406,
        "refine": {
            "method": "le_bail",
            "profile": {"model": "pseudo_voigt", "mixing": 0.5,
                        "mixing_refine": False},
            "width": {"model": "constant_fwhm", "fwhm_deg": 0.15},
            "background": {"mode": "model"},
            "zero_shift": {"value": 0.0, "refine": False},
            "overlap_tolerance_deg": 0.15,
            "le_bail_inner_iterations": 8,
            "max_iterations": 200,
            "output_threshold": 0.2,
            "counts": False,
        },
    }
    return refine_pattern(x, y, py_phases, cfg, sigma=None, background=background)


def python_quantify(result: dict, phases: list[dict],
                    rir: dict[str, tuple[float, str]]) -> dict:
    """Массовые доли по уточнённым площадям — как в analyze.quantify (measure=area)."""
    intensities = np.asarray(result["intensities"], float)
    reflections = result["reflections"]
    scales: dict[str, float] = {}
    for phase in phases:
        phase_id = str(phase.get("phase_id"))
        ref_by_hkl = {
            tuple(int(v) for v in hkl): float(value)
            for hkl, value in zip(phase.get("hkl") or [],
                                  phase.get("reference_intensities") or [])
        }
        numerator = denominator = 0.0
        for refl, area in zip(reflections, intensities):
            if str(refl.get("phase_id")) != phase_id:
                continue
            reference = ref_by_hkl.get(tuple(int(v) for v in refl.get("hkl") or []), 0.0)
            if not reference > 0.0:
                continue
            numerator += float(area) * reference
            denominator += reference * reference
        scales[phase_id] = numerator / denominator if denominator > 0.0 else 0.0

    rows = []
    total = 0.0
    for phase in phases:
        phase_id = str(phase.get("phase_id"))
        if phase_id not in rir:
            rows.append({"phase_id": phase_id, "w_percent": None,
                         "status": "unavailable",
                         "reason": "нет коэффициента рассеяния",
                         "scale": scales.get(phase_id, 0.0), "rir": None})
            continue
        value, source = rir[phase_id]
        rows.append({"phase_id": phase_id, "w_percent": None, "status": "pending",
                     "reason": None, "scale": scales.get(phase_id, 0.0),
                     "rir": value, "rir_source": source})
        total += scales.get(phase_id, 0.0) / value
    for row in rows:
        if row["status"] != "pending":
            continue
        if total > 0.0:
            row["w_percent"] = 100.0 * (row["scale"] / row["rir"]) / total
            row["status"] = "ok"
        else:
            row["status"] = "unavailable"
            row["reason"] = "нулевой знаменатель нормировки — доли не определены"
    return {"mode": "rir", "measure": "area", "scale_fit": "least_squares",
            "denominator": total, "rows": rows}


# --- Сторона ядра (C++) --------------------------------------------------------


def run_cli(binary: Path, args: list[str]) -> dict:
    """Запускает команду ядра и возвращает разобранный JSON."""
    proc = subprocess.run([str(binary), *args], capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(
            f"Ядро вернуло код {proc.returncode}: {proc.stderr.strip()[:400]}"
        )
    return json.loads(proc.stdout)


def core_quantify(report: dict) -> dict:
    """Достаёт количественный анализ из отчёта ядра."""
    quant = report.get("quantification") or {}
    rows = []
    for phase in report.get("phases", []):
        rows.append({
            "phase_id": str(phase.get("phase_id")),
            "w_percent": phase.get("w_percent"),
            "status": phase.get("quant_status"),
            "reason": phase.get("quant_reason"),
            "scale": phase.get("scale"),
            "rir": phase.get("rir"),
        })
    return {
        "mode": quant.get("mode"),
        "measure": quant.get("measure"),
        "scale_fit": quant.get("scale_fit"),
        "denominator": quant.get("denominator"),
        "rir_sources": quant.get("rir_sources"),
        "complete": quant.get("complete"),
        "rows": rows,
    }


# --- Сравнение ----------------------------------------------------------------


def compare(profile: Path, model: Path, database: Path, truth: Path,
            binary: Path, degree: int, sample: str) -> dict:
    """Сравнивает массовые доли Python и ядра на одном образце."""
    x, y = load_profile(profile)
    phases = load_model(model)
    rir = load_rir(database)

    from xrdtoolkit.background import polynomial_background

    background = polynomial_background(x, y, degree=degree, iterations=12,
                                       exclude_sigma=1.5)

    work = Path(os.environ.get("TMPDIR", "/tmp")) / "xrd-quantify-compare"
    work.mkdir(parents=True, exist_ok=True)
    phases_path = work / "phases.json"
    phases_path.write_text(
        json.dumps(phases_for_cpp(phases, rir), ensure_ascii=False, indent=2),
        encoding="utf-8",
    )

    py_result = python_refine(x, y, phases, background)
    py_quant = python_quantify(py_result, phases, rir)

    args = ["refine", "--input", str(profile), "--phases", str(phases_path),
            "--background-method", "polynomial", "--background-degree", str(degree),
            "--fwhm", "0.15", "--mixing", "0.5", "--weights", "unit",
            "--method", "le_bail"]
    cpp_report = run_cli(binary, args)
    cpp_quant = core_quantify(cpp_report)

    truth_map = truth_weights(truth, sample)

    rows = []
    worst = 0.0
    for py_row in py_quant["rows"]:
        phase_id = py_row["phase_id"]
        cpp_row = next((r for r in cpp_quant["rows"] if r["phase_id"] == phase_id), None)
        py_w = py_row["w_percent"]
        cpp_w = cpp_row["w_percent"] if cpp_row else None
        diff = (abs(float(py_w) - float(cpp_w))
                if py_w is not None and cpp_w is not None else None)
        if diff is not None:
            worst = max(worst, diff)
        rows.append({
            "phase_id": phase_id,
            "python": py_w,
            "core": cpp_w,
            "abs_diff_pp": diff,
            "python_scale": py_row["scale"],
            "core_scale": cpp_row["scale"] if cpp_row else None,
            "rir": py_row["rir"],
            "rir_source": py_row.get("rir_source"),
            "truth": truth_map.get(phase_id),
            "status": py_row["status"],
            "reason": py_row["reason"],
        })

    return {
        "profile": str(profile),
        "model": str(model),
        "binary": str(binary),
        "python": py_quant,
        "core": cpp_quant,
        "core_metrics": {
            "Rp": (cpp_report.get("metrics") or {}).get("Rp"),
            "Rwp": (cpp_report.get("metrics") or {}).get("Rwp"),
        },
        "truth": truth_map,
        "rows": rows,
        "max_abs_diff_pp": worst,
        "checks": {
            "доли посчитаны обеими сторонами": all(
                r["python"] is not None and r["core"] is not None for r in rows
            ),
            f"расхождение долей не больше {TOLERANCE_PP:.1f} п.п.":
                worst <= TOLERANCE_PP,
            "сумма долей ядра равна 100 %": abs(sum(
                float(r["core"]) for r in rows if r["core"] is not None) - 100.0) < 1e-6,
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Сверка количественного анализа Python ↔ ядро C++")
    parser.add_argument("--profile",
                        default=str(REPO / "examples/data/demo_mix_70_30.xy"),
                        help="файл профиля")
    parser.add_argument("--model",
                        default=str(REPO / "examples/models/model_mix.json"),
                        help="модель фаз")
    parser.add_argument("--database", default=str(REPO / "data/reference_db.csv"),
                        help="база эталонов (источник коэффициентов рассеяния)")
    parser.add_argument("--truth", default=str(REPO / "examples/data/truth.json"),
                        help="истинные доли (только для проверки)")
    parser.add_argument("--sample", default="demo_mix_70_30",
                        help="имя образца в файле истинных параметров")
    parser.add_argument("--binary", default=str(REPO / "build/core/xrd-core"),
                        help="исполняемый файл ядра")
    parser.add_argument("--degree", type=int, default=8,
                        help="степень полинома фона")
    parser.add_argument("--out", default="", help="файл для JSON-отчёта")
    args = parser.parse_args()

    report = compare(Path(args.profile), Path(args.model), Path(args.database),
                     Path(args.truth), Path(args.binary), args.degree, args.sample)

    print(f"Сверка количественного анализа: {Path(args.profile).name}")
    print("=" * 78)
    header = f"{'фаза':<14}{'RIR':>8}{'Python, %':>12}{'ядро, %':>12}{'Δ, п.п.':>10}{'истина, %':>12}"
    print(header)
    print("-" * 78)
    for row in report["rows"]:
        def show(value, digits=3):
            if value is None:
                return "н/д"
            return f"{float(value):.{digits}f}"

        print(f"{row['phase_id']:<14}{show(row['rir'], 2):>8}"
              f"{show(row['python']):>12}{show(row['core']):>12}"
              f"{show(row['abs_diff_pp']):>10}{show(row['truth'], 1):>12}")
    print("-" * 78)
    print(f"Rwp ядра: {report['core_metrics']['Rwp']}")
    print(f"Максимальное расхождение долей: {report['max_abs_diff_pp']:.4f} п.п.")
    print("Проверки:")
    ok = True
    for name, value in report["checks"].items():
        print(f"  [{'OK' if value else 'ОШИБКА'}] {name}")
        ok = ok and bool(value)

    if args.out:
        Path(args.out).write_text(
            json.dumps(report, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
        )
        print(f"Отчёт: {args.out}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
