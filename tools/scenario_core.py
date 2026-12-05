#!/usr/bin/env python3
"""Сквозная проверка вычислительного ядра на демонстрационных данных.

Прогоняет весь путь, который требует ТЗ, через командную строку ядра C++:

  1. чтение профиля (.xy или .mdi) с разбором заголовка;
  2. расчёт фона полиномом Лежандра;
  3. поиск пиков над фоном;
  4. полнопрофильное уточнение по модели из двух фаз;
  5. оценка кандидатов по пробной подгонке (рекомендация фазы).

На образце demo_mix_70_30 (70 % NaCl + 30 % цинковый блеск) ожидается,
что рекомендованной окажется вторая фаза, а первая будет отклонена как
ambiguous (улучшение ниже порога).

    .venv/bin/python tools/scenario_core.py
    .venv/bin/python tools/scenario_core.py --binary core/bin/xrd-core --out /tmp/scenario.json
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))


def build_binary(target: Path) -> Path:
    """Собирает ядро с движком уточнения, если готового исполняемого файла нет."""
    sources = [
        "src/json.cpp", "src/csv.cpp", "src/linalg.cpp", "src/profile.cpp",
        "src/background.cpp", "src/peaks.cpp", "src/metrics.cpp",
        "src/space_groups.cpp", "src/element_tables.cpp", "src/scattering.cpp",
        "src/crystal.cpp", "src/cif.cpp", "src/reference.cpp",
        "src/absorption.cpp", "src/quantify.cpp",
        "src/engine.cpp", "src/cli.cpp",
    ]
    core = REPO / "core"
    driver = target.parent / "scenario_cli_driver.cpp"
    driver.write_text(
        '#include "xrd/cli.hpp"\n'
        "int main(int argc, char** argv) { return xrd::runCli(argc, argv); }\n",
        encoding="utf-8",
    )
    cmd = [
        "g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Wpedantic",
        "-DXRD_WITH_ENGINE", f"-I{core / 'include'}",
        *[str(core / s) for s in sources],
        str(driver), "-o", str(target),
    ]
    subprocess.run(cmd, check=True)
    return target


def run_cli(binary: Path, args: list[str]) -> dict:
    """Запускает команду ядра и возвращает разобранный JSON."""
    proc = subprocess.run([str(binary), *args], capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(
            f"Ядро вернуло код {proc.returncode}: {proc.stderr.strip()[:400]}"
        )
    return json.loads(proc.stdout)


def phases_payload(model: dict, only: list[str] | None = None) -> dict:
    """Переводит учебную модель в формат контракта §4."""
    out = []
    for phase in model.get("phases", []):
        if only is not None and phase.get("phase_id") not in only:
            continue
        cell = phase.get("cell") or {}
        a = float(cell.get("a", 1.0))
        out.append({
            "phase_id": phase.get("phase_id", "phase"),
            "name": phase.get("name", ""),
            "source": phase.get("source", "examples/models"),
            "system": phase.get("crystal_system", "cubic"),
            "cell": {
                "a": a, "b": float(cell.get("b", a)), "c": float(cell.get("c", a)),
                "alpha": float(cell.get("alpha", 90.0)),
                "beta": float(cell.get("beta", 90.0)),
                "gamma": float(cell.get("gamma", 90.0)),
            },
            "hkl": [[int(v) for v in h] for h in (phase.get("hkl") or [])],
            "reference_intensities": [float(v) for v in
                                      (phase.get("reference_intensities") or [])],
            "rir": phase.get("rir"),
        })
    return {"phases": out}


def main() -> int:
    parser = argparse.ArgumentParser(description="Сквозная проверка ядра C++")
    parser.add_argument("--profile",
                        default=str(REPO / "examples/data/demo_mix_70_30.xy"),
                        help="файл профиля")
    parser.add_argument("--model",
                        default=str(REPO / "examples/models/model_mix.json"),
                        help="модель фаз")
    parser.add_argument("--binary", default="", help="исполняемый файл ядра")
    parser.add_argument("--out", default="", help="файл для JSON-отчёта")
    args = parser.parse_args()

    profile = Path(args.profile).resolve()
    model_path = Path(args.model).resolve()
    if args.binary:
        binary = Path(args.binary).resolve()
    else:
        binary = Path(os.environ.get("TMPDIR", "/tmp")) / "xrd-core-scenario"
        build_binary(binary)

    model = json.loads(model_path.read_text(encoding="utf-8"))
    ids = [p["phase_id"] for p in model.get("phases", [])]
    work = Path(os.environ.get("TMPDIR", "/tmp")) / "xrd-scenario"
    work.mkdir(parents=True, exist_ok=True)
    all_path = work / "phases_all.json"
    first_path = work / "phases_first.json"
    all_path.write_text(json.dumps(phases_payload(model), ensure_ascii=False),
                        encoding="utf-8")
    first_path.write_text(
        json.dumps(phases_payload(model, only=[ids[0]]), ensure_ascii=False),
        encoding="utf-8")

    report: dict = {"profile": str(profile), "model": str(model_path), "steps": []}

    # 1. профиль
    prof = run_cli(binary, ["profile", "--input", str(profile)])
    step = {
        "step": "чтение профиля",
        "n_points": prof.get("n_points"),
        "range_deg": prof.get("two_theta_range_deg"),
        "step_deg": prof.get("step_deg"),
        "wavelength": prof.get("wavelength"),
        "monochromator": prof.get("monochromator"),
        "sigma": prof.get("sigma"),
        "sigma_reason": prof.get("sigma_reason"),
        "tail": prof.get("tail"),
    }
    report["steps"].append(step)
    print("1. Профиль")
    print(f"   точек: {step['n_points']}, диапазон: {step['range_deg']}, "
          f"шаг: {step['step_deg']}°")
    print(f"   излучение: {json.dumps(step['wavelength'], ensure_ascii=False)}")
    print(f"   σ: {step['sigma']} — {step['sigma_reason']}")

    # 2. фон
    bg = run_cli(binary, ["background", "--input", str(profile),
                          "--method", "polynomial", "--degree", "8"])
    step = {"step": "фон", "method": bg.get("method"),
            "n_points": len(bg.get("background_intensity", []))}
    report["steps"].append(step)
    print(f"2. Фон: метод {step['method']}, точек {step['n_points']}")

    # 3. пики
    peaks = run_cli(binary, ["peaks", "--input", str(profile),
                             "--background-method", "polynomial"])
    found = peaks.get("peaks", [])
    step = {"step": "пики", "n_peaks": len(found),
            "peaks": [{"two_theta_deg": p.get("two_theta_deg"),
                        "fwhm_deg": p.get("fwhm_deg"),
                        "d_A": p.get("d_A"),
                        "snr": p.get("snr")} for p in found[:8]]}
    report["steps"].append(step)
    print(f"3. Пики: найдено {step['n_peaks']}")
    for p in step["peaks"][:5]:
        def show(value, fmt=".4f"):
            # Недоступные значения приходят как null — печатаем «н/д».
            if value is None:
                return "н/д"
            try:
                return format(value, fmt)
            except (TypeError, ValueError):
                return str(value)
        print(f"   2θ={show(p['two_theta_deg'], '.3f')}°  "
              f"FWHM={show(p['fwhm_deg'])}°  "
              f"d={show(p['d_A'])} Å  SNR={show(p['snr'], '.1f')}")

    # 4. уточнение по двум фазам
    refined = run_cli(binary, ["refine", "--input", str(profile),
                               "--phases", str(all_path),
                               "--background-method", "polynomial"])
    metrics = refined.get("metrics", {})
    step = {"step": "уточнение", "metrics": metrics,
            "optimizer": refined.get("optimizer"),
            "cells": refined.get("cells"),
            "phases": refined.get("phases"),
            "metrics_reasons": refined.get("metrics_reasons")}
    report["steps"].append(step)
    print("4. Уточнение (две фазы)")
    print(f"   Rp={metrics.get('Rp'):.5f}  Rwp={metrics.get('Rwp'):.5f}  "
          f"RMSE={metrics.get('RMSE'):.3f}")
    print(f"   χ²={metrics.get('chi2')}  GOF={metrics.get('GOF')}  "
          f"Rexp={metrics.get('Rexp')}")
    for name, reason in (refined.get("metrics_reasons") or {}).items():
        print(f"   {name}: {reason}")
    print(f"   оптимизатор: {refined.get('optimizer', {}).get('status')}, "
          f"итераций {refined.get('optimizer', {}).get('n_iterations')}, "
          f"причина «{refined.get('optimizer', {}).get('stop_reason')}»")

    # 5. оценка кандидатов: активна первая фаза, кандидаты — обе
    ranked = run_cli(binary, ["rank", "--input", str(profile),
                              "--candidates", str(all_path),
                              "--active", str(first_path),
                              "--min-delta-rwp", "1.0"])
    candidates = ranked.get("candidates", [])
    step = {"step": "кандидаты", "candidates": candidates}
    report["steps"].append(step)
    print("5. Кандидаты (решение по улучшению совместной подгонки)")
    for cand in candidates:
        trial = cand.get("trial", {})
        print(f"   {cand.get('phase_id')}: {cand.get('decision')} — "
              f"Rwp {trial.get('rwp_before', 0):.5f} → "
              f"{trial.get('rwp_after', 0):.5f} "
              f"(Δ {trial.get('delta_rwp_percent_points', 0):.2f} п.п.), "
              f"новых линий {trial.get('n_newly_explained')}, "
              f"эксклюзивных {trial.get('n_exclusive')}")
        print(f"      причина: {cand.get('decision_reason')}")

    if args.out:
        Path(args.out).write_text(
            json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"\nОтчёт: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
