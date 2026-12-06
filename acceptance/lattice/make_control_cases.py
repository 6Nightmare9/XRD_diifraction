#!/usr/bin/env python3
"""Три контрольных случая для проверки последовательного подбора фаз.

Случаи строятся ЗАРАНЕЕ и воспроизводимо (фиксированный seed, фиксированные
модели, фиксированный шум); истина записывается в truth.json и читается
только отчётом, а не подбором.

1. single_with_twin — однофазный образец, в пуле лежит почти неотличимая
   копия той же структуры (дубликат CIF). Ожидание: улучшение одинаково у
   обоих, поэтому решение «ambiguous», а подбор останавливается с причиной.
2. single_clean — тот же однофазный образец без дубликата: фаза принимается,
   подбор останавливается по правилу (улучшения больше нет).
3. mix_known_second — смесь двух известных фаз: вторая фаза находится и
   добавляется, доли по массе восстанавливаются.
4. mix_weak_overlap — смесь с слабой фазой, линии которой перекрываются линиями
   сильной фазы: улучшение может быть заметным, но независимых линий мало,
   поэтому фаза не принимается, и видна причина остановки.

Запуск:
    PYTHONPATH=. python3 acceptance/lattice/make_control_cases.py --out-dir acceptance/lattice/control_cases
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from xrdtoolkit.crystal import d_spacing, pseudo_voigt, two_theta_bragg  # noqa: E402

SEED = 20241205
WAVELENGTH_A = 1.5406
TWO_THETA_MIN = 10.0
TWO_THETA_MAX = 80.0
STEP_DEG = 0.01
FWHM_DEG = 0.12
MIXING = 0.5
PEAK_TO_BACKGROUND = 8.0   # во сколько раз самая сильная линия выше фона

# Модели фаз берутся из коллекции CIF: истина тогда — ровно то, что в файле,
# и никакой «правдой» не подменяется.
# Доли ЗАДАЮТСЯ ПО ПЛОЩАДИ ЛИНИЙ (то, что видно в профиле). Массовые доли
# после этого однозначны: w_i ∝ (доля площади)_i / RIR_i (Хилл–Хоуард),
# и ожидаемые значения записываются в truth.json.
CASES = {
    "single_with_twin": {
        "phases": [("05_CoFe2O4_spinel", 1.0)],
        "twin_of": "05_CoFe2O4_spinel",
    },
    "single_clean": {
        "phases": [("05_CoFe2O4_spinel", 1.0)],
    },
    "mix_known_second": {
        "phases": [("05_CoFe2O4_spinel", 0.70), ("44_MgO_periclase", 0.30)],
    },
    "mix_weak_overlap": {
        "phases": [("05_CoFe2O4_spinel", 0.92), ("15_Co3O4_spinel", 0.08)],
    },
}


def background_model(two_theta):
    x = np.asarray(two_theta, dtype=float)
    return 120.0 + 260.0 * np.exp(-((x - 45.0) / 20.0) ** 2)


def load_phase_model(binary, cif_path):
    """Читает эталон фазы из CIF ядром (тот же путь, что и в рабочей программе)."""
    out_path = cif_path + ".phases.json"
    command = [binary, "cif", "--input", cif_path, "--phases-out", out_path,
               "--wavelength", str(WAVELENGTH_A)]
    completed = subprocess.run(command, capture_output=True, text=True)
    if completed.returncode != 0 or not os.path.exists(out_path):
        raise RuntimeError("не удалось прочитать CIF %s: %s" % (cif_path, completed.stderr[-300:]))
    with open(out_path, encoding="utf-8") as stream:
        phases = json.load(stream)["phases"]
    os.remove(out_path)
    if not phases:
        raise RuntimeError("ядро не вернуло ни одной фазы для %s" % cif_path)
    return phases[0]


def build_profile(models, weights, two_theta, rng):
    """Профиль смеси: фон + псевдо-Войги по линиям фаз + пуассоновский шум.

    Доли линий задаются по площади (наблюдаемая величина). Общий множитель
    выбирается ОДИН раз для всех фаз так, чтобы высота самой сильной линии была
    в PEAK_TO_BACKGROUND раз выше фона: иначе либо шум полностью съедает слабые
    линии, либо подгонка становится тривиальной и пороги решения теряют смысл.
    """
    background = background_model(two_theta)
    crystalline = np.zeros_like(two_theta)
    for (phase, weight) in zip(models, weights):
        cell = phase["cell"]
        intensities = phase.get("reference_intensities") or []
        for index, hkl in enumerate(phase.get("hkl") or []):
            d = d_spacing(phase["system"], cell, tuple(hkl))
            tt = two_theta_bragg(d, WAVELENGTH_A)
            if tt is None or not (TWO_THETA_MIN <= tt <= TWO_THETA_MAX):
                continue
            rel = intensities[index] if index < len(intensities) else 100.0
            # Площадь пропорциональна w·RIR·(I/Ic,max) — так доля по
            # Хиллу–Хоуарду восстанавливается из профиля.
            area = weight * (rel / 100.0)
            crystalline = crystalline + area * pseudo_voigt(two_theta, tt, FWHM_DEG, MIXING)
    # Общий множитель: высота самой сильной линии в PEAK_TO_BACKGROUND раз
    # выше максимума фона.
    peak = float(np.max(crystalline)) if crystalline.size else 0.0
    target = PEAK_TO_BACKGROUND * float(np.max(background))
    scale = (target / peak) if peak > 0.0 else 1.0
    profile = background + scale * crystalline
    observed = rng.poisson(np.clip(profile, 0, None)).astype(float)
    return observed, profile


def write_xy(path, two_theta, counts):
    with open(path, "w", encoding="utf-8") as stream:
        stream.write("# контрольный случай последовательного подбора фаз\n")
        stream.write("# columns: 2theta_deg  counts  sigma\n")
        for x, y in zip(two_theta, counts):
            sigma = math.sqrt(max(y, 1.0))
            stream.write("%.5f %.1f %.3f\n" % (x, y, sigma))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--binary", default=os.path.join(ROOT, "build", "core", "xrd-core"))
    parser.add_argument("--out-dir", default=os.path.join(ROOT, "acceptance", "lattice",
                                                          "control_cases"))
    args = parser.parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)

    two_theta = np.arange(TWO_THETA_MIN, TWO_THETA_MAX + STEP_DEG / 2, STEP_DEG)
    truth = {
        "generator": "acceptance/lattice/make_control_cases.py",
        "seed": SEED,
        "wavelength_A": WAVELENGTH_A,
        "two_theta_range_deg": [TWO_THETA_MIN, TWO_THETA_MAX],
        "step_deg": STEP_DEG,
        "fwhm_deg": FWHM_DEG,
        "mixing": MIXING,
        "peak_to_background": PEAK_TO_BACKGROUND,
        "noise_model": "poisson",
        "cases": {},
    }

    for name, spec in CASES.items():
        models = []
        weights = []
        for phase_id, weight in spec["phases"]:
            cif_path = os.path.join(ROOT, "data", "cif", "%s.cif" % phase_id)
            models.append(load_phase_model(args.binary, cif_path))
            weights.append(weight)
        rng = np.random.default_rng(SEED + len(truth["cases"]))
        observed, ideal = build_profile(models, weights, two_theta, rng)
        file_name = "%s.xy" % name
        write_xy(os.path.join(args.out_dir, file_name), two_theta, observed)
        # Ожидаемые массовые доли по Хиллу–Хоуарду: w_i ∝ доля_площади_i / RIR_i.
        rirs = [(p.get("rir") or {}).get("value") or 1.0 for p in models]
        shares = [w / rir for w, rir in zip(weights, rirs)]
        total = sum(shares) or 1.0
        expected_w = [100.0 * s / total for s in shares]
        truth["cases"][name] = {
            "file": file_name,
            "phases": [{"phase_id": p["phase_id"], "area_fraction": w,
                        "rir": rir, "expected_w_percent": ew,
                        "cell": p["cell"], "system": p["system"]}
                       for p, w, rir, ew in zip(models, weights, rirs, expected_w)],
            "twin_of": spec.get("twin_of"),
            "expectation": {
                "single_with_twin": "кандидаты-дубликаты неразличимы: решение "
                                    "ambiguous, подбор останавливается с причиной",
                "single_clean": "единственная фаза принимается, затем подбор "
                                "останавливается по правилу остановки",
                "mix_known_second": "принимаются обе фазы, доли 70/30 "
                                    "восстанавливаются по Хиллу–Хоуарду",
                "mix_weak_overlap": "слабая перекрытая фаза не принимается: "
                                    "недостаточно независимых линий",
            }[name],
        }

    truth_path = os.path.join(args.out_dir, "truth.json")
    with open(truth_path, "w", encoding="utf-8") as stream:
        json.dump(truth, stream, ensure_ascii=False, indent=1)
    print("Случаи: %s" % ", ".join(sorted(truth["cases"])))
    print("Истина: %s" % truth_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
