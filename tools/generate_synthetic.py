#!/usr/bin/env python3
"""Генератор синтетических дифрактограмм с фиксированным seed.

Генерирует демонстрационные образцы и отдельный файл с истинными параметрами
(``truth.json``). Истинный состав читают только тесты — аналитические CLI
получают исключительно измерения, конфиг и эталонную базу.

Запуск:
    python tools/generate_synthetic.py --out examples/data
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from xrdtoolkit.crystal import d_spacing, pseudo_voigt, two_theta_bragg  # noqa: E402
from xrdtoolkit.database import load_reference_db  # noqa: E402
from xrdtoolkit.utils import write_json  # noqa: E402

SEED = 20241126
WAVELENGTH_A = 1.5406
TWO_THETA_MIN = 10.0
TWO_THETA_MAX = 80.0
STEP_DEG = 0.01
K_SCHERRER = 0.9
SCALE_COUNTS = 20.0     # общий множитель площадей: counts·град


def williamson_hall_fwhm_deg(two_theta_deg, size_nm, strain, instrument_fwhm_deg,
                             wavelength_A=WAVELENGTH_A, K=K_SCHERRER):
    """FWHM (2θ,°) по модели Уильямсона–Холла (квадратичное суммирование)."""
    theta = np.radians(np.asarray(two_theta_deg, dtype=float) / 2.0)
    size_A = size_nm * 10.0
    size_term = K * wavelength_A / (size_A * np.cos(theta))
    strain_term = 4.0 * strain * np.tan(theta)
    beta = np.sqrt(size_term ** 2 + strain_term ** 2)
    inst = np.radians(instrument_fwhm_deg)
    return np.degrees(np.sqrt(beta ** 2 + inst ** 2))


def background_model(two_theta):
    """Гладкий «аморфный» фон: широкая колоколообразная зависимость."""
    x = np.asarray(two_theta, dtype=float)
    return 250.0 + 420.0 * np.exp(-((x - 48.0) / 22.0) ** 2) + 130.0 * np.exp(-((x - 18.0) / 9.0) ** 2)


def phase_areas(phase, weight, rir, scale=SCALE_COUNTS):
    """Абсолютные площади отражений фазы: A = w·RIR·scale·(I_ref/100)."""
    areas = []
    for refl in phase.reflections:
        area = weight * rir * scale * (refl.relative_intensity / 100.0)
        areas.append(area)
    return areas


def build_sample(name, phases, db, size_nm, strain, instrument_fwhm_deg,
                 two_theta, rng, amorphous_fraction=0.0, halo_center=35.0,
                 halo_fwhm=18.0, counts=True):
    """Собирает идеальный профиль и добавляет пуассоновский шум."""
    profile = background_model(two_theta)
    reflections = []
    crystalline_area = 0.0
    for phase, weight in phases:
        rir = phase.rir or 0.0
        areas = phase_areas(phase, weight, rir)
        for refl, area in zip(phase.reflections, areas):
            d = d_spacing(phase.crystal_system, phase.cell, refl.hkl)
            tt = two_theta_bragg(d, WAVELENGTH_A)
            if tt is None:
                continue
            fwhm = float(williamson_hall_fwhm_deg(tt, size_nm, strain, instrument_fwhm_deg))
            profile = profile + area * pseudo_voigt(two_theta, tt, fwhm, 0.5)
            crystalline_area += area
            reflections.append({
                "phase_id": phase.phase_id,
                "hkl": list(refl.hkl),
                "d_A": d,
                "two_theta_calc_deg": tt,
                "area_counts_deg": area,
                "fwhm_deg": fwhm,
            })
    halo = None
    if amorphous_fraction > 0:
        halo_area = crystalline_area * amorphous_fraction / (1.0 - amorphous_fraction)
        sigma = halo_fwhm / 2.3548200450309493
        profile = profile + halo_area * np.exp(
            -0.5 * ((two_theta - halo_center) / sigma) ** 2) / (sigma * math.sqrt(2 * math.pi))
        halo = {
            "fraction_of_total": amorphous_fraction,
            "area_counts_deg": halo_area,
            "center_deg": halo_center,
            "fwhm_deg": halo_fwhm,
        }

    if counts:
        observed = rng.poisson(np.clip(profile, 0, None)).astype(float)
        noise_model = "poisson"
    else:
        sigma = np.sqrt(np.clip(profile, 1, None))
        observed = profile + rng.normal(0.0, 1.0, size=profile.shape) * sigma
        noise_model = "gaussian_counts"
    return observed, reflections, crystalline_area, halo, noise_model


def write_xy(path: Path, two_theta, counts, sigma):
    with path.open("w", encoding="utf-8") as fh:
        fh.write("# xrdtoolkit synthetic diffraction profile\n")
        fh.write("# columns: 2theta_deg  counts  sigma\n")
        for x, y, s in zip(two_theta, counts, sigma):
            fh.write(f"{x:.5f} {y:.1f} {s:.3f}\n")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Генератор синтетических дифрактограмм")
    parser.add_argument("--out", default=str(ROOT / "examples" / "data"))
    parser.add_argument("--db", default=str(ROOT / "data" / "reference_db.csv"))
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args(argv)

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    db = {p.phase_id: p for p in load_reference_db(Path(args.db))}

    two_theta = np.arange(TWO_THETA_MIN, TWO_THETA_MAX + STEP_DEG / 2, STEP_DEG)
    truth = {
        "generator": "tools/generate_synthetic.py",
        "seed": args.seed,
        "wavelength_A": WAVELENGTH_A,
        "two_theta_range_deg": [TWO_THETA_MIN, TWO_THETA_MAX],
        "step_deg": STEP_DEG,
        "scherrer_K": K_SCHERRER,
        "scale_counts": SCALE_COUNTS,
        "samples": {},
    }

    # --- образец 1: однофазный ------------------------------------------------
    rng = np.random.default_rng(args.seed)
    nacl = db["SYN-NACL"]
    counts, reflections, area, halo, noise = build_sample(
        "demo_single_nacl", [(nacl, 1.0)], db, size_nm=60.0, strain=3.0e-4,
        instrument_fwhm_deg=0.03, two_theta=two_theta, rng=rng,
    )
    write_xy(out_dir / "demo_single_nacl.xy", two_theta, counts, np.sqrt(np.maximum(counts, 1)))
    truth["samples"]["demo_single_nacl"] = {
        "file": "demo_single_nacl.xy",
        "noise_model": noise,
        "phases": [{"phase_id": "SYN-NACL", "weight": 1.0, "rir": nacl.rir,
                    "size_nm": 60.0, "strain": 3.0e-4}],
        "instrument_fwhm_deg": 0.03,
        "crystalline_area_counts_deg": area,
        "amorphous": halo,
        "reflections": reflections,
    }

    # --- образец 2: двухфазная смесь 70/30 -------------------------------------
    rng = np.random.default_rng(args.seed + 1)
    qz = db["SYN-QZ"]
    counts, reflections, area, halo, noise = build_sample(
        "demo_mix_70_30", [(nacl, 0.70), (qz, 0.30)], db, size_nm=55.0, strain=3.0e-4,
        instrument_fwhm_deg=0.03, two_theta=two_theta, rng=rng,
    )
    write_xy(out_dir / "demo_mix_70_30.xy", two_theta, counts, np.sqrt(np.maximum(counts, 1)))
    truth["samples"]["demo_mix_70_30"] = {
        "file": "demo_mix_70_30.xy",
        "noise_model": noise,
        "phases": [
            {"phase_id": "SYN-NACL", "weight": 0.70, "rir": nacl.rir,
             "size_nm": 55.0, "strain": 3.0e-4},
            {"phase_id": "SYN-QZ", "weight": 0.30, "rir": qz.rir,
             "size_nm": 55.0, "strain": 3.0e-4},
        ],
        "instrument_fwhm_deg": 0.03,
        "crystalline_area_counts_deg": area,
        "amorphous": halo,
        "reflections": reflections,
    }

    # --- образец 3: кристаллическая фаза + аморфное гало ----------------------
    rng = np.random.default_rng(args.seed + 2)
    counts, reflections, area, halo, noise = build_sample(
        "demo_mixed_amorphous", [(nacl, 0.60)], db, size_nm=70.0, strain=2.0e-4,
        instrument_fwhm_deg=0.03, two_theta=two_theta, rng=rng,
        amorphous_fraction=0.40, halo_center=34.0, halo_fwhm=16.0,
    )
    write_xy(out_dir / "demo_mixed_amorphous.xy", two_theta, counts,
             np.sqrt(np.maximum(counts, 1)))
    truth["samples"]["demo_mixed_amorphous"] = {
        "file": "demo_mixed_amorphous.xy",
        "noise_model": noise,
        "phases": [{"phase_id": "SYN-NACL", "weight": 0.60, "rir": nacl.rir,
                    "size_nm": 70.0, "strain": 2.0e-4}],
        "instrument_fwhm_deg": 0.03,
        "crystalline_area_counts_deg": area,
        "amorphous": halo,
        "reflections": reflections,
    }

    # --- образец 4: повреждённый файл (для проверки обработки пакетов) -------
    rng = np.random.default_rng(args.seed + 3)
    counts, reflections, area, halo, noise = build_sample(
        "demo_broken", [(nacl, 1.0)], db, size_nm=60.0, strain=3.0e-4,
        instrument_fwhm_deg=0.03, two_theta=two_theta, rng=rng,
    )
    broken = counts.copy()
    broken[1000] = float("nan")
    with (out_dir / "demo_broken.xy").open("w", encoding="utf-8") as fh:
        fh.write("# deliberately corrupted file: NaN value and duplicated angle\n")
        for i, (x, y) in enumerate(zip(two_theta, broken)):
            if i == 2000:
                fh.write(f"{two_theta[1999]:.5f} {y:.1f} {math.sqrt(max(y, 1.0)):.3f}\n")
            fh.write(f"{x:.5f} {y:.1f} {math.sqrt(max(y, 1.0)):.3f}\n")
    truth["samples"]["demo_broken"] = {
        "file": "demo_broken.xy",
        "noise_model": noise,
        "phases": [{"phase_id": "SYN-NACL", "weight": 1.0, "rir": nacl.rir}],
        "defect": "NaN в строке 1001 и повтор угла 2θ в строке 2002",
        "expected_status": "error",
    }

    write_json(out_dir / "truth.json", truth)
    print(f"Сгенерировано в {out_dir}:")
    for name in sorted(truth["samples"]):
        print(f"  {truth['samples'][name]['file']}")
    print(f"  truth.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
