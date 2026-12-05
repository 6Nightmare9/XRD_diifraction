#!/usr/bin/env python3
"""Генератор синтетических файлов .mdi (формат STOE) и JSON-эталона к ним.

Файл .mdi создаётся ТОЧНО по описанному формату:

    File format: STOE .mdi
    Version: 1.0
    Sample: SrW N5
    Two theta range: 5.000 95.000 deg
    Two theta step: 0.020 deg
    Number of points: 4501
    Anode: cu 1.54184
    Monochromator: ON
    <интенсивность>            x4501 — только интенсивности, без sigma и весов
    -1 0 0                     — хвост файла

Профиль задаётся суммой гауссовых пиков на гладком фоне, шум — пуассоновский
(детерминированный, задаётся seed). JSON-эталон рядом с .mdi содержит истинную
ось и истинные интенсивности — по нему проверяется C++-порт.

Запуск:
    python legacy_mdi/make_mdi.py --out legacy_mdi/examples/SrW_N5_synthetic.mdi
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

try:  # пакетный импорт
    from .mdi_reference import TAIL_MARKER_TEXT
except ImportError:  # прямой запуск скрипта
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from mdi_reference import TAIL_MARKER_TEXT

# --- параметры по умолчанию (как в описании формата) --------------------------

DEFAULT_SEED = 20241202
DEFAULT_SAMPLE = "SrW N5"
DEFAULT_TWO_THETA_MIN = 5.0
DEFAULT_TWO_THETA_MAX = 95.0
DEFAULT_STEP_DEG = 0.02
DEFAULT_ANODE = "cu"
DEFAULT_WAVELENGTH_A = 1.54184
DEFAULT_MONOCHROMATOR = "ON"
FILE_FORMAT = "STOE .mdi"
FILE_VERSION = "1.0"

#: пики синтетического образца: (центр 2theta, высота, ширина sigma), град
DEFAULT_PEAKS: tuple[tuple[float, float, float], ...] = (
    (12.340, 1450.0, 0.055),
    (18.720, 820.0, 0.060),
    (24.510, 2150.0, 0.050),
    (29.880, 540.0, 0.070),
    (33.240, 1980.0, 0.055),
    (38.410, 740.0, 0.065),
    (43.120, 2560.0, 0.050),
    (47.630, 610.0, 0.075),
    (52.810, 1720.0, 0.060),
    (58.340, 900.0, 0.065),
    (63.720, 1310.0, 0.070),
    (69.410, 480.0, 0.080),
    (75.230, 1080.0, 0.075),
    (81.960, 530.0, 0.085),
    (88.640, 760.0, 0.090),
)

#: фон: (константа, амплитуда, центр, ширина), счётчики
DEFAULT_BACKGROUND = (260.0, 380.0, 46.0, 24.0)


def two_theta_axis(
    start_deg: float = DEFAULT_TWO_THETA_MIN,
    end_deg: float = DEFAULT_TWO_THETA_MAX,
    step_deg: float = DEFAULT_STEP_DEG,
) -> np.ndarray:
    """Истинная ось 2theta: start + i * step (та же формула, что и в читателе)."""
    count = int(round((end_deg - start_deg) / step_deg)) + 1
    return start_deg + np.arange(count, dtype=float) * step_deg


def gaussian_profile(
    two_theta: np.ndarray,
    peaks: tuple[tuple[float, float, float], ...] = DEFAULT_PEAKS,
    background: tuple[float, float, float, float] = DEFAULT_BACKGROUND,
) -> np.ndarray:
    """Сумма гауссовых пиков на гладком фоне (интенсивности в счётчиках)."""
    x = np.asarray(two_theta, dtype=float)
    profile = np.full(x.shape, float(background[0]), dtype=float)
    b0, b_amp, b_center, b_width = background
    profile = profile + b_amp * np.exp(-0.5 * ((x - b_center) / b_width) ** 2)
    for center, height, sigma in peaks:
        profile = profile + height * np.exp(-0.5 * ((x - center) / sigma) ** 2)
    return profile


def add_noise(profile: np.ndarray, seed: int = DEFAULT_SEED,
              noise: str = "poisson") -> np.ndarray:
    """Детерминированный шум: пуассоновский (по умолчанию) или гауссов."""
    rng = np.random.default_rng(seed)
    if noise == "poisson":
        return rng.poisson(np.clip(profile, 0.0, None)).astype(float)
    if noise == "gauss":
        sigma = np.sqrt(np.clip(profile, 1.0, None))
        return profile + rng.normal(0.0, 1.0, size=profile.shape) * sigma
    raise ValueError(f"неизвестный тип шума: {noise!r}")


def format_header(
    sample: str = DEFAULT_SAMPLE,
    start_deg: float = DEFAULT_TWO_THETA_MIN,
    end_deg: float = DEFAULT_TWO_THETA_MAX,
    step_deg: float = DEFAULT_STEP_DEG,
    n_points: int = 4501,
    anode: str = DEFAULT_ANODE,
    wavelength_A: float | None = DEFAULT_WAVELENGTH_A,
    monochromator: str | None = DEFAULT_MONOCHROMATOR,
) -> list[str]:
    """Строки заголовка .mdi (в порядке, зафиксированном спецификацией)."""
    lines = [
        f"File format: {FILE_FORMAT}",
        f"Version: {FILE_VERSION}",
        f"Sample: {sample}",
        f"Two theta range: {start_deg:.3f} {end_deg:.3f} deg",
        f"Two theta step: {step_deg:.3f} deg",
        f"Number of points: {n_points}",
    ]
    if anode and wavelength_A is not None:
        lines.append(f"Anode: {anode} {wavelength_A}")
    elif anode:
        lines.append(f"Anode: {anode}")
    elif wavelength_A is not None:
        lines.append(f"Wavelength: {wavelength_A}")
    if monochromator is not None:
        lines.append(f"Monochromator: {monochromator}")
    return lines


def write_mdi(
    path: Path,
    intensity: np.ndarray,
    header: list[str],
    tail: tuple[str, ...] = (TAIL_MARKER_TEXT,),
) -> Path:
    """Записывает .mdi: заголовок, тело интенсивностей, хвост."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        for line in header:
            fh.write(line + "\n")
        for value in intensity:
            fh.write(f"{float(value):.6f}\n")
        for line in tail:
            fh.write(line + "\n")
    return path


def write_truth_json(
    path: Path,
    meta: dict,
    two_theta: np.ndarray,
    intensity: np.ndarray,
) -> Path:
    """Записывает JSON-эталон: истинная ось и истинные интенсивности.

    Массивы записываются по одному значению в строке (удобно для diff и сверки).
    Значения интенсивностей совпадают с текстом .mdi до последнего знака.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    axis_text = ",\n".join(f"    {float(value)!r}" for value in two_theta)
    data_text = ",\n".join(f"    {float(value)!r}" for value in intensity)
    meta_text = json.dumps(meta, ensure_ascii=False, indent=2).replace("\n", "\n  ")
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("{\n")
        fh.write(f"  \"meta\": {meta_text},\n")
        fh.write(f"  \"two_theta_deg\": [\n{axis_text}\n  ],\n")
        fh.write(f"  \"intensity\": [\n{data_text}\n  ]\n")
        fh.write("}\n")
    return path


def build_sample(
    seed: int = DEFAULT_SEED,
    sample: str = DEFAULT_SAMPLE,
    start_deg: float = DEFAULT_TWO_THETA_MIN,
    end_deg: float = DEFAULT_TWO_THETA_MAX,
    step_deg: float = DEFAULT_STEP_DEG,
    anode: str = DEFAULT_ANODE,
    wavelength_A: float | None = DEFAULT_WAVELENGTH_A,
    monochromator: str | None = DEFAULT_MONOCHROMATOR,
    noise: str = "poisson",
    peaks: tuple[tuple[float, float, float], ...] = DEFAULT_PEAKS,
):
    """Собирает ось, интенсивности, заголовок и метаданные образца."""
    two_theta = two_theta_axis(start_deg, end_deg, step_deg)
    profile = gaussian_profile(two_theta, peaks)
    observed = add_noise(profile, seed=seed, noise=noise)
    n_points = int(two_theta.size)
    header = format_header(
        sample=sample,
        start_deg=start_deg,
        end_deg=end_deg,
        step_deg=step_deg,
        n_points=n_points,
        anode=anode,
        wavelength_A=wavelength_A,
        monochromator=monochromator,
    )
    meta = {
        "generator": "legacy_mdi/make_mdi.py",
        "format": FILE_FORMAT,
        "seed": seed,
        "noise": noise,
        "sample": sample,
        "declared_two_theta_start_deg": float(start_deg),
        "declared_two_theta_end_deg": float(end_deg),
        "declared_step_deg": float(step_deg),
        "declared_n_points": n_points,
        "wavelength_A": wavelength_A,
        "anode": anode,
        "monochromator": (monochromator or "").upper() in ("ON", "YES", "TRUE", "1"),
        "header": header,
        "tail": [TAIL_MARKER_TEXT],
        "sigma": None,
        "weights": None,
        "peaks_two_theta_deg": [
            {"center": center, "height": height, "sigma": sigma}
            for center, height, sigma in peaks
        ],
        "note": (
            "Ось и интенсивности — истинные значения генератора; "
            "сверка C++-порта: ось до 1e-9, интенсивности до 1e-6."
        ),
    }
    return two_theta, observed, header, meta


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Генератор синтетических .mdi (формат STOE) и JSON-эталона"
    )
    parser.add_argument(
        "--out",
        default=str(Path(__file__).resolve().parent / "examples" / "SrW_N5_synthetic.mdi"),
        help="путь к создаваемому .mdi",
    )
    parser.add_argument("--truth", default=None, help="путь к JSON-эталону (по умолчанию — рядом)")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--sample", default=DEFAULT_SAMPLE)
    parser.add_argument("--two-theta-min", type=float, default=DEFAULT_TWO_THETA_MIN)
    parser.add_argument("--two-theta-max", type=float, default=DEFAULT_TWO_THETA_MAX)
    parser.add_argument("--step", type=float, default=DEFAULT_STEP_DEG)
    parser.add_argument("--anode", default=DEFAULT_ANODE)
    parser.add_argument("--wavelength", type=float, default=DEFAULT_WAVELENGTH_A)
    parser.add_argument("--monochromator", default=DEFAULT_MONOCHROMATOR)
    parser.add_argument("--noise", choices=("poisson", "gauss"), default="poisson")
    args = parser.parse_args(argv)

    out_path = Path(args.out)
    truth_path = Path(args.truth) if args.truth else out_path.with_name(
        out_path.stem + "_truth.json"
    )

    two_theta, observed, header, meta = build_sample(
        seed=args.seed,
        sample=args.sample,
        start_deg=args.two_theta_min,
        end_deg=args.two_theta_max,
        step_deg=args.step,
        anode=args.anode,
        wavelength_A=args.wavelength,
        monochromator=args.monochromator,
        noise=args.noise,
    )
    meta["file"] = out_path.name
    meta["truth_file"] = truth_path.name

    write_mdi(out_path, observed, header)
    write_truth_json(truth_path, meta, two_theta, observed)

    print(f"записан .mdi: {out_path} ({observed.size} точек)")
    print(f"записан эталон: {truth_path}")
    print(f"диапазон 2theta: {two_theta[0]:g}-{two_theta[-1]:g} deg, шаг {args.step:g} deg")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
