"""xrd-preprocess — подготовка профиля, вычитание фона, поиск пиков.

Пример:
    xrd-preprocess data/ --out out/pre --config examples/config_example.json --plot

Расчёт выполняет общее ядро ``xrdtoolkit.pipeline`` — тот же код использует
графический интерфейс, поэтому результаты CLI и GUI совпадают.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__
from .cli_common import (
    add_common_arguments,
    configure_stdio,
    discover_raw_samples,
    load_effective_config,
    report,
    run_program,
    sample_output_dir,
)
from .pipeline import run_preprocess

PROGRAM = "xrd-preprocess"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog=PROGRAM,
        description=(
            "Подготовка дифрактограммы: обрезка по 2θ, вычитание фона, сглаживание "
            "сигнала детекции, поиск пиков, расчёт d по закону Брэгга и SNR."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Методы фона: snip, fft_savgol, polynomial, manual.\n"
            "Выход: <out>/<sample_id>/profile.csv, peaks.csv, preprocess.json."
        ),
    )
    add_common_arguments(parser, PROGRAM)
    parser.add_argument("--two-theta-min", type=float, default=None,
                        help="нижняя граница 2θ, °")
    parser.add_argument("--two-theta-max", type=float, default=None,
                        help="верхняя граница 2θ, °")
    parser.add_argument("--background-method", default=None,
                        choices=["snip", "fft_savgol", "polynomial", "manual"],
                        help="метод вычитания фона")
    parser.add_argument("--wavelength", type=float, default=None,
                        help="длина волны, Å (для расчёта d)")
    return parser


def process_sample(sample, out_dir: Path, args) -> None:
    cfg = load_effective_config(args)
    pcfg = cfg.setdefault("preprocess", {})

    if args.two_theta_min is not None:
        pcfg["two_theta_min_deg"] = args.two_theta_min
    if args.two_theta_max is not None:
        pcfg["two_theta_max_deg"] = args.two_theta_max
    if args.background_method is not None:
        pcfg.setdefault("background", {})["method"] = args.background_method
    if args.wavelength is not None:
        cfg["wavelength_A"] = args.wavelength
        cfg["wavelength_source"] = "задано командной строкой (--wavelength)"

    target = sample_output_dir(out_dir, sample.sample_id)
    run_preprocess(sample.source, target, cfg, plot=args.plot)


def main(argv=None) -> int:
    configure_stdio()
    parser = build_parser()
    args = parser.parse_args(argv)
    if getattr(args, "version", False):
        print(f"{PROGRAM} {__version__}")
        return 0
    try:
        samples = discover_raw_samples(args.inputs)
    except Exception as exc:
        print(f"Ошибка входных данных: {exc}", file=sys.stderr)
        return 2
    return run_program(PROGRAM, samples, args, process_sample)


if __name__ == "__main__":
    raise SystemExit(main())
