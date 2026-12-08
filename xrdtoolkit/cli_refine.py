"""xrd-refine — полнопрофильное разложение (Le Bail / Pawley).

Пример:
    xrd-refine out/pre --out out/ref --phases model.json --plot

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
    discover_samples,
    load_effective_config,
    report,
    run_program,
    sample_output_dir,
)
from .pipeline import run_refine

PROGRAM = "xrd-refine"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog=PROGRAM,
        description=(
            "Полнопрофильное разложение порошковой дифрактограммы по модели одной "
            "или нескольких фаз. Режимы: le_bail (итеративное перераспределение "
            "интенсивности) и pawley (площади отражений как параметры МНК)."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Модель фаз — JSON-файл: {\"phases\": [{\"phase_id\":…, "
            "\"crystal_system\": \"cubic\", \"cell\": {\"a\": …}, "
            "\"hkl\": [[1,1,1], …], \"cell_refine\": {\"a\": {\"refine\": true, "
            "\"min\": …, \"max\": …}}}]}.\n"
            "Выход: <out>/<sample_id>/refinement.json, reflections.csv, fit.csv, "
            "iterations.csv."
        ),
    )
    add_common_arguments(parser, PROGRAM)
    parser.add_argument("--phases", required=True,
                        help="JSON-модель фаз (или candidates.json из xrd-analyze)")
    parser.add_argument("--method", default=None, choices=["le_bail", "pawley"],
                        help="режим уточнения")
    parser.add_argument("--input-kind", default="auto",
                        choices=["auto", "profile", "raw"],
                        help="как трактовать входные данные (авто — по содержимому)")
    parser.add_argument("--wavelength", type=float, default=None,
                        help="длина волны, Å")
    return parser


def process_sample(sample, out_dir: Path, args) -> None:
    cfg = load_effective_config(args)
    if args.method:
        cfg.setdefault("refine", {})["method"] = args.method
    if args.wavelength is not None:
        cfg["wavelength_A"] = args.wavelength
        cfg["wavelength_source"] = "задано командной строкой (--wavelength)"

    target = sample_output_dir(out_dir, sample.sample_id)
    run_refine(
        sample.source,
        target,
        cfg,
        phases_path=Path(args.phases),
        plot=args.plot,
        kind=sample.kind,
    )


def main(argv=None) -> int:
    configure_stdio()
    parser = build_parser()
    args = parser.parse_args(argv)
    if getattr(args, "version", False):
        print(f"{PROGRAM} {__version__}")
        return 0
    try:
        samples = discover_samples(args.inputs, marker="profile.csv", kind="profile")
    except Exception as exc:
        print(f"Ошибка входных данных: {exc}", file=sys.stderr)
        return 2
    return run_program(PROGRAM, samples, args, process_sample)


if __name__ == "__main__":
    raise SystemExit(main())
