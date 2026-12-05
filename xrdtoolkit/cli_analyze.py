"""xrd-analyze — поиск фаз, количественный анализ, размер и микроискажения.

Пример:
    xrd-analyze out/pre --out out/an --database data/reference_db.csv --plot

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
from .pipeline import run_analyze

PROGRAM = "xrd-analyze"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog=PROGRAM,
        description=(
            "Идентификация фаз по локальной базе эталонов, количественный анализ "
            "(RIR), уточнение ячейки, оценка размера кристаллитов и микроискажений "
            "(Шеррер, Уильямсон–Холл), необязательная оценка доли аморфной фазы."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Работающие методы: поиск фаз по положению и интенсивности; "
            "количественный анализ по RIR (rir) и по площадям уточнения "
            "(le_bail_quant); уточнение ячейки по сопоставленным линиям; "
            "размер по Шерреру; совместная оценка размера и микроискажений по "
            "Уильямсону–Холлу; оценка доли аморфной фазы (--doc).\n"
            "Выход: <out>/<sample_id>/phases.csv, analysis.json, matched_lines.csv, "
            "candidates.json."
        ),
    )
    add_common_arguments(parser, PROGRAM)
    parser.add_argument("--database", default=None,
                        help="база эталонов (CSV или SQLite)")
    parser.add_argument("--refinement", default=None,
                        help="каталог или файл с результатами xrd-refine")
    parser.add_argument("--identify-only", action="store_true",
                        help="только поиск фаз; сохранить candidates.json")
    parser.add_argument("--elements", default=None,
                        help="фильтр по элементам (через запятую)")
    parser.add_argument("--candidates", default=None,
                        help="ограничить поиск списком phase_id (через запятую)")
    parser.add_argument("--quant-mode", default=None, choices=["rir", "le_bail_quant"],
                        help="режим количественного анализа")
    parser.add_argument("--doc", action="store_true",
                        help="оценить долю аморфной фазы (требует уточнения)")
    parser.add_argument("--wavelength", type=float, default=None,
                        help="длина волны, Å")
    return parser


def process_sample(sample, out_dir: Path, args) -> None:
    cfg = load_effective_config(args)
    acfg = cfg.setdefault("analyze", {})
    if args.database:
        acfg["database"] = args.database
    if args.quant_mode:
        acfg.setdefault("quant", {})["mode"] = args.quant_mode
    if args.doc:
        acfg.setdefault("doc", {})["enabled"] = True
    if args.elements:
        acfg["elements"] = [e.strip() for e in args.elements.split(",") if e.strip()]
    if args.candidates:
        acfg["candidates"] = [
            p.strip() for p in args.candidates.split(",") if p.strip()
        ]
    if args.wavelength is not None:
        cfg["wavelength_A"] = args.wavelength
        cfg["wavelength_source"] = "задано командной строкой (--wavelength)"

    target = sample_output_dir(out_dir, sample.sample_id)
    run_analyze(
        sample.source,
        target,
        cfg,
        database=Path(args.database) if args.database else None,
        refinement=Path(args.refinement) if args.refinement else None,
        identify_only=args.identify_only,
        plot=args.plot,
        sample_id=sample.sample_id,
    )


def main(argv=None) -> int:
    configure_stdio()
    parser = build_parser()
    args = parser.parse_args(argv)
    if getattr(args, "version", False):
        print(f"{PROGRAM} {__version__}")
        return 0
    try:
        samples = discover_samples(args.inputs, marker="peaks.csv", kind="profile")
    except Exception as exc:
        print(f"Ошибка входных данных: {exc}", file=sys.stderr)
        return 2
    return run_program(PROGRAM, samples, args, process_sample)


if __name__ == "__main__":
    raise SystemExit(main())
