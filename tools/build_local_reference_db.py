#!/usr/bin/env python3
"""Локальная расширенная база эталонов xrdtoolkit.

Открытый COD недоступен из сети, поэтому база собирается из локальных
источников:

* проверенный срез COD — `data/reference_db_cod_sample.csv`;
* локальные файлы CIF (`tests/data/cod_*.cif`), для которых эталон
  считается тем же конвейером (`tools/build_reference_db_from_cod.py`).

Запуск:

    python3 tools/build_local_reference_db.py

Результат: `data/reference_db_local.csv` (тот же формат, что и у среза COD)
и отчёт `data/reference_db_local_report.json`.
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUILDER = ROOT / "tools" / "build_reference_db_from_cod.py"


def read_rows(path: Path) -> tuple[list[str], list[dict]]:
    """Читает CSV базы эталонов вместе с заголовком."""
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        header = list(reader.fieldnames or [])
        rows = [dict(row) for row in reader]
    return header, rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", default=str(ROOT / "data" / "reference_db_cod_sample.csv"),
                        help="проверенный срез COD")
    parser.add_argument("--teaching", default=str(ROOT / "data" / "reference_db.csv"),
                        help="учебные эталоны (SYN-…), объединяются с остальными")
    parser.add_argument("--cif-dir", default=None,
                        help="каталог с локальными файлами CIF "
                             "(по умолчанию — tests/data или examples/cod_cif)")
    parser.add_argument("--out", default=str(ROOT / "data" / "reference_db_local.csv"),
                        help="куда записать объединённую базу")
    parser.add_argument("--report", default=str(ROOT / "data" / "reference_db_local_report.json"),
                        help="отчёт о сборке")
    options = parser.parse_args()

    cif_dir = options.cif_dir
    if cif_dir is None:
        for candidate in (ROOT / "tests" / "data", ROOT / "examples" / "cod_cif"):
            if candidate.is_dir():
                cif_dir = str(candidate)
                break
    if cif_dir is None:
        print("не найден каталог с локальными файлами CIF", file=sys.stderr)
        return 2

    sample_path = Path(options.sample)
    if not sample_path.exists():
        print(f"не найден срез COD: {sample_path}", file=sys.stderr)
        return 2

    with tempfile.TemporaryDirectory() as temporary:
        fresh_csv = Path(temporary) / "fresh.csv"
        fresh_report = Path(temporary) / "fresh_report.json"
        command = [sys.executable, str(BUILDER), "--cif-dir", cif_dir,
                   "--offline", "--out", str(fresh_csv), "--report", str(fresh_report)]
        print("сборка по локальным CIF: " + " ".join(command))
        result = subprocess.run(command, capture_output=True, text=True)
        print(result.stdout.strip())
        if result.returncode != 0:
            print(result.stderr.strip(), file=sys.stderr)
            return result.returncode
        fresh_header, fresh_rows = read_rows(fresh_csv)
        report = json.loads(fresh_report.read_text(encoding="utf-8"))

    header, sample_rows = read_rows(sample_path)
    if fresh_header and header != fresh_header:
        print("разные наборы столбцов: срез COD и локальная сборка", file=sys.stderr)
        return 2

    # учебные эталоны: недостающие столбцы заполняются пустыми значениями
    teaching_rows: list[dict] = []
    teaching_path = Path(options.teaching)
    if teaching_path.exists():
        _, raw_teaching = read_rows(teaching_path)
        for raw in raw_teaching:
            row = {name: raw.get(name, "") for name in header}
            teaching_rows.append(row)

    merged: list[dict] = list(sample_rows)
    seen = {(row.get("phase_id", ""), row.get("hkl", "")) for row in sample_rows}
    added = 0
    for row in teaching_rows + fresh_rows:
        key = (row.get("phase_id", ""), row.get("hkl", ""))
        if key in seen:
            continue
        seen.add(key)
        merged.append(row)
        added += 1

    out_path = Path(options.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header)
        writer.writeheader()
        for row in merged:
            writer.writerow(row)

    phases = sorted({row.get("phase_id", "") for row in merged if row.get("phase_id")})
    summary = {
        "source_sample": str(sample_path),
        "source_cif_dir": cif_dir,
        "out": str(out_path),
        "phases": len(phases),
        "reflections": len(merged),
        "rows_from_sample": len(sample_rows),
        "rows_from_teaching": len(teaching_rows),
        "rows_added": added,
        "phases_added": sorted({row.get("phase_id", "") for row in fresh_rows
                                if row.get("phase_id")
                                and (row.get("phase_id", ""), row.get("hkl", "")) not in
                                {(r.get("phase_id", ""), r.get("hkl", "")) for r in sample_rows}}),
        "builder_report": report,
    }
    report_path = Path(options.report)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                            encoding="utf-8")

    print(f"база записана: {out_path}")
    print(f"  фаз: {summary['phases']}   отражений: {summary['reflections']}   "
          f"добавлено строк: {added} (учебных: {len(teaching_rows)})")
    print(f"  отчёт: {report_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
