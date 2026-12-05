#!/usr/bin/env python3
"""Замеры времени и памяти для этапа 0 миграции xrdtoolkit на C++-ядро.

Измеряются ОТДЕЛЬНО:

  1. read_profile     — чтение профиля (xrdtoolkit.io_profiles.read_profile);
  2. read_cif         — чтение CIF (xrdtoolkit.cif.read_cif);
  3. database_index   — индексирование базы эталонов
                        (xrdtoolkit.database.load_reference_db);
  4. identify         — поиск фаз: CLI xrd-analyze --identify-only;
  5. refine           — полнопрофильное уточнение: CLI xrd-refine;
  6. full_package     — полный пакет из 3 демо-файлов
                        (preprocess → analyze --identify-only → refine → analyze).

Метод:
  * каждый замер — отдельный процесс (CLI запускается как отдельная программа);
  * wall-clock измеряется вокруг запуска процесса;
  * серия из 3 запусков, в отчёт идёт МЕДИАНА;
  * «холодный» запуск — первый в серии, «повторный» (warm) — второй и третий;
  * память — пиковый RSS дочернего процесса через os.wait4()
    (аналог resource.getrusage(RUSAGE_CHILDREN).ru_maxrss, но для конкретного
    ребёнка, а не для максимума по всем детям сразу);
  * кэш страниц ОС между запусками НЕ сбрасывается — поэтому разница
    «холодный/повторный» меньше, чем на по-настоящему холодной машине.

Результат: baseline/timings.json

Запускать из корня проекта:
    .venv/bin/python baseline/scripts/06_measure_timings.py
"""

from __future__ import annotations

import json
import os
import statistics
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

BASELINE = ROOT / "baseline"
TMP = BASELINE / ".tmp_timings"
OUT_JSON = BASELINE / "timings.json"

REPEATS = 3
CONFIG = "examples/config_example.json"
DATABASE = "data/reference_db.csv"
EXAMPLES = ["demo_mix_70_30", "demo_single_nacl", "demo_mixed_amorphous"]

PY = str(ROOT / ".venv" / "bin" / "python")
XRD_PREPROCESS = str(ROOT / ".venv" / "bin" / "xrd-preprocess")
XRD_ANALYZE = str(ROOT / ".venv" / "bin" / "xrd-analyze")
XRD_REFINE = str(ROOT / ".venv" / "bin" / "xrd-refine")
FULL_PACKAGE = str(ROOT / "baseline" / "scripts" / "05_run_full_package.sh")

ENV = {**os.environ,
       "PYTHONPATH": "/usr/local/lib/python3.11/dist-packages",
       "PYTHONHASHSEED": "0",
       "MPLBACKEND": "Agg"}


# ---------------------------------------------------------------------------
# запуск дочернего процесса с замером wall-clock и пикового RSS
# ---------------------------------------------------------------------------

def run_child(cmd: list[str], log: Path) -> dict:
    """Запускает процесс и возвращает wall-clock и пиковый RSS ребёнка."""
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("wb") as handle:
        started = time.perf_counter()
        proc = subprocess.Popen(cmd, cwd=ROOT, env=ENV, stdout=handle,
                                stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(proc.pid, 0)
        elapsed = time.perf_counter() - started
    proc.returncode = os.waitstatus_to_exitcode(status)
    return {
        "wall_seconds": elapsed,
        "peak_rss_kb": int(usage.ru_maxrss),
        "user_seconds": float(usage.ru_utime),
        "system_seconds": float(usage.ru_stime),
        "returncode": proc.returncode,
    }


def series(cmd: list[str], log_dir: Path, tag: str) -> dict:
    """Серия из REPEATS одинаковых запусков; на входе — шаблон с {out}."""
    runs = []
    for index in range(REPEATS):
        out = TMP / tag / f"run{index + 1}"
        if out.exists():
            subprocess.run(["rm", "-rf", str(out)], cwd=ROOT, check=True)
        out.mkdir(parents=True, exist_ok=True)
        real_cmd = [part.format(out=str(out)) for part in cmd]
        info = run_child(real_cmd, log_dir / f"{tag}_run{index + 1}.log")
        info["run"] = index + 1
        info["output_dir"] = str(out.relative_to(ROOT))
        runs.append(info)
    walls = [r["wall_seconds"] for r in runs]
    return {
        "runs": runs,
        "wall_seconds": walls,
        "cold_wall_seconds": walls[0],
        "warm_wall_seconds_median": statistics.median(walls[1:]),
        "median_wall_seconds": statistics.median(walls),
        "peak_rss_kb_max": max(r["peak_rss_kb"] for r in runs),
        "peak_rss_mb_max": max(r["peak_rss_kb"] for r in runs) / 1024.0,
    }


# ---------------------------------------------------------------------------
# библиотечные операции (тоже в отдельном процессе)
# ---------------------------------------------------------------------------

def library_item(name: str) -> dict:
    """Запускает библиотечную операцию в отдельном процессе и замеряет её."""
    cmd = [PY, str(ROOT / "baseline" / "scripts" / "06_measure_timings.py"),
           "--library-item", name]
    return series(cmd, BASELINE / "logs" / "timings", f"lib_{name}")


def do_read_profile() -> dict:
    from xrdtoolkit.io_profiles import read_profile
    paths = [ROOT / "examples" / "data" / f"{name}.xy" for name in EXAMPLES]
    inner = 10
    points = 0
    started = time.perf_counter()
    for _ in range(inner):
        for path in paths:
            data = read_profile(path)
            points = len(data["x"])
    elapsed = time.perf_counter() - started
    return {"inner_repeats": inner,
            "per_operation_seconds": elapsed / inner,
            "n_profiles": len(paths),
            "n_points_per_profile": points,
            "n_points_total": points * len(paths)}


def do_read_cif() -> dict:
    from xrdtoolkit.cif import read_cif, structure_from_cif
    paths = sorted((ROOT / "tests" / "data").glob("*.cif"))
    inner = 5
    started = time.perf_counter()
    for _ in range(inner):
        for path in paths:
            read_cif(path)
    elapsed = time.perf_counter() - started
    # число атомных позиций считается ВНЕ измеряемого участка
    atoms = 0
    for path in paths:
        atoms += len(structure_from_cif(read_cif(path)).atoms)
    return {"inner_repeats": inner,
            "per_operation_seconds": elapsed / inner,
            "n_cif_files": len(paths),
            "n_atoms_total": atoms}


def do_database_index() -> dict:
    from xrdtoolkit.database import load_reference_db
    path = ROOT / DATA_REL
    inner = 10
    started = time.perf_counter()
    phases = []
    for _ in range(inner):
        phases = load_reference_db(path)
    elapsed = time.perf_counter() - started
    n_records = sum(len(p.reflections) for p in phases)
    return {"inner_repeats": inner,
            "per_operation_seconds": elapsed / inner,
            "n_db_entries": n_records,
            "n_phases": len(phases),
            "database": DATA_REL}


DATA_REL = "data/reference_db.csv"


# ---------------------------------------------------------------------------
# CLI-измерения
# ---------------------------------------------------------------------------

def cli_identify() -> dict:
    """Поиск фаз по подготовленному профилю demo_mix_70_30."""
    pre = BASELINE / "runs" / "demo_mix_70_30" / "pre"
    cmd = [XRD_ANALYZE, str(pre),
           "--out", "{out}", "--config", CONFIG, "--database", DATABASE,
           "--identify-only"]
    result = series(cmd, BASELINE / "logs" / "timings", "identify")
    result.update({
        "n_profiles": 1,
        "n_points": 7001,
        "n_db_entries": 65,
        "command": " ".join(cmd),
        "note": "xrd-analyze --identify-only по профилю demo_mix_70_30 "
                "(7001 точек, 10–80°)",
    })
    return result


def cli_refine() -> dict:
    """Полнопрофильное уточнение demo_mix_70_30 (2 фазы)."""
    base = BASELINE / "runs" / "demo_mix_70_30"
    sid = next(p.name for p in (base / "pre").iterdir() if p.is_dir())
    cmd = [XRD_REFINE, str(base / "pre"),
           "--out", "{out}", "--config", CONFIG,
           "--phases", str(base / "an_identify" / sid / "candidates.json")]
    result = series(cmd, BASELINE / "logs" / "timings", "refine")
    result.update({
        "n_profiles": 1,
        "n_points": 7001,
        "n_db_entries": 0,
        "command": " ".join(cmd),
        "note": "xrd-refine по модели из candidates.json (2 фазы: SYN-NACL, SYN-QZ)",
    })
    return result


def cli_full_package() -> dict:
    """Полный пакет: 3 демо-файла, все четыре стадии."""
    cmd = ["sh", FULL_PACKAGE, "{out}"]
    result = series(cmd, BASELINE / "logs" / "timings", "full_package")
    result.update({
        "n_profiles": 3,
        "n_points": 7001 * 3,
        "n_db_entries": 65,
        "command": "sh baseline/scripts/05_run_full_package.sh <out>",
        "note": "preprocess → analyze --identify-only → refine → analyze "
                "для трёх демо-файлов",
    })
    return result


def main() -> int:
    if "--library-item" in sys.argv:
        name = sys.argv[sys.argv.index("--library-item") + 1]
        handler = {"read_profile": do_read_profile,
                   "read_cif": do_read_cif,
                   "database_index": do_database_index}[name]
        print(json.dumps(handler(), ensure_ascii=False))
        return 0

    TMP.mkdir(parents=True, exist_ok=True)
    (BASELINE / "logs" / "timings").mkdir(parents=True, exist_ok=True)

    items = {}

    print("измерение: чтение профиля …")
    items["read_profile"] = library_item("read_profile")
    items["read_profile"].update({
        "title": "чтение профиля (read_profile)",
        "command": f"{PY} baseline/scripts/06_measure_timings.py --library-item read_profile",
        "n_profiles": 3,
        "n_points": 7001,
        "n_db_entries": 0,
        "detail": library_detail("read_profile"),
        "note": "3 демо-файла (по 7001 точке), внутри процесса — 10 повторов; "
                "в отчёт идёт время на одну операцию",
    })

    print("измерение: чтение CIF …")
    items["read_cif"] = library_item("read_cif")
    items["read_cif"].update({
        "title": "чтение CIF (read_cif)",
        "command": f"{PY} baseline/scripts/06_measure_timings.py --library-item read_cif",
        "n_profiles": 0,
        "n_points": 0,
        "n_db_entries": 0,
        "detail": library_detail("read_cif"),
        "note": "6 локальных CIF из tests/data, внутри процесса — 5 повторов; "
                "в отчёт идёт время на одну операцию",
    })

    print("измерение: индексирование базы …")
    items["database_index"] = library_item("database_index")
    items["database_index"].update({
        "title": "индексирование базы эталонов (load_reference_db)",
        "command": f"{PY} baseline/scripts/06_measure_timings.py --library-item database_index",
        "n_profiles": 0,
        "n_points": 0,
        "n_db_entries": 65,
        "detail": library_detail("database_index"),
        "note": "data/reference_db.csv: 65 записей отражений в 5 фазах, "
                "внутри процесса — 10 повторов",
    })

    print("измерение: поиск фаз …")
    items["identify"] = cli_identify()
    items["identify"]["title"] = "поиск фаз (xrd-analyze --identify-only)"

    print("измерение: полнопрофильное уточнение …")
    items["refine"] = cli_refine()
    items["refine"]["title"] = "полнопрофильное уточнение (xrd-refine)"

    print("измерение: полный пакет из 3 демо-файлов …")
    items["full_package"] = cli_full_package()
    items["full_package"]["title"] = "полный пакет из 3 демо-файлов"

    result = {
        "created_utc": subprocess.run(["date", "-u", "+%Y-%m-%dT%H:%M:%SZ"],
                                       capture_output=True, text=True).stdout.strip(),
        "method": {
            "repeats_per_item": REPEATS,
            "statistic": "медиана по 3 запускам",
            "cold": "первый запуск в серии",
            "warm": "второй и третий запуски (медиана)",
            "timer": "time.perf_counter() вокруг запуска дочернего процесса",
            "memory": "os.wait4() -> ru_maxrss дочернего процесса, КБ "
                      "(эквивалент resource.getrusage(RUSAGE_CHILDREN).ru_maxrss "
                      "для конкретного ребёнка)",
            "page_cache": "кэш страниц ОС между запусками не сбрасывается",
            "machine": machine_info(),
            "environment": {
                "python": "3.11.2 (.venv/bin/python -> /usr/bin/python3)",
                "numpy": "2.4.6",
                "scipy": "1.17.1",
                "matplotlib": "3.10.9",
                "PYTHONPATH": ENV["PYTHONPATH"],
                "MPLBACKEND": ENV["MPLBACKEND"],
            },
        },
        "items": items,
    }
    OUT_JSON.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")

    print()
    print(f"{'измерение':38s} {'холодный, с':>12s} {'повторный, с':>13s} "
          f"{'медиана, с':>11s} {'пик RSS, МБ':>12s}")
    for key, item in items.items():
        print(f"{key:38s} {item['cold_wall_seconds']:12.3f} "
              f"{item['warm_wall_seconds_median']:13.3f} "
              f"{item['median_wall_seconds']:11.3f} "
              f"{item['peak_rss_mb_max']:12.1f}")
    print()
    print(f"записано: {OUT_JSON.relative_to(ROOT)}")
    return 0


def machine_info() -> dict:
    """Характеристики машины: они нужны, чтобы сравнивать с C++-ядром честно."""
    info = {}
    try:
        info["cpu_count"] = os.cpu_count()
        info["loadavg"] = list(os.getloadavg())
        info["kernel"] = subprocess.run(["uname", "-r"], capture_output=True,
                                         text=True).stdout.strip()
        info["project_filesystem"] = subprocess.run(
            ["df", "-T", str(ROOT)], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    except OSError:
        pass
    return info


def library_detail(name: str) -> dict:
    """Читает детали операции из последнего запуска библиотечного измерения."""
    log = BASELINE / "logs" / "timings" / f"lib_{name}_run1.log"
    if not log.exists():
        return {}
    text = log.read_text(encoding="utf-8", errors="replace").strip()
    try:
        return json.loads(text.splitlines()[-1])
    except (ValueError, IndexError):
        return {}


if __name__ == "__main__":
    sys.exit(main())
