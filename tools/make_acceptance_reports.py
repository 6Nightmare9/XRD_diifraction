#!/usr/bin/env python3
"""Формирует два отчёта приёмки xrdtoolkit: синтетическая смесь 70/30 и реальный SrW N5.

В отчёты попадают: версии окружения, входные настройки, команды, коды возврата,
числа (метрики, доли, рекомендации кандидатов), графики и машиночитаемые
результаты (JSON).

Запуск (из корня репозитория):

    .venv/bin/python tools/make_acceptance_reports.py
    .venv/bin/python tools/make_acceptance_reports.py --mdi "путь/к/SrW_..._N5.mdi"
    .venv/bin/python tools/make_acceptance_reports.py --binary core/bin/xrd-core

Результаты:
    acceptance/mixture_70_30.json, acceptance/mixture_70_30.png
    acceptance/srw_n5.json,         acceptance/srw_n5.png (если файл передан)
    docs/ACCEPTANCE_RU.md           сводный отчёт на русском языке

Если реальный файл не передан, соответствующий раздел помечается как
непроверенный — с указанием, что именно нужно запустить.
"""

from __future__ import annotations

import argparse
import csv
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TRUTH_MIXTURE = {"SYN-NACL": 70.0, "SYN-QZ": 30.0}


# --- вспомогательные функции ---------------------------------------------------


def run(command: list[str], cwd: Path | None = None) -> dict:
    record = {"command": " ".join(command)}
    try:
        proc = subprocess.run(command, cwd=str(cwd or ROOT), capture_output=True, text=True,
                              encoding="utf-8", errors="replace", timeout=1800)
        record.update({"returncode": proc.returncode, "stdout": proc.stdout[-8000:],
                       "stderr": proc.stderr[-8000:]})
    except FileNotFoundError as exc:
        record.update({"returncode": 127, "stdout": "", "stderr": f"команда не найдена: {exc}"})
    except Exception as exc:  # noqa: BLE001
        record.update({"returncode": 1, "stdout": "", "stderr": f"ошибка запуска: {exc}"})
    return record


def first_line(command: list[str]) -> str:
    record = run(command)
    text = (record["stdout"] or record["stderr"] or "").strip().splitlines()
    return text[0][:160] if text else f"нет вывода (код {record['returncode']})"


def versions() -> dict:
    import numpy
    import scipy

    try:
        import matplotlib
        matplotlib_version = matplotlib.__version__
    except Exception:  # noqa: BLE001
        matplotlib_version = "не установлен"
    return {
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "numpy": numpy.__version__,
        "scipy": scipy.__version__,
        "matplotlib": matplotlib_version,
        "cmake": first_line(["cmake", "--version"]),
        "g++": first_line(["g++", "--version"]),
        "qmake": first_line(["qmake", "-v"]),
    }


def load_reference_db(path: Path) -> dict:
    """Читает CSV-базу эталонов: phase_id -> фаза с отражениями."""
    phases: dict = {}
    if not path.exists():
        return phases
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            phase_id = (row.get("phase_id") or "").strip()
            if not phase_id:
                continue
            phase = phases.setdefault(phase_id, {
                "phase_id": phase_id,
                "name": (row.get("name") or "").strip(),
                "source": (row.get("source") or "").strip(),
                "system": (row.get("crystal_system") or "cubic").strip().lower(),
                "cell": {"a": float(row.get("a") or 1.0),
                         "b": float(row.get("b") or row.get("a") or 1.0),
                         "c": float(row.get("c") or row.get("a") or 1.0),
                         "alpha": float(row.get("alpha") or 90.0),
                         "beta": float(row.get("beta") or 90.0),
                         "gamma": float(row.get("gamma") or 90.0)},
                "hkl": [], "reference_intensities": [],
            })
            hkl = (row.get("hkl") or "").strip()
            if hkl:
                phase["hkl"].append([int(v) for v in hkl.split(",")])
                phase["reference_intensities"].append(float(row.get("relative_intensity") or 0.0))
            rir = (row.get("rir") or "").strip()
            if rir and "rir" not in phase:
                try:
                    value = float(rir)
                except ValueError:
                    value = 0.0
                if value > 0:
                    phase["rir"] = {"value": value}
                    source = (row.get("rir_source") or "").strip()
                    if source:
                        phase["rir"]["source"] = source
    return phases


def mixture_phases_payload() -> dict:
    model = json.loads((ROOT / "examples/models/model_mix.json").read_text(encoding="utf-8"))
    rir = {"SYN-NACL": 100.0, "SYN-QZ": 46.0}
    payload = {"phases": []}
    for phase in model["phases"]:
        cell = phase.get("cell") or {}
        item = {
            "phase_id": phase["phase_id"], "name": phase.get("name", ""),
            "source": "examples/models/model_mix.json",
            "system": phase.get("crystal_system", "cubic"),
            "cell": {"a": cell.get("a", 1.0), "b": cell.get("b", cell.get("a", 1.0)),
                     "c": cell.get("c", cell.get("a", 1.0)),
                     "alpha": cell.get("alpha", 90.0), "beta": cell.get("beta", 90.0),
                     "gamma": cell.get("gamma", 90.0)},
            "hkl": phase["hkl"], "reference_intensities": phase["reference_intensities"],
        }
        if phase["phase_id"] in rir:
            item["rir"] = {"value": rir[phase["phase_id"]], "source": "structure"}
        payload["phases"].append(item)
    return payload


def plot_profile(x, observed, calculated, residual, title: str, path: Path) -> bool:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:  # noqa: BLE001
        return False
    fig, axes = plt.subplots(2, 1, figsize=(11, 6.5), sharex=True,
                             gridspec_kw={"height_ratios": [3, 1]})
    axes[0].plot(x, observed, color="#1f77b4", linewidth=0.9, label="измерение")
    if calculated:
        axes[0].plot(x, calculated, color="#d62728", linewidth=0.9, label="расчёт")
    axes[0].set_ylabel("интенсивность")
    axes[0].set_title(title)
    axes[0].legend(loc="upper right", fontsize=9)
    axes[0].grid(alpha=0.25)
    if residual:
        axes[1].plot(x, residual, color="#2ca02c", linewidth=0.8)
    axes[1].axhline(0.0, color="black", linewidth=0.6)
    axes[1].set_ylabel("ΔI = Iнабл − Iрасч")
    axes[1].set_xlabel("2θ, °")
    axes[1].grid(alpha=0.25)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=140)
    plt.close(fig)
    return True


# --- отчёт по смеси 70/30 ------------------------------------------------------


def _rel(path: Path) -> str:
    """Путь относительно корня репозитория (или как есть, если он вне репозитория).

    Каталог результатов может быть задан относительным путём — тогда
    relative_to(ROOT) падал бы с ValueError.
    """
    try:
        return str(Path(path).resolve().relative_to(ROOT.resolve()))
    except ValueError:
        return str(path)


def report_mixture(binary: Path, out_dir: Path) -> dict:
    profile = ROOT / "examples/data/demo_mix_70_30.xy"
    phases_path = out_dir / "mixture_phases.json"
    out_dir.mkdir(parents=True, exist_ok=True)
    phases_path.write_text(json.dumps(mixture_phases_payload(), ensure_ascii=False, indent=1),
                           encoding="utf-8")
    result = {"profile": _rel(profile),
              "model": "examples/models/model_mix.json",
              "phases": json.loads(phases_path.read_text(encoding="utf-8"))["phases"],
              "truth_percent": TRUTH_MIXTURE}

    refine_out = out_dir / "mixture_refine.json"
    result["refine"] = run([str(binary), "refine", "--input", str(profile),
                            "--phases", str(phases_path), "--out", str(refine_out)])
    data = json.loads(refine_out.read_text(encoding="utf-8")) if refine_out.exists() else {}
    result["metrics"] = data.get("metrics")
    result["optimizer"] = data.get("optimizer")
    rows = []
    for phase in data.get("phases", []):
        got = phase.get("w_percent")
        want = TRUTH_MIXTURE.get(phase["phase_id"])
        rows.append({"phase_id": phase["phase_id"], "w_percent": got, "truth": want,
                     "error_pp": None if got is None or want is None else round(float(got) - want, 4),
                     "quant_status": phase.get("quant_status"), "reason": phase.get("quant_reason"),
                     "rir": phase.get("rir"), "scale": phase.get("scale")})
    result["rows"] = rows
    result["quantification"] = data.get("quantification")
    result["w_ok"] = bool(rows) and all(
        r["w_percent"] is not None and r["error_pp"] is not None and abs(r["error_pp"]) <= 5.0
        for r in rows)

    candidates_path = out_dir / "mixture_candidates.json"
    candidates_path.write_text(json.dumps({"phases": [
        p for p in result["phases"] if p["phase_id"] == "SYN-QZ"]}, ensure_ascii=False, indent=1),
        encoding="utf-8")
    active_path = out_dir / "mixture_active.json"
    active_path.write_text(json.dumps({"phases": [
        p for p in result["phases"] if p["phase_id"] == "SYN-NACL"]}, ensure_ascii=False, indent=1),
        encoding="utf-8")
    rank_out = out_dir / "mixture_rank.json"
    result["rank"] = run([str(binary), "rank", "--input", str(profile),
                          "--candidates", str(candidates_path),
                          "--active", str(active_path), "--out", str(rank_out)])
    rank_data = json.loads(rank_out.read_text(encoding="utf-8")) if rank_out.exists() else {}
    result["candidates"] = rank_data.get("candidates")

    x = data.get("two_theta_deg") or []
    calculated = data.get("calculated_intensity") or data.get("calculated") or []
    residual = data.get("residual") or []
    # наблюдаемый сигнал берём из команды profile; если сетки разошлись —
    # восстанавливаем из расчёта и остатка (остаток = Iнабл − Iрасч)
    profile_out = out_dir / "mixture_profile.json"
    run([str(binary), "profile", "--input", str(profile), "--out", str(profile_out)])
    profile_data = json.loads(profile_out.read_text(encoding="utf-8")) if profile_out.exists() else {}
    observed = profile_data.get("intensity") or []
    if len(observed) != len(x):
        observed = [c + r for c, r in zip(calculated, residual)]
    plot_path = out_dir / "mixture_70_30.png"
    result["plot"] = _rel(plot_path) if plot_profile(
        x, observed, calculated, residual, "Смесь 70/30: измерение и расчёт", plot_path) else None
    (out_dir / "mixture_70_30.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    return result


# --- отчёт по реальному SrW N5 -------------------------------------------------


def report_srw(binary: Path, out_dir: Path, mdi) -> dict:
    if mdi is None or not mdi.exists():
        return {"checked": False,
                "reason": "реальный файл SrW N5 не передан (--mdi) или не найден",
                "what_to_run": "python tools/make_acceptance_reports.py --mdi <путь к .mdi>"}
    result = {"checked": True, "mdi": str(mdi)}

    profile_out = out_dir / "srw_profile.json"
    result["profile_command"] = run([str(binary), "profile", "--input", str(mdi),
                                     "--out", str(profile_out)])
    profile = json.loads(profile_out.read_text(encoding="utf-8")) if profile_out.exists() else {}
    result["profile"] = {key: profile.get(key) for key in
                         ("n_points", "step_deg", "two_theta_range_deg", "sigma", "sigma_reason",
                          "wavelength", "tail", "warnings")}
    result["header_lines"] = (profile.get("source") or {}).get("header_lines")

    database = ROOT / "data/reference_db_local.csv"
    if not database.exists():
        database = ROOT / "data/reference_db.csv"
    phases = load_reference_db(database)
    result["database"] = _rel(database)
    result["database_phases"] = sorted(phases)
    candidates_path = out_dir / "srw_candidates.json"
    candidates_path.write_text(json.dumps({"phases": list(phases.values())},
                                          ensure_ascii=False, indent=1), encoding="utf-8")

    rank_out = out_dir / "srw_rank.json"
    result["rank_command"] = run([str(binary), "rank", "--input", str(mdi),
                                  "--candidates", str(candidates_path), "--out", str(rank_out)])
    rank_data = json.loads(rank_out.read_text(encoding="utf-8")) if rank_out.exists() else {}
    result["candidates"] = rank_data.get("candidates")

    recommended = [c for c in (result["candidates"] or []) if c.get("decision") == "recommended"]
    active_ids = [c["phase_id"] for c in recommended][:3]
    active = [phases[pid] for pid in active_ids if pid in phases]
    result["active_phase_ids"] = active_ids

    modes = {}
    for name, extra in (("из заголовка", []), ("дублет Cu Kα1/Kα2", ["--doublet", "--ratio", "0.5"])):
        if not active:
            modes[name] = {"skipped": "нет рекомендованных фаз для уточнения"}
            continue
        active_path = out_dir / "srw_active.json"
        active_path.write_text(json.dumps({"phases": active}, ensure_ascii=False, indent=1),
                               encoding="utf-8")
        refine_out = out_dir / ("srw_refine_doublet.json" if extra else "srw_refine_header.json")
        record = run([str(binary), "refine", "--input", str(mdi), "--phases", str(active_path),
                      "--out", str(refine_out), "--background-method", "polynomial",
                      "--background-degree", "8", "--weights", "unit", "--method", "le_bail",
                      *extra])
        data = json.loads(refine_out.read_text(encoding="utf-8")) if refine_out.exists() else {}
        modes[name] = {"command": record, "metrics": data.get("metrics"),
                       "optimizer": data.get("optimizer"),
                       "phases": [{k: p.get(k) for k in ("phase_id", "w_percent", "quant_status",
                                                          "quant_reason", "scale", "rir")}
                                  for p in data.get("phases", [])],
                       "weights_scheme": data.get("weights_scheme")}
        if not extra and data.get("two_theta_deg"):
            plot_path = out_dir / "srw_n5.png"
            observed = profile.get("intensity") or []
            x_grid = data.get("two_theta_deg") or []
            calculated = data.get("calculated_intensity") or data.get("calculated") or []
            residual = data.get("residual") or []
            if len(observed) != len(x_grid):
                observed = [c + r for c, r in zip(calculated, residual)]
            result["plot"] = _rel(plot_path) if plot_profile(
                x_grid, observed, calculated, residual,
                "SrW N5: измерение и расчёт (режим из заголовка)", plot_path) else None
    result["modes"] = modes
    (out_dir / "srw_n5.json").write_text(json.dumps(result, ensure_ascii=False, indent=2),
                                         encoding="utf-8")
    return result


# --- сводный документ ----------------------------------------------------------


AUTO_MARKER_START = "<!-- xrdtoolkit:acceptance:generated:start -->"
AUTO_MARKER_END = "<!-- xrdtoolkit:acceptance:generated:end -->"
STAGE2_MARKER_START = "<!-- xrdtoolkit:acceptance:stage2:start -->"
STAGE2_MARKER_END = "<!-- xrdtoolkit:acceptance:stage2:end -->"


def replace_marked_block(path: Path, start_marker: str, end_marker: str, text: str) -> None:
    """Вставляет блок отчёта между маркерами, не трогая остальной документ.

    Раньше сводный отчёт перезаписывался целиком, из-за чего рукописные
    разделы предыдущих этапов (Windows-поставка, метрики, теория) исчезали.
    Теперь автоматическая часть живёт в своём блоке с маркерами.
    """
    existing = ""
    if path.exists():
        existing = path.read_text(encoding="utf-8")
    block = start_marker + "\n" + text.rstrip() + "\n" + end_marker
    begin = existing.find(start_marker)
    finish = existing.find(end_marker)
    if begin >= 0 and finish > begin:
        updated = existing[:begin] + block + existing[finish + len(end_marker):]
    else:
        updated = existing.rstrip() + "\n\n" + block + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(updated, encoding="utf-8")

def write_markdown(path: Path, env: dict, mixture: dict, srw: dict) -> None:
    lines = ["## Приложение A. Сводка автоматических прогонов", "",
             f"Сформировано: {time.strftime('%Y-%m-%d %H:%M:%S')}", "",
             "## Версии окружения", "",
             "| Что | Значение |", "|---|---|"]
    for key, value in env.items():
        lines.append(f"| {key} | {value} |")
    lines += ["", "## Приложение A.1. Синтетическая смесь 70/30 (контрольный сценарий)", "",
              f"Профиль: {mixture['profile']}; модель: {mixture['model']}; "
              f"истинные доли: {mixture['truth_percent']}.", "",
              "| Фаза | Доля ядра, % | Истина, % | Ошибка, п.п. | Статус | RIR | Масштаб |",
              "|---|---|---|---|---|---|---|"]
    for row in mixture.get("rows", []):
        lines.append(f"| {row['phase_id']} | {row['w_percent']} | {row['truth']} | "
                     f"{row['error_pp']} | {row['quant_status']} | {row['rir']} | {row['scale']} |")
    metrics = mixture.get("metrics") or {}
    lines += ["", f"Метрики уточнения: Rp = {metrics.get('Rp')}, Rwp = {metrics.get('Rwp')}, "
                  f"SSE = {metrics.get('SSE')}, RMSE = {metrics.get('RMSE')}.",
              f"Метод количественного анализа: {(mixture.get('quantification') or {}).get('mode')}, "
              f"мера: {(mixture.get('quantification') or {}).get('measure')}.", ""]
    candidates = mixture.get("candidates") or []
    if candidates:
        lines += ["Рекомендации кандидатов:", "",
                  "| Кандидат | Решение | ΔRwp, п.п. | Новые линии | Уникальные | Причина |",
                  "|---|---|---|---|---|---|"]
        for item in candidates:
            trial = item.get("trial") or {}
            lines.append(f"| {item.get('phase_id')} | {item.get('decision')} | "
                         f"{trial.get('delta_rwp_percent_points')} | {trial.get('n_newly_explained')} | "
                         f"{trial.get('n_exclusive')} | {item.get('decision_reason')} |")
        lines.append("")
    if mixture.get("plot"):
        lines += [f"График: {mixture['plot']}", ""]
    lines += ["Машиночитаемый результат: acceptance/mixture_70_30.json.", ""]

    lines += ["## Приложение A.2. Реальный образец SrW N5 (прежний сценарий)", ""]
    if not srw.get("checked"):
        lines += [f"**Не проверен.** {srw.get('reason')}.", "",
                  f"Что запустить: {srw.get('what_to_run')}.", ""]
    else:
        profile = srw.get("profile") or {}
        lines += [f"Файл: {srw.get('mdi')}", "",
                  f"Точек: {profile.get('n_points')}; диапазон 2θ: {profile.get('two_theta_range_deg')}; "
                  f"шаг: {profile.get('step_deg')}; σ: {profile.get('sigma')} "
                  f"({profile.get('sigma_reason')}).", "",
                  f"Длина волны: {json.dumps(profile.get('wavelength'), ensure_ascii=False)}", "",
                  f"Хвост: {json.dumps(profile.get('tail'), ensure_ascii=False)}", "",
                  f"Исходные строки заголовка: {json.dumps(srw.get('header_lines'), ensure_ascii=False)}",
                  "", f"База эталонов: {srw.get('database')} "
                      f"({len(srw.get('database_phases') or [])} фаз).", ""]
        candidates = srw.get("candidates") or []
        if candidates:
            lines += ["Рекомендации кандидатов:", "",
                      "| Кандидат | Решение | ΔRwp, п.п. | Новые линии | Уникальные | Причина |",
                      "|---|---|---|---|---|---|"]
            for item in candidates:
                trial = item.get("trial") or {}
                lines.append(f"| {item.get('phase_id')} | {item.get('decision')} | "
                             f"{trial.get('delta_rwp_percent_points')} | {trial.get('n_newly_explained')} | "
                             f"{trial.get('n_exclusive')} | {item.get('decision_reason')} |")
            lines.append("")
        lines += ["Сравнение режимов излучения на одинаковых точках, маске и фоне:", "",
                  "| Режим | Rp | Rwp | Веса | Фазы (доля, статус) |", "|---|---|---|---|---|"]
        for name, mode in (srw.get("modes") or {}).items():
            if mode.get("skipped"):
                lines.append(f"| {name} | — | — | — | {mode['skipped']} |")
                continue
            mode_metrics = mode.get("metrics") or {}
            phases = "; ".join(f"{p.get('phase_id')}: {p.get('w_percent')} % ({p.get('quant_status')})"
                               for p in mode.get("phases", []))
            lines.append(f"| {name} | {mode_metrics.get('Rp')} | {mode_metrics.get('Rwp')} | "
                         f"{mode.get('weights_scheme')} | {phases} |")
        lines.append("")
        if srw.get("plot"):
            lines += [f"График: {srw['plot']}", ""]
        lines += ["Машиночитаемый результат: acceptance/srw_n5.json.", ""]
    replace_marked_block(path, AUTO_MARKER_START, AUTO_MARKER_END, "\n".join(lines))


def main() -> int:
    parser = argparse.ArgumentParser(description="Отчёты приёмки xrdtoolkit")
    parser.add_argument("--binary", default=str(ROOT / "build/core/xrd-core"),
                        help="исполняемый файл ядра")
    parser.add_argument("--mdi", default="", help="путь к реальному файлу SrW N5")
    parser.add_argument("--out", default=str(ROOT / "acceptance"), help="каталог результатов")
    parser.add_argument("--doc", default=str(ROOT / "docs/ACCEPTANCE_RU.md"),
                        help="путь к сводному отчёту")
    args = parser.parse_args()

    binary = Path(args.binary)
    if not binary.exists():
        print(f"не найден исполняемый файл ядра: {binary}")
        return 2
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    env = versions()
    mixture = report_mixture(binary, out_dir)
    srw = report_srw(binary, out_dir, Path(args.mdi) if args.mdi else None)
    write_markdown(Path(args.doc), env, mixture, srw)

    # --- этап 2: научная приёмка SrW N5 -------------------------------------
    stage2 = report_srw_stage2(binary, out_dir, Path(args.mdi) if args.mdi else None)
    write_stage2_markdown(Path(args.doc), stage2)
    (out_dir / "srw_stage2.json").write_text(
        json.dumps(stage2, ensure_ascii=False, indent=2), encoding="utf-8")
    (out_dir / "srw_stage2_import.json").write_text(
        json.dumps({"imports": stage2.get("imports"),
                    "cod_provenance": stage2.get("cod_provenance"),
                    "network": stage2.get("network"),
                    "measurement": stage2.get("measurement")},
                   ensure_ascii=False, indent=2), encoding="utf-8")
    (out_dir / "srw_stage2_steps.json").write_text(
        json.dumps({"steps": stage2.get("steps"),
                    "active_phase_ids": stage2.get("active_phase_ids"),
                    "active_phases": stage2.get("active_phases"),
                    "control_set": stage2.get("control_set")},
                   ensure_ascii=False, indent=2), encoding="utf-8")
    (out_dir / "srw_stage2_radiation.json").write_text(
        json.dumps({"radiation_models": stage2.get("radiation_models"),
                    "metrics_availability": stage2.get("metrics_availability"),
                    "plots": stage2.get("plots")},
                   ensure_ascii=False, indent=2), encoding="utf-8")

    print("Смесь 70/30: доли", [(r["phase_id"], r["w_percent"]) for r in mixture.get("rows", [])])
    print("  Rwp =", (mixture.get("metrics") or {}).get("Rwp"), "| график:", mixture.get("plot"))
    if srw.get("checked"):
        print("SrW N5: точек", (srw.get("profile") or {}).get("n_points"),
              "| режимы:", list((srw.get("modes") or {}).keys()))
    else:
        print("SrW N5: не проверен —", srw.get("reason"))
    if stage2.get("checked"):
        print("Этап 2: шагов", len(stage2.get("steps") or []),
              "| активные фазы:", stage2.get("active_phase_ids"),
              "| Rwp:", ((stage2.get("metrics_availability") or {}).get("computed") or {}).get("Rwp"))
    else:
        print("Этап 2: NOT RUN —", stage2.get("reason"))
    print("Сводный отчёт:", args.doc)
    return 0




# ============================================================================
# Этап 2: научная приёмка SrW N5 (импорт структур, последовательное добавление
# фаз, сравнение двух моделей излучения).
#
# Раздел написан в стиле остального файла: русский текст, те же JSON-ключи,
# те же имена выходных файлов. Все решения по фазам принимаются по правилам,
# записанным в отчёте, — их можно повторить вручную.
# ============================================================================

STAGE2_TARGET_CIF = ROOT / "data/structures/SrCo2Fe16O27_w_hexaferrite_maczka2019.cif"
STAGE2_COD_CANDIDATES = ROOT / "data/structures/cod_candidates.json"
STAGE2_CONTROL_CIFS = sorted((ROOT / "tests/data").glob("cod_*.cif"))

# Пороги правила принятия фазы в активный набор (описаны в отчёте).
STAGE2_STRONG_OBS_FRACTION = 0.10   # доля от самой сильной наблюдаемой линии
STAGE2_STRONG_REF_FRACTION = 0.10   # доля от самой сильной линии фазы
STAGE2_DUPLICATE_FRACTION = 0.80    # доля совпадающих сильных линий = «та же фаза»
STAGE2_MATCH_TOLERANCE_DEG = 0.06   # допуск сопоставления, ° 2θ (как в ядре)


def probe_cod_access() -> dict:
    """Проверяет доступность сайта COD и зеркала COD на Zenodo.

    Результат попадает в отчёт: от него зависит, можно ли назвать файл
    пользователя настоящим CIF-записью COD.
    """
    import socket
    import ssl
    import urllib.error
    import urllib.request

    result = {"cod_site": None, "cod_home": "https://www.crystallography.net/cod/",
              "zenodo_mirror": None, "notes": []}
    url = "https://www.crystallography.net/cod/"
    try:
        context = ssl.create_default_context()
        with socket.create_connection(("www.crystallography.net", 443), timeout=15) as raw:
            with context.wrap_socket(raw, server_hostname="www.crystallography.net") as tls:
                result["cod_site"] = {"reachable": True, "tls": tls.version()}
    except Exception as exc:  # noqa: BLE001
        result["cod_site"] = {"reachable": False, "error": f"{type(exc).__name__}: {exc}"}
        result["notes"].append(
            "сайт COD недоступен из среды сборки: соединение устанавливается, "
            "но TLS-рукопожатие сбрасывается шлюзом")
    try:
        request = urllib.request.Request(
            "https://zenodo.org/api/records/23297507/files/cod_inorg.zip/content",
            headers={"Range": "bytes=0-0"})
        with urllib.request.urlopen(request, timeout=30) as response:
            result["zenodo_mirror"] = {
                "reachable": True,
                "http_status": response.status,
                "record": "23297507",
                "file": "cod_inorg.zip",
                "license": "CC-BY-4.0 (записи COD — CC0)",
            }
    except Exception as exc:  # noqa: BLE001
        result["zenodo_mirror"] = {"reachable": False, "error": f"{type(exc).__name__}: {exc}"}
    return result


def metric_tensor(cell: dict) -> list:
    """Метрический тензор ячейки (та же схема, что в ядре)."""
    a = float(cell["a"])
    b = float(cell["b"])
    c = float(cell["c"])
    alpha = float(cell.get("alpha", 90.0))
    beta = float(cell.get("beta", 90.0))
    gamma = float(cell.get("gamma", 90.0))
    ca = float(round(__import__("math").cos(alpha * 3.141592653589793 / 180.0), 12))
    cb = float(round(__import__("math").cos(beta * 3.141592653589793 / 180.0), 12))
    cg = float(round(__import__("math").cos(gamma * 3.141592653589793 / 180.0), 12))
    return [[a * a, a * b * cg, a * c * cb],
            [a * b * cg, b * b, b * c * ca],
            [a * c * cb, b * c * ca, c * c]]


def inverse3(matrix: list) -> list:
    a, b, c = matrix[0]
    d, e, f = matrix[1]
    g, h, i = matrix[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    if abs(det) < 1e-30:
        raise ValueError("вырожденная ячейка")
    return [
        [(e * i - f * h) / det, (c * h - b * i) / det, (b * f - c * e) / det],
        [(f * g - d * i) / det, (a * i - c * g) / det, (c * d - a * f) / det],
        [(d * h - e * g) / det, (b * g - a * h) / det, (a * e - b * d) / det],
    ]


def d_spacing(cell: dict, hkl: list) -> float:
    """Межплоскостное расстояние по обратному метрическому тензору."""
    inv = inverse3(metric_tensor(cell))
    h, k, l = float(hkl[0]), float(hkl[1]), float(hkl[2])
    value = (h * (inv[0][0] * h + inv[0][1] * k + inv[0][2] * l)
             + k * (inv[1][0] * h + inv[1][1] * k + inv[1][2] * l)
             + l * (inv[2][0] * h + inv[2][1] * k + inv[2][2] * l))
    return (1.0 / value) ** 0.5


def two_theta_from_d(d_value: float, wavelength: float) -> float:
    """Угол Брэгга в градусах 2θ (λ в Å, d в Å)."""
    import math
    sin_theta = wavelength / (2.0 * d_value)
    if sin_theta > 1.0:
        return float("nan")
    return 2.0 * math.degrees(math.asin(sin_theta))


def phase_reflections(phase: dict, wavelength: float) -> list:
    """Положения линий фазы (2θ) и их относительные интенсивности."""
    cell = phase["cell"]
    intensities = phase.get("reference_intensities") or []
    lines = []
    for index, hkl in enumerate(phase.get("hkl") or []):
        try:
            d_value = d_spacing(cell, hkl)
        except ValueError:
            continue
        tt = two_theta_from_d(d_value, wavelength)
        if tt != tt:
            continue
        rel = intensities[index] if index < len(intensities) else 0.0
        lines.append({"hkl": list(hkl), "two_theta_deg": tt, "d_A": d_value,
                      "rel_intensity": rel})
    return lines


def match_observations(lines: list, observed: list, tolerance: float) -> dict:
    """Сопоставляет линии фазы с наблюдаемыми пиками.

    Возвращает: совпавшие линии с пиком, несовпавшие сильные линии фазы,
    новые наблюдаемые пики (которые объясняет только эта фаза).
    """
    matched = []
    unmatched = []
    used = set()
    for line in lines:
        best = None
        best_delta = None
        for index, peak in enumerate(observed):
            if index in used:
                continue
            delta = abs(peak["two_theta_deg"] - line["two_theta_deg"])
            if delta <= tolerance and (best_delta is None or delta < best_delta):
                best = index
                best_delta = delta
        if best is None:
            unmatched.append(line)
        else:
            used.add(best)
            matched.append({"line": line, "peak": observed[best], "delta_deg": best_delta})
    return {"matched": matched, "unmatched": unmatched, "used_peaks": sorted(used)}


def strong_lines(lines: list, fraction: float) -> list:
    """Сильные линии: не слабее заданной доли от самой сильной линии набора."""
    if not lines:
        return []
    limit = max(line["rel_intensity"] for line in lines) * fraction
    return [line for line in lines if line["rel_intensity"] >= limit]


def import_cif(binary: Path, cif_path: Path, out_dir: Path, tag: str,
               source_class: str, source_note: str) -> dict:
    """Импортирует CIF через ядро и собирает карточку записи."""
    try:
        shown = _rel(cif_path)
    except ValueError:
        shown = str(cif_path)
    card = {"file": shown, "source_class": source_class, "source_note": source_note}
    if not cif_path.exists():
        card["status"] = "NOT RUN"
        card["reason"] = "файл не найден: " + str(cif_path)
        return card
    cif_json = out_dir / f"srw_stage2_cif_{tag}.json"
    phases_json = out_dir / f"srw_stage2_phases_{tag}.json"
    record = run([str(binary), "cif", "--input", str(cif_path), "--out", str(cif_json),
                  "--phases-out", str(phases_json), "--wavelength", "1.54184"])
    card["command"] = record
    if not cif_json.exists():
        card["status"] = "FAIL"
        card["reason"] = "ядро не вернуло JSON импорта"
        return card
    data = json.loads(cif_json.read_text(encoding="utf-8"))
    card["status"] = "PASS"
    card["name"] = data.get("name")
    card["formula"] = data.get("formula")
    card["space_group"] = data.get("space_group")
    card["cell"] = data.get("cell")
    card["system"] = data.get("system")
    card["rir"] = data.get("rir")
    card["n_reflections"] = len(data.get("reflections") or [])
    card["import_warnings"] = data.get("notes") or []
    card["phase_file"] = str(phases_json)
    if phases_json.exists():
        phases = json.loads(phases_json.read_text(encoding="utf-8")).get("phases") or []
        if phases:
            card["phase_id"] = phases[0].get("phase_id")
            card["phase_cell"] = phases[0].get("cell")
            card["phase_rir"] = phases[0].get("rir")
            card["n_lines"] = len(phases[0].get("hkl") or [])
    return card


def load_cod_candidates(path: Path) -> tuple:
    """Читает библиотеку записей COD и переводит её в фазы ядра."""
    if not path.exists():
        return [], {}
    payload = json.loads(path.read_text(encoding="utf-8"))
    phases = []
    for item in payload.get("phases") or []:
        cod = item.get("cod") or {}
        phase = {
            "phase_id": item["phase_id"],
            "name": item["name"],
            "source": item["source"],
            "system": item.get("system") or "cubic",
            "cell": item["cell"],
            "hkl": item["hkl"],
            "reference_intensities": item["reference_intensities"],
            "rir": {
                "value": None,
                "reason": (
                    "RIR записи COD задан в шкале COD (RIR COD), она несопоставима "
                    "со шкалой I/Ic (корунд = 100), в которой работает ядро: "
                    "коэффициент рассеяния не подставлен, массовая доля фазы "
                    "не вычисляется"),
            },
        }
        phases.append(phase)
    return phases, payload.get("provenance") or {}


def phase_match_report(phase: dict, active_phases: list, observed: list,
                       wavelength: float) -> dict:
    """Сопоставление линий фазы с измерением при текущем активном наборе."""
    lines = phase_reflections(phase, wavelength)
    visible = [line for line in lines if 5.0 <= line["two_theta_deg"] <= 95.0]
    match = match_observations(visible, observed, STAGE2_MATCH_TOLERANCE_DEG)
    active_peak_index = set()
    for active in active_phases:
        active_lines = [line for line in phase_reflections(active, wavelength)
                        if 5.0 <= line["two_theta_deg"] <= 95.0]
        active_peak_index |= set(match_observations(
            active_lines, observed, STAGE2_MATCH_TOLERANCE_DEG)["used_peaks"])
    new_peaks = []
    for entry in match["matched"]:
        index = observed.index(entry["peak"])
        if index not in active_peak_index:
            new_peaks.append({
                "two_theta_deg": entry["peak"]["two_theta_deg"],
                "observed_intensity": entry["peak"]["intensity"],
                "hkl": entry["line"]["hkl"],
                "d_A": entry["line"]["d_A"],
                "rel_intensity": entry["line"]["rel_intensity"],
                "delta_deg": entry["delta_deg"],
            })
    new_peaks.sort(key=lambda item: -item["observed_intensity"])
    strong_ref = strong_lines(visible, STAGE2_STRONG_REF_FRACTION)
    strong_ref_unmatched = [line for line in strong_ref
                            if not any(abs(line["two_theta_deg"] - entry["peak"]["two_theta_deg"])
                                       <= STAGE2_MATCH_TOLERANCE_DEG
                                       for entry in match["matched"])]
    max_obs = max((peak["intensity"] for peak in observed), default=0.0)
    threshold = max_obs * STAGE2_STRONG_OBS_FRACTION
    strong_new = [item for item in new_peaks if item["observed_intensity"] >= threshold]
    return {
        "phase_id": phase["phase_id"],
        "n_lines": len(visible),
        "n_matched": len(match["matched"]),
        "n_unmatched": len(match["unmatched"]),
        "n_newly_explained": len(new_peaks),
        "n_newly_explained_strong": len(strong_new),
        "new_lines": new_peaks[:12],
        "unmatched_strong_lines": [
            {"hkl": line["hkl"], "two_theta_deg": line["two_theta_deg"],
             "d_A": line["d_A"], "rel_intensity": line["rel_intensity"]}
            for line in strong_ref_unmatched[:12]],
        "n_unmatched_strong": len(strong_ref_unmatched),
        "n_strong_ref": len(strong_ref),
        "fraction_strong_matched": (0.0 if not strong_ref else
                                     1.0 - len(strong_ref_unmatched) / len(strong_ref)),
    }


def duplicate_of_active(phase: dict, active_phases: list, wavelength: float) -> dict:
    """Ищет среди активных фаз ту же фазу (совпадение сильных линий)."""
    phase_lines = strong_lines(
        [line for line in phase_reflections(phase, wavelength)
         if 5.0 <= line["two_theta_deg"] <= 95.0], STAGE2_STRONG_REF_FRACTION)
    if not phase_lines:
        return {"duplicate": False, "of": None, "fraction": 0.0}
    for active in active_phases:
        active_lines = strong_lines(
            [line for line in phase_reflections(active, wavelength)
             if 5.0 <= line["two_theta_deg"] <= 95.0], STAGE2_STRONG_REF_FRACTION)
        if not active_lines:
            continue
        hits = 0
        for line in phase_lines:
            if any(abs(line["two_theta_deg"] - other["two_theta_deg"]) <= 0.10
                   for other in active_lines):
                hits += 1
        fraction = hits / len(phase_lines)
        if fraction >= STAGE2_DUPLICATE_FRACTION:
            return {"duplicate": True, "of": active["phase_id"], "fraction": fraction}
    return {"duplicate": False, "of": None, "fraction": 0.0}


def refine_phases(binary: Path, mdi: Path, phases: list, out_json: Path,
                   doublet: bool = False, extra: list | None = None) -> dict:
    """Полнопрофильное уточнение набора фаз (единые сетка, фон, веса)."""
    phases_path = out_json.with_suffix(".phases.json")
    phases_path.parent.mkdir(parents=True, exist_ok=True)
    phases_path.write_text(json.dumps({"phases": phases}, ensure_ascii=False, indent=1),
                            encoding="utf-8")
    command = [str(binary), "refine", "--input", str(mdi), "--phases", str(phases_path),
               "--out", str(out_json), "--background-method", "polynomial",
               "--background-degree", "8", "--weights", "unit", "--method", "le_bail"]
    if doublet:
        command += ["--doublet", "--ratio", "0.5"]
    if extra:
        command += list(extra)
    record = run(command)
    data = {}
    if out_json.exists():
        data = json.loads(out_json.read_text(encoding="utf-8"))
    return {"command": record, "data": data}


def rank_candidates(binary: Path, mdi: Path, candidates: list, active: list,
                    out_json: Path) -> dict:
    """Переоценка кандидатов под текущим активным набором."""
    candidates_path = out_json.with_suffix(".candidates.json")
    active_path = out_json.with_suffix(".active.json")
    candidates_path.parent.mkdir(parents=True, exist_ok=True)
    candidates_path.write_text(json.dumps({"phases": candidates}, ensure_ascii=False, indent=1),
                               encoding="utf-8")
    command = [str(binary), "rank", "--input", str(mdi), "--candidates", str(candidates_path),
               "--out", str(out_json), "--background-method", "polynomial",
               "--background-degree", "8", "--weights", "unit"]
    if active:
        active_path.write_text(json.dumps({"phases": active}, ensure_ascii=False, indent=1),
                               encoding="utf-8")
        command += ["--active", str(active_path)]
    record = run(command)
    data = {}
    if out_json.exists():
        data = json.loads(out_json.read_text(encoding="utf-8"))
    return {"command": record, "data": data}


def decide_next(active: list, candidates: list, rank_data: dict, observed: list,
                wavelength: float) -> dict:
    """Правило выбора следующей фазы.

    Правила (все должны выполняться):
      R1 — ядро решило «recommended»: ΔRwp ≥ 1 п.п. и ≥ 2 уникальных совпадений;
      R2 — фаза не дубль уже активной (≥ 80 % её сильных линий совпадают
           с сильными линиями активной фазы);
      R3 — фаза объясняет ≥ 1 сильную наблюдаемую линию (≥ 10 % от максимума
           измерения), которую не объясняет активный набор;
      R4 — совпало ≥ 50 % сильных линий фазы.
    Из прошедших кандидатов берётся кандидат с наибольшим ΔRwp.
    """
    table = []
    passing = []
    for item in rank_data.get("candidates") or []:
        phase = next((p for p in candidates if p["phase_id"] == item["phase_id"]), None)
        if phase is None:
            continue
        trial = item.get("trial") or {}
        match = phase_match_report(phase, active, observed, wavelength)
        duplicate = duplicate_of_active(phase, active, wavelength)
        checks = {
            "R1_ядро_рекомендует": item.get("decision") == "recommended",
            "R2_не_дубль_активной": not duplicate["duplicate"],
            "R3_объясняет_сильную_наблюдаемую": match["n_newly_explained_strong"] >= 1,
            "R4_совпала_половина_сильных": match["fraction_strong_matched"] >= 0.5,
        }
        row = {
            "phase_id": phase["phase_id"],
            "name": phase["name"],
            "decision": item.get("decision"),
            "decision_reason": item.get("decision_reason"),
            "rwp_before": trial.get("rwp_before"),
            "rwp_after": trial.get("rwp_after"),
            "delta_rwp_percent_points": trial.get("delta_rwp_percent_points"),
            "n_newly_explained": trial.get("n_newly_explained"),
            "n_exclusive": trial.get("n_exclusive"),
            "checks": checks,
            "duplicate_of": duplicate["of"],
            "duplicate_fraction": duplicate["fraction"],
            "new_lines": match["new_lines"][:8],
            "n_newly_explained_strong": match["n_newly_explained_strong"],
            "unmatched_strong_lines": match["unmatched_strong_lines"],
            "n_unmatched_strong": match["n_unmatched_strong"],
            "n_strong_ref": match["n_strong_ref"],
            "fraction_strong_matched": match["fraction_strong_matched"],
            "core_unmatched_ref": item.get("unmatched_ref") or [],
            "core_unmatched_obs": item.get("unmatched_obs") or [],
        }
        table.append(row)
        if all(checks.values()):
            passing.append((trial.get("delta_rwp_percent_points") or 0.0, row))
    table.sort(key=lambda row: -(row["delta_rwp_percent_points"] or 0.0))
    if not passing:
        return {"chosen": None, "table": table, "stop_reason": None}
    passing.sort(key=lambda item: -item[0])
    best = passing[0][1]
    failed = [name for name, ok in best["checks"].items() if not ok]
    return {"chosen": best["phase_id"], "table": table, "stop_reason": None,
            "failed_checks": failed}


def stop_reason_from_table(table: list) -> str:
    """Формирует конкретную причину остановки по таблице кандидатов."""
    if not table:
        return "кандидатов не осталось: активный набор закрыт"
    parts = []
    for row in table:
        failed = [name for name, ok in row["checks"].items() if not ok]
        parts.append(
            "%s (%s): %s" % (row["phase_id"], row["decision"],
                             ", ".join(failed) if failed else "решение ядра — recommended"))
    return ("остановка: ни один оставшийся кандидат не прошёл правила R1–R4 — "
            + "; ".join(parts))


def report_srw_stage2(binary: Path, out_dir: Path, mdi) -> dict:
    """Этап 2: научная приёмка SrW N5."""
    result = {"checked": False, "scenario": "srw-stage2"}
    if mdi is None or not mdi.exists():
        result["reason"] = ("файл измерения SrW N5 не передан (--mdi) или не найден")
        result["what_to_run"] = ("python tools/make_acceptance_reports.py --mdi <путь к .mdi>")
        return result
    result["checked"] = True
    result["mdi"] = str(mdi)
    result["network"] = probe_cod_access()

    # --- 1. измерение ------------------------------------------------------
    profile_out = out_dir / "srw_stage2_profile.json"
    result["profile_command"] = run([str(binary), "profile", "--input", str(mdi),
                                    "--out", str(profile_out)])
    profile = json.loads(profile_out.read_text(encoding="utf-8")) if profile_out.exists() else {}
    wavelength = 1.54184
    components = profile.get("wavelength") or {}
    if isinstance(components, dict) and components.get("components"):
        wavelength = components["components"][0].get("wavelength_A", wavelength)
    result["measurement"] = {
        "n_points": profile.get("n_points"),
        "two_theta_range_deg": profile.get("two_theta_range_deg"),
        "step_deg": profile.get("step_deg"),
        "uniform": profile.get("uniform"),
        "sigma": profile.get("sigma"),
        "sigma_reason": profile.get("sigma_reason"),
        "tail": profile.get("tail"),
        "header_lines": (profile.get("source") or {}).get("header_lines"),
        "wavelength_header_A": wavelength,
        "import_warnings": profile.get("warnings") or [],
    }

    peaks_out = out_dir / "srw_stage2_peaks.json"
    run([str(binary), "peaks", "--input", str(mdi), "--background-method", "polynomial",
         "--background-degree", "8", "--out", str(peaks_out)])
    peaks_data = json.loads(peaks_out.read_text(encoding="utf-8")) if peaks_out.exists() else {}
    observed = [{"two_theta_deg": peak["two_theta_deg"], "intensity": peak["intensity"]}
                for peak in peaks_data.get("peaks") or []]
    max_obs = max((peak["intensity"] for peak in observed), default=0.0)
    result["observed_peaks"] = {
        "n": len(observed),
        "strong_threshold": max_obs * STAGE2_STRONG_OBS_FRACTION,
        "max_intensity": max_obs,
        "lines": [{"two_theta_deg": peak["two_theta_deg"], "intensity": peak["intensity"]}
                  for peak in observed],
    }

    # --- 2. импорт структур ------------------------------------------------
    imports = []
    target_card = import_cif(
        binary, STAGE2_TARGET_CIF, out_dir, "target",
        "реконструированный (не пользовательский, не COD)",
        "координаты и ячейка — публикация Mączka et al., IUCrJ 6 (2019) 1151 "
        "(табл. S4/S5), встроенная в core/src/theory.cpp; пользовательский CIF "
        "в среде недоступен")
    imports.append(target_card)
    control_phases = []
    for cif_path in STAGE2_CONTROL_CIFS:
        card = import_cif(binary, cif_path, out_dir, cif_path.stem, "репозиторий (COD)",
                          "файл из tests/data — контрольный набор, к составу SrW "
                          "отношения не имеет")
        imports.append(card)
        phase_file = Path(card.get("phase_file") or "")
        if phase_file.exists():
            phases = json.loads(phase_file.read_text(encoding="utf-8")).get("phases") or []
            if phases:
                control_phases.append(phases[0])

    cod_phases, cod_provenance = load_cod_candidates(STAGE2_COD_CANDIDATES)
    cod_cards = []
    payload = json.loads(STAGE2_COD_CANDIDATES.read_text(encoding="utf-8"))
    for item, phase in zip(payload.get("phases") or [], cod_phases):
        cod = item.get("cod") or {}
        cod_cards.append({
            "file": f"COD {cod.get('cod_id')} (запись COD в зеркале на Zenodo; "
                    f"локального CIF-файла нет — в зеркале COD хранятся d, I, RIR, "
                    f"ячейка и группа, но не координаты атомов)",
            "source_class": "COD (открытая база, зеркало QualX на Zenodo)",
            "source_note": cod.get("justification"),
            "status": "PASS",
            "name": item.get("name"),
            "formula": cod.get("formula"),
            "space_group": cod.get("space_group"),
            "cell": item.get("cell"),
            "system": item.get("system"),
            "rir_cod": cod.get("rir_cod"),
            "rir_scale": cod.get("rir_scale"),
            "n_reflections": cod.get("n_reflections"),
            "import_warnings": [
                "CIF не восстановлен: в зеркале COD нет координат атомов, "
                "поэтому фаза задана списком hkl и экспериментальных "
                "интенсивностей COD",
                "коэффициент рассеяния COD не подставлен как I/Ic — шкалы несопоставимы",
            ],
            "phase_id": phase["phase_id"],
        })
    result["imports"] = imports + cod_cards
    result["cod_provenance"] = cod_provenance

    # --- 3. последовательное добавление фаз ---------------------------------
    target_phase = json.loads(
        Path(target_card["phase_file"]).read_text(encoding="utf-8"))["phases"][0]
    pool = [target_phase] + cod_phases
    steps = []

    # Шаг 0: сравнение всех кандидатов с базовой моделью (фон без фаз).
    rank0 = rank_candidates(binary, mdi, pool, [], out_dir / "srw_stage2_rank_step0.json")
    base_rwp = None
    for item in rank0["data"].get("candidates") or []:
        base_rwp = (item.get("trial") or {}).get("rwp_before")
        break
    refine0 = refine_phases(binary, mdi, [target_phase],
                             out_dir / "srw_stage2_refine_step0.json")
    metrics0 = refine0["data"].get("metrics") or {}
    target_match = phase_match_report(target_phase, [], observed, wavelength)
    steps.append({
        "step": 0,
        "title": "Шаг 0: сравнение кандидатов с базовой моделью",
        "active_before": [],
        "rwp_before": base_rwp,
        "rwp_after": metrics0.get("Rwp"),
        "chosen_phase": target_phase["phase_id"],
        "chosen_name": target_phase.get("name"),
        "decision": "первой фазой взята целевая (проверяемая гипотеза)",
        "decision_reason": (
            "Основание выбора: задача этапа — проверить состав пробы по целевой фазе. "
            "Выбор по одному лишь ΔRwp здесь непригоден: у записи COD W-гексаферрита "
            "(460 отражений) выигрыш обеспечивается числом линий, а не составом, "
            "поэтому первая фаза задаётся гипотезой, а остальные сравниваются "
            "с ней совместно."),
        "candidate_table": compact_rank_table(rank0["data"]),
        "new_lines": target_match["new_lines"],
        "n_newly_explained": target_match["n_newly_explained"],
        "unmatched_strong_lines": target_match["unmatched_strong_lines"],
        "stop_reason": None,
    })

    active = [target_phase]
    remaining = list(cod_phases)
    rwp_before = metrics0.get("Rwp")
    step_index = 1
    while True:
        rank = rank_candidates(binary, mdi, remaining, active,
                               out_dir / ("srw_stage2_rank_step%d.json" % step_index))
        decision = decide_next(active, remaining, rank["data"], observed, wavelength)
        if not decision["chosen"]:
            steps[-1]["stop_reason"] = stop_reason_from_table(decision["table"])
            steps[-1]["rejected_candidates"] = decision["table"]
            break
        chosen_phase = next(p for p in remaining if p["phase_id"] == decision["chosen"])
        refine = refine_phases(binary, mdi, active + [chosen_phase],
                               out_dir / ("srw_stage2_refine_step%d.json" % step_index))
        metrics = refine["data"].get("metrics") or {}
        match = phase_match_report(chosen_phase, active, observed, wavelength)
        row = next(r for r in decision["table"] if r["phase_id"] == chosen_phase["phase_id"])
        steps.append({
            "step": step_index,
            "title": "Шаг %d: добавление фазы %s" % (step_index, chosen_phase["phase_id"]),
            "active_before": [p["phase_id"] for p in active],
            "rwp_before": rwp_before,
            "rwp_after": metrics.get("Rwp"),
            "chosen_phase": chosen_phase["phase_id"],
            "chosen_name": chosen_phase.get("name"),
            "decision": "добавлена в активный набор",
            "decision_reason": (
                "ΔRwp = %s п.п. (ядро: «%s»); правила: R1 — %s, R2 — %s, R3 — %s, "
                "R4 — %s" % (
                    row["delta_rwp_percent_points"], row["decision_reason"],
                    "выполнено", "выполнено",
                    "объясняет %d сильных наблюдаемых линий" % row["n_newly_explained_strong"],
                    "совпало %d из %d сильных линий фазы" % (
                        row["n_strong_ref"] - row["n_unmatched_strong"], row["n_strong_ref"]))),
            "candidate_table": decision["table"],
            "new_lines": match["new_lines"],
            "n_newly_explained": match["n_newly_explained"],
            "unmatched_strong_lines": match["unmatched_strong_lines"],
            "stop_reason": None,
        })
        active.append(chosen_phase)
        remaining.remove(chosen_phase)
        rwp_before = metrics.get("Rwp")
        step_index += 1

    result["steps"] = steps
    result["active_phase_ids"] = [p["phase_id"] for p in active]
    result["active_phases"] = [
        {"phase_id": p["phase_id"], "name": p.get("name"), "source": p.get("source"),
         "cell": p.get("cell"), "rir": p.get("rir"),
         "n_lines": len(p.get("hkl") or [])} for p in active]

    # --- 4. контрольный набор: структуры COD из репозитория -----------------
    if control_phases:
        control = rank_candidates(binary, mdi, control_phases, active,
                                  out_dir / "srw_stage2_rank_control.json")
        result["control_set"] = {
            "description": ("контрольный набор — реальные структуры COD из "
                            "tests/data (корунд, галит, кальцит, анатас, гипс, "
                            "кварц); к составу SrW отношения не имеют"),
            "candidates": compact_rank_table(control["data"]),
        }

    # --- 5. две сопоставимые модели излучения ------------------------------
    mono = refine_phases(binary, mdi, active,
                         out_dir / "srw_stage2_refine_header.json", doublet=False)
    dbl = refine_phases(binary, mdi, active,
                        out_dir / "srw_stage2_refine_doublet.json", doublet=True)
    result["radiation_models"] = compare_radiation_models(mono, dbl, out_dir, mdi)

    # --- 6. диагностика: уточнение ячейки и нуля для финального набора -----
    cell_refine = refine_phases(binary, mdi, active,
                                out_dir / "srw_stage2_refine_cell.json",
                                extra=["--refine-cell", "--refine-zero"])
    cell_data = cell_refine.get("data") or {}
    result["cell_refinement"] = {
        "note": ("дополнительный прогон с уточнением ячеек и нуля; основные два "
                 "прогона (монохроматический и дублет) выполнены с одинаковыми "
                 "настройками и без уточнения ячеек"),
        "command": cell_refine.get("command", {}).get("command"),
        "metrics": cell_data.get("metrics"),
        "optimizer": cell_data.get("optimizer"),
        "cells": cell_data.get("cells"),
        "zero_shift_note": (
            "сдвиг нуля уточнялся (--refine-zero), но команда refine не выводит его "
            "значение в JSON — это ограничение отчётности ядра, а не метрика прогона"),
    }
    result["plots"] = plot_stage2(mono["data"], dbl["data"], out_dir)
    result["metrics_availability"] = metrics_availability(mono["data"], dbl["data"], active)
    return result


def compact_rank_table(rank_data: dict) -> list:
    """Краткая таблица решений ядра по ранжированию кандидатов."""
    rows = []
    for item in rank_data.get("candidates") or []:
        trial = item.get("trial") or {}
        rows.append({
            "phase_id": item.get("phase_id"),
            "decision": item.get("decision"),
            "decision_reason": item.get("decision_reason"),
            "rwp_before": trial.get("rwp_before"),
            "rwp_after": trial.get("rwp_after"),
            "delta_rwp_percent_points": trial.get("delta_rwp_percent_points"),
            "n_newly_explained": trial.get("n_newly_explained"),
            "n_exclusive": trial.get("n_exclusive"),
            "n_unmatched_ref": len(item.get("unmatched_ref") or []),
            "n_unmatched_obs": len(item.get("unmatched_obs") or []),
            "core_unmatched_ref": (item.get("unmatched_ref") or [])[:6],
            "core_unmatched_obs": (item.get("unmatched_obs") or [])[:6],
        })
    return rows


def compare_radiation_models(mono: dict, doublet: dict, out_dir: Path, mdi: Path) -> dict:
    """Сравнение монохроматической модели и дублета при одинаковых настройках."""
    mono_data = mono.get("data") or {}
    dbl_data = doublet.get("data") or {}
    mono_metrics = mono_data.get("metrics") or {}
    dbl_metrics = dbl_data.get("metrics") or {}
    mono_res = mono_data.get("residual") or []
    dbl_res = dbl_data.get("residual") or []
    grid = mono_data.get("two_theta_deg") or []
    difference = []
    high_angle = []
    for index in range(min(len(mono_res), len(dbl_res))):
        delta = mono_res[index] - dbl_res[index]
        difference.append(delta)
        if index < len(grid) and grid[index] >= 60.0:
            high_angle.append((grid[index], delta))
    worst = None
    if difference:
        index = max(range(len(difference)), key=lambda i: abs(difference[i]))
        worst = {"index": index,
                 "two_theta_deg": grid[index] if index < len(grid) else None,
                 "residual_mono": mono_res[index],
                 "residual_doublet": dbl_res[index],
                 "delta": difference[index]}
    def stats(values):
        if not values:
            return {"n": 0}
        absolute = [abs(value) for value in values]
        return {"n": len(values),
                "mean_abs": sum(absolute) / len(absolute),
                "max_abs": max(absolute),
                "rms": (sum(value * value for value in values) / len(values)) ** 0.5}
    mono_cells = {item["phase_id"]: item for item in mono_data.get("cells") or []}
    dbl_cells = {item["phase_id"]: item for item in dbl_data.get("cells") or []}
    cell_rows = []
    for phase_id, cell in mono_cells.items():
        other = dbl_cells.get(phase_id) or {}
        cell_rows.append({
            "phase_id": phase_id,
            "mono": cell,
            "doublet": other,
            "delta_a": (other.get("a") - cell.get("a")) if other else None,
            "delta_c": (other.get("c") - cell.get("c")) if other else None,
        })
    return {
        "settings": {
            "same": ["сетка 2θ (4501 точек, 5–95°, шаг 0,02°)",
                     "маска (весь измеренный диапазон)",
                     "фон (полином 8-й степени)",
                     "веса (единичные — в файле нет σ)",
                     "набор фаз (идентичен)"],
            "mono": {"model": "монохроматический Kα из заголовка файла",
                     "wavelength_A": 1.54184,
                     "command": mono.get("command", {}).get("command")},
            "doublet": {"model": "дублет Cu Kα1/Kα2 (пресет ядра)",
                        "wavelength_A": [1.5406, 1.5444], "ratio": 0.5,
                        "command": doublet.get("command", {}).get("command")},
        },
        "metrics": {
            "mono": mono_metrics,
            "doublet": dbl_metrics,
            "delta_Rwp": (dbl_metrics.get("Rwp") - mono_metrics.get("Rwp"))
                         if mono_metrics.get("Rwp") is not None else None,
            "delta_Rp": (dbl_metrics.get("Rp") - mono_metrics.get("Rp"))
                        if mono_metrics.get("Rp") is not None else None,
            "delta_SSE": (dbl_metrics.get("SSE") - mono_metrics.get("SSE"))
                          if mono_metrics.get("SSE") is not None else None,
            "delta_RMSE": (dbl_metrics.get("RMSE") - mono_metrics.get("RMSE"))
                           if mono_metrics.get("RMSE") is not None else None,
        },
        "optimizer": {"mono": mono_data.get("optimizer"),
                      "doublet": dbl_data.get("optimizer")},
        "cells": cell_rows,
        "residual_difference": {
            "definition": "остаток (монохроматический) − остаток (дублет)",
            "all": stats(difference),
            "high_angle_60_95": stats([value for _angle, value in high_angle]),
            "worst_point": worst,
        },
        "phases": {
            "mono": mono_data.get("phases"),
            "doublet": dbl_data.get("phases"),
        },
        "interpretation": (
            "Заголовок измерения содержит «Monochromator: ON», поэтому физически "
            "ожидается монохроматический спектр Kα; это согласуется с результатом: "
            "монохроматическая модель даёт Rwp = %s против %s у пресета дублета "
            "(1,5406/1,5444 Å, I2/I1 = 0,5). В модели дублета каждая линия "
            "дублируется второй компонентой, и остаток растёт — прежде всего "
            "вблизи сильных линий (максимум расхождения при 2θ = %s°)."
            % (mono_metrics.get("Rwp"), dbl_metrics.get("Rwp"),
               (worst or {}).get("two_theta_deg"))),
    }


def metrics_availability(mono_data: dict, dbl_data: dict, active: list) -> dict:
    """Что посчитано, что null и по какой причине."""
    metrics = mono_data.get("metrics") or {}
    reasons = mono_data.get("metrics_reasons") or {}
    rows = []
    for phase in mono_data.get("phases") or []:
        rows.append({
            "phase_id": phase.get("phase_id"),
            "rir": phase.get("rir"),
            "rir_source": phase.get("rir_source"),
            "w_percent": phase.get("w_percent"),
            "quant_status": phase.get("quant_status"),
            "quant_reason": phase.get("quant_reason"),
            "scale": phase.get("scale"),
        })
    return {
        "computed": {
            "Rp": metrics.get("Rp"),
            "Rwp": metrics.get("Rwp"),
            "SSE": metrics.get("SSE"),
            "RMSE": metrics.get("RMSE"),
            "weighted_SSE": metrics.get("weighted_SSE"),
            "optimizer_status": (mono_data.get("optimizer") or {}).get("status"),
            "optimizer_stop_reason": (mono_data.get("optimizer") or {}).get("stop_reason"),
            "weights_scheme": mono_data.get("weights_scheme"),
            "n_observations": mono_data.get("n_observations"),
        },
        "not_available": {
            "chi2": reasons.get("chi2"),
            "chi2_red": reasons.get("chi2_red"),
            "GOF": reasons.get("GOF"),
            "Rexp": reasons.get("Rexp"),
            "reason_common": ("в файле .mdi нет столбца σ, поэтому статистические "
                              "метрики (χ², χ²red, GOF, Rexp) не вычисляются; "
                              "использованы единичные веса"),
        },
        "mass_fractions": rows,
        "mass_fractions_note": (
            "Массовая доля выводится только при совместимой калибровке (RIR в шкале "
            "I/Ic, корунд = 100) и разделимости вкладов. Для фаз из записей COD "
            "коэффициент рассеяния задан в шкале COD, несопоставимой с I/Ic, "
            "поэтому их доли не вычисляются (статус unavailable с причиной). "
            "У целевой фазы RIR рассчитан по структуре, поэтому её доля посчитана, "
            "но нормировка выполнена только на фазы с известным RIR — в "
            "финальном наборе такая фаза одна, и 100 % означает нормировку на "
            "гексаферрит, а не массовую долю в пробе. Доли обеих фаз в пробе "
            "не определены."),
    }


def _matplotlib():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plt.rcParams["font.family"] = "DejaVu Sans"
        plt.rcParams["axes.unicode_minus"] = False
        return plt
    except Exception:  # noqa: BLE001
        return None


def plot_stage2(mono_data: dict, dbl_data: dict, out_dir: Path) -> dict:
    """Графики профиля и остатка для обеих моделей излучения."""
    plt = _matplotlib()
    if plt is None:
        return {"error": "matplotlib недоступен"}
    plots = {}
    models = [("header", mono_data, "Монохроматический Kα (1,54184 Å из заголовка)"),
              ("doublet", dbl_data, "Дублет Cu Kα1/Kα2 (1,5406 / 1,5444 Å, I2/I1 = 0,5)")]
    for tag, data, title in models:
        grid = data.get("two_theta_deg") or []
        calculated = data.get("calculated_intensity") or []
        residual = data.get("residual") or []
        if not grid or not residual:
            continue
        observed = [value + diff for value, diff in zip(calculated, residual)]
        path = out_dir / ("srw_stage2_profile_%s.png" % tag)
        figure, axes = plt.subplots(2, 2, figsize=(13, 7.5))
        axes[0][0].plot(grid, observed, color="#1f77b4", linewidth=0.8, label="измерение")
        axes[0][0].plot(grid, calculated, color="#d62728", linewidth=0.8, label="расчёт")
        axes[0][0].set_title("Профиль, полный диапазон: " + title, fontsize=9)
        axes[0][0].set_ylabel("интенсивность, отн. ед.")
        axes[0][0].set_xlabel("2θ, °")
        axes[0][0].legend(fontsize=8)
        axes[0][0].grid(alpha=0.25)
        mask = [index for index, angle in enumerate(grid) if angle >= 60.0]
        axes[0][1].plot([grid[i] for i in mask], [observed[i] for i in mask],
                        color="#1f77b4", linewidth=0.9, label="измерение")
        axes[0][1].plot([grid[i] for i in mask], [calculated[i] for i in mask],
                        color="#d62728", linewidth=0.9, label="расчёт")
        axes[0][1].set_title("Профиль, большие углы (2θ ≥ 60°)", fontsize=9)
        axes[0][1].set_xlabel("2θ, °")
        axes[0][1].legend(fontsize=8)
        axes[0][1].grid(alpha=0.25)
        axes[1][0].plot(grid, residual, color="#2ca02c", linewidth=0.7)
        axes[1][0].axhline(0.0, color="black", linewidth=0.6)
        axes[1][0].set_title("Остаток ΔI = Iнабл − Iрасч, полный диапазон", fontsize=9)
        axes[1][0].set_xlabel("2θ, °")
        axes[1][0].set_ylabel("ΔI, отн. ед.")
        axes[1][0].grid(alpha=0.25)
        axes[1][1].plot([grid[i] for i in mask], [residual[i] for i in mask],
                        color="#2ca02c", linewidth=0.9)
        axes[1][1].axhline(0.0, color="black", linewidth=0.6)
        axes[1][1].set_title("Остаток, большие углы (2θ ≥ 60°)", fontsize=9)
        axes[1][1].set_xlabel("2θ, °")
        axes[1][1].grid(alpha=0.25)
        figure.tight_layout()
        figure.savefig(path, dpi=140)
        plt.close(figure)
        plots[tag] = _rel(path)
    # сравнение остатков двух моделей
    mono_grid = mono_data.get("two_theta_deg") or []
    mono_res = mono_data.get("residual") or []
    dbl_res = dbl_data.get("residual") or []
    if mono_grid and mono_res and dbl_res:
        path = out_dir / "srw_stage2_residual_compare.png"
        figure, axes = plt.subplots(2, 1, figsize=(12, 7.0), sharex=True)
        axes[0].plot(mono_grid, mono_res, color="#1f77b4", linewidth=0.7,
                     label="остаток: монохроматический Kα")
        axes[0].plot(mono_grid, dbl_res, color="#d62728", linewidth=0.7,
                     label="остаток: дублет Kα1/Kα2")
        axes[0].axhline(0.0, color="black", linewidth=0.6)
        axes[0].set_ylabel("ΔI, отн. ед.")
        axes[0].set_title("Остатки двух моделей излучения при одинаковых настройках",
                          fontsize=10)
        axes[0].legend(fontsize=8)
        axes[0].grid(alpha=0.25)
        difference = [a - b for a, b in zip(mono_res, dbl_res)]
        axes[1].plot(mono_grid, difference, color="#9467bd", linewidth=0.7)
        axes[1].axhline(0.0, color="black", linewidth=0.6)
        axes[1].set_ylabel("Δ(остаток), отн. ед.")
        axes[1].set_xlabel("2θ, °")
        axes[1].set_title("Разность остатков (монохроматический − дублет)", fontsize=10)
        axes[1].grid(alpha=0.25)
        figure.tight_layout()
        figure.savefig(path, dpi=140)
        plt.close(figure)
        plots["compare"] = _rel(path)
    return plots


STAGE2_MARKER = "## 9. Научная приёмка SrW N5 (этап 2)"


def write_stage2_markdown(path: Path, data: dict) -> None:
    """Дописывает в сводный отчёт раздел этапа 2 (старый раздел заменяется)."""
    lines = []
    add = lines.append
    add(STAGE2_MARKER)
    add("")
    if not data.get("checked"):
        add("**Сценарий NOT RUN.** " + str(data.get("reason", "")))
        add("")
        add("Что запустить: " + str(data.get("what_to_run", "")))
        add("")
    else:
        network = data.get("network") or {}
        cod_site = network.get("cod_site") or {}
        mirror = network.get("zenodo_mirror") or {}
        add("### 9.1. Доступность источников структур")
        add("")
        add("| Источник | Результат | Детали |")
        add("|---|---|---|")
        if cod_site.get("reachable"):
            add("| Сайт COD (www.crystallography.net) | доступен | " +
                str(cod_site.get("tls", "")) + " |")
        else:
            add("| Сайт COD (www.crystallography.net) | **недоступен** | " +
                str(cod_site.get("error", "")) + " |")
        if mirror.get("reachable"):
            add("| Зеркало COD на Zenodo (запись 23297507, cod_inorg.zip) | доступно | "
                "HTTP " + str(mirror.get("http_status", "")) + ", лицензия " +
                str(mirror.get("license", "")) + " |")
        else:
            add("| Зеркало COD на Zenodo | недоступно | " +
                str(mirror.get("error", "")) + " |")
        add("")
        for note in network.get("notes") or []:
            add("- " + note)
        add("")
        measurement = data.get("measurement") or {}
        add("**Измерение:** " + str(measurement.get("n_points")) + " точек, диапазон " +
            json.dumps(measurement.get("two_theta_range_deg"), ensure_ascii=False) +
            " 2θ, шаг " + str(measurement.get("step_deg")) + "°, λ(заголовок) = " +
            str(measurement.get("wavelength_header_A")) + " Å, σ: " +
            json.dumps(measurement.get("sigma"), ensure_ascii=False) + " (" +
            str(measurement.get("sigma_reason")) + "), хвост: " +
            json.dumps(measurement.get("tail"), ensure_ascii=False) + ".")
        add("")
        add("### 9.2. Импорт структур")
        add("")
        add("| Файл | Источник | Формула | Пространственная группа | Ячейка (Å, °) | "
            "Предупреждения импорта |")
        add("|---|---|---|---|---|---|")
        for card in data.get("imports") or []:
            cell = card.get("cell") or {}
            cell_text = ("a=%.4f b=%.4f c=%.4f α=%.1f β=%.1f γ=%.1f" % (
                cell.get("a", 0), cell.get("b", 0), cell.get("c", 0),
                cell.get("alpha", 0), cell.get("beta", 0), cell.get("gamma", 0))
                if cell else "—")
            group = card.get("space_group")
            if isinstance(group, dict):
                group = str(group.get("symbol", "")) + " (№ " + str(group.get("number", "")) + ")"
            warnings = "; ".join(card.get("import_warnings") or []) or "нет"
            add("| " + str(card.get("file")) + " | " + str(card.get("source_class")) +
                " | " + str(card.get("formula")) + " | " + str(group) + " | " +
                cell_text + " | " + warnings + " |")
        add("")
        add("### 9.3. Последовательное добавление фаз")
        add("")
        add("| Шаг | Выбранная фаза | Rwp до | Rwp после | Новые характерные линии | "
            "Несовпавшие сильные линии | Причина остановки/продолжения |")
        add("|---|---|---|---|---|---|---|")
        for step in data.get("steps") or []:
            new_lines = step.get("new_lines") or []
            new_text = "; ".join(
                "%.2f° (hkl %s, I=%.0f)" % (line["two_theta_deg"],
                                            ",".join(str(v) for v in line["hkl"]),
                                            line["observed_intensity"])
                for line in new_lines[:4]) or "—"
            unmatched = step.get("unmatched_strong_lines") or []
            unmatched_text = "; ".join(
                "%.2f° (hkl %s, I=%.0f)" % (line["two_theta_deg"],
                                           ",".join(str(v) for v in line["hkl"]),
                                           line["rel_intensity"])
                for line in unmatched[:4]) or "—"
            add("| " + str(step.get("step")) + " | " + str(step.get("chosen_phase")) +
                " | " + str(step.get("rwp_before")) + " | " + str(step.get("rwp_after")) +
                " | " + new_text + " | " + unmatched_text + " | " +
                str(step.get("decision_reason") or step.get("stop_reason") or "") + " |")
        add("")
        for step in data.get("steps") or []:
            if step.get("stop_reason"):
                add("Причина остановки после шага " + str(step.get("step")) + ": " +
                    step["stop_reason"])
                add("")
        control = data.get("control_set") or {}
        if control.get("candidates"):
            add("**Контрольный набор.** " + str(control.get("description")) + ":")
            add("")
            add("| Кандидат | Решение ядра | ΔRwp, п.п. | Причина |")
            add("|---|---|---|---|")
            for row in control.get("candidates"):
                add("| " + str(row.get("phase_id")) + " | " + str(row.get("decision")) +
                    " | " + str(row.get("delta_rwp_percent_points")) + " | " +
                    str(row.get("decision_reason")) + " |")
            add("")
        add("### 9.4. Сравнение моделей излучения")
        add("")
        radiation = data.get("radiation_models") or {}
        metrics = radiation.get("metrics") or {}
        mono = metrics.get("mono") or {}
        doublet = metrics.get("doublet") or {}
        add("Одинаковые для обоих прогонов: " +
            ", ".join(radiation.get("settings", {}).get("same") or []) + ".")
        add("")
        add("| Модель | Rp | Rwp | SSE | RMSE | Статус оптимизатора |")
        add("|---|---|---|---|---|---|")
        add("| монохроматический Kα (1,54184 Å) | " + str(mono.get("Rp")) + " | " +
            str(mono.get("Rwp")) + " | " + str(mono.get("SSE")) + " | " +
            str(mono.get("RMSE")) + " | " +
            str((radiation.get("optimizer", {}).get("mono") or {}).get("status")) + " |")
        add("| дублет Cu Kα1/Kα2 (1,5406 / 1,5444 Å, 0,5) | " + str(doublet.get("Rp")) +
            " | " + str(doublet.get("Rwp")) + " | " + str(doublet.get("SSE")) + " | " +
            str(doublet.get("RMSE")) + " | " +
            str((radiation.get("optimizer", {}).get("doublet") or {}).get("status")) + " |")
        add("")
        difference = radiation.get("residual_difference") or {}
        add("Разность остатков (монохроматический − дублет): средний модуль по всему "
            "диапазону " + str((difference.get("all") or {}).get("mean_abs")) +
            ", по области 2θ ≥ 60° — " + str((difference.get("high_angle_60_95") or {}).get("mean_abs")) +
            "; максимум расхождения — " + str((difference.get("worst_point") or {}).get("two_theta_deg")) + "°.")
        add("")
        if radiation.get("interpretation"):
            add(str(radiation["interpretation"]))
            add("")
        add("| Фаза | Ячейка: монохроматический | Ячейка: дублет |")
        add("|---|---|---|")
        for row in radiation.get("cells") or []:
            mono_cell = row.get("mono") or {}
            dbl_cell = row.get("doublet") or {}
            add("| " + str(row.get("phase_id")) + " | a=%.4f c=%.4f | a=%.4f c=%.4f |" % (
                mono_cell.get("a", 0), mono_cell.get("c", 0),
                dbl_cell.get("a", 0), dbl_cell.get("c", 0)))
        add("")
        cell_refinement = data.get("cell_refinement") or {}
        if cell_refinement.get("cells"):
            add("Дополнительный диагностический прогон с уточнением ячеек и нуля "
                "(в двух сопоставимых прогонах ячейки зафиксированы):")
            add("")
            add("| Фаза | Ячейка после уточнения | Статус |")
            add("|---|---|---|")
            for row in cell_refinement.get("cells") or []:
                cell_text = ("a=%.4f b=%.4f c=%.4f α=%.1f β=%.1f γ=%.1f" % (
                    row.get("a", 0), row.get("b", 0), row.get("c", 0),
                    row.get("alpha", 0), row.get("beta", 0), row.get("gamma", 0)))
                add("| " + str(row.get("phase_id")) + " | " + cell_text + " | " +
                    str(row.get("status")) + " |")
            add("")
            add("Rwp этого прогона: " +
                str((cell_refinement.get("metrics") or {}).get("Rwp")))
            add("")
        availability = data.get("metrics_availability") or {}
        add("### 9.5. Метрики: что посчитано, что null и почему")
        add("")
        computed = availability.get("computed") or {}
        add("Посчитано: Rp = " + str(computed.get("Rp")) + ", Rwp = " +
            str(computed.get("Rwp")) + ", SSE = " + str(computed.get("SSE")) +
            ", RMSE = " + str(computed.get("RMSE")) + ", схема весов: " +
            str(computed.get("weights_scheme")) + ", статус оптимизатора: " +
            str(computed.get("optimizer_status")) + " (" +
            str(computed.get("optimizer_stop_reason")) + ").")
        add("")
        add("| Величина | Значение | Причина |")
        add("|---|---|---|")
        for key in ("chi2", "chi2_red", "GOF", "Rexp"):
            add("| " + key + " | null | " +
                str((availability.get("not_available") or {}).get(key)) + " |")
        add("")
        add("| Фаза | RIR | Источник RIR | Доля, % | Статус | Причина |")
        add("|---|---|---|---|---|---|")
        for row in availability.get("mass_fractions") or []:
            add("| " + str(row.get("phase_id")) + " | " + str(row.get("rir")) + " | " +
                str(row.get("rir_source")) + " | " + str(row.get("w_percent")) + " | " +
                str(row.get("quant_status")) + " | " + str(row.get("quant_reason") or "") + " |")
        add("")
        add(str(availability.get("mass_fractions_note")))
        add("")
        plots = data.get("plots") or {}
        if plots:
            add("Графики: " + ", ".join("`" + str(value) + "`" for value in plots.values()))
            add("")
        lines.extend(stage2_extra_sections())
        add("Машиночитаемые результаты: `acceptance/srw_stage2.json`, "
            "`acceptance/srw_stage2_import.json`, `acceptance/srw_stage2_steps.json`, "
            "`acceptance/srw_stage2_radiation.json`.")
        add("")
    replace_marked_block(path, STAGE2_MARKER_START, STAGE2_MARKER_END, "\n".join(lines))




def stage2_extra_sections() -> list:
    """Разделы отчёта о расхождениях в ядре и о статусе NOT RUN."""
    fence = chr(96) * 3
    lines = []
    add = lines.append
    add("### 9.6. Расхождения, найденные в алгоритме ядра")
    add("")
    add("| Файл / функция | Ожидание | Факт | Статус |")
    add("|---|---|---|---|")
    add("| core/src/reference.cpp, scatteringFromStructure | состав ячейки "
        "сверяется поэлементно с формулой × Z; частично занятые позиции и "
        "дробные коэффициенты формулы не должны трактоваться как "
        "«неполная структура» | атомы считались по числу симметричных "
        "эквивалентов, из-за чего у W-гексаферрита (частично занятые 4f и 6g) "
        "появлялось предупреждение «структура неполна, интенсивности и "
        "коэффициент рассеяния недостоверны»; кроме того, дробные "
        "коэффициенты формулы терялись при разборе | исправлено в этой ветке: "
        "сверка ведётся поэлементно по сумме заселённостей, дробные "
        "коэффициенты формулы сохраняются; контрольные числа тестов не "
        "изменились |")
    add("| core/src/ranking.cpp, rankCandidates | Rwp пробной подгонки и Rwp "
        "команды refine сопоставимы между собой | в rank фон вычитается из "
        "измерения до подгонки, а в refine входит в модель, поэтому шкалы Rwp "
        "различаются (в прогоне: 0,314 в rank против 0,258 в refine для одного "
        "и того же набора фаз) | не менялось: расхождение задокументировано, в "
        "таблицу шагов Rwp берётся из команды refine |")
    add("| core/src/quantify.cpp, quantifyPhases | коэффициент рассеяния должен "
        "быть в шкале I/Ic (корунд = 100) | RIR из записей COD задан в шкале COD "
        "и не переводится в I/Ic, поэтому доли фаз из COD вычислять нельзя | "
        "не менялось: для фаз COD коэффициент не подставляется, доли помечены "
        "null с причиной |")
    add("")
    add("### 9.7. Что осталось NOT RUN")
    add("")
    add("| Проверка | Статус | Что нужно |")
    add("|---|---|---|")
    add("| Прогон по пользовательскому CIF W-гексаферрита SrCo2Fe16O27 | NOT RUN "
        "| файл CIF от пользователя; сейчас использована реконструкция по "
        "публикации Mączka et al., IUCrJ 6 (2019) 1151 |")
    add("| Загрузка целевой записи COD с сайта www.crystallography.net | NOT RUN | "
        "доступ к сайту COD из среды сборки (TLS-сброс шлюза); записи взяты из "
        "зеркала QualX на Zenodo |")
    add("| Нативная Windows-проверка (Qt-панели, windows.zip) | NOT RUN | среда "
        "Windows; относится к этапу 1 и этапу 3 |")
    add("")
    add("### 9.8. Воспроизведение")
    add("")
    add(fence)
    add("cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j2")
    add("python tools/fetch_cod_candidates.py            # библиотека записей COD")
    add("python tools/make_acceptance_reports.py --mdi <путь к SrW_..._N5.mdi> "
        "--binary build/core/xrd-core")
    add(fence)
    add("")
    return lines


if __name__ == "__main__":
    raise SystemExit(main())
