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


def report_mixture(binary: Path, out_dir: Path) -> dict:
    profile = ROOT / "examples/data/demo_mix_70_30.xy"
    phases_path = out_dir / "mixture_phases.json"
    out_dir.mkdir(parents=True, exist_ok=True)
    phases_path.write_text(json.dumps(mixture_phases_payload(), ensure_ascii=False, indent=1),
                           encoding="utf-8")
    result = {"profile": str(profile.relative_to(ROOT)),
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
    result["plot"] = str(plot_path.relative_to(ROOT)) if plot_profile(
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
    result["database"] = str(database.relative_to(ROOT))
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
            result["plot"] = str(plot_path.relative_to(ROOT)) if plot_profile(
                x_grid, observed, calculated, residual,
                "SrW N5: измерение и расчёт (режим из заголовка)", plot_path) else None
    result["modes"] = modes
    (out_dir / "srw_n5.json").write_text(json.dumps(result, ensure_ascii=False, indent=2),
                                         encoding="utf-8")
    return result


# --- сводный документ ----------------------------------------------------------


def write_markdown(path: Path, env: dict, mixture: dict, srw: dict) -> None:
    lines = ["# Отчёты приёмки xrdtoolkit", "",
             f"Сформировано: {time.strftime('%Y-%m-%d %H:%M:%S')}", "",
             "## Версии окружения", "",
             "| Что | Значение |", "|---|---|"]
    for key, value in env.items():
        lines.append(f"| {key} | {value} |")
    lines += ["", "## 1. Синтетическая смесь 70/30", "",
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

    lines += ["## 2. Реальный образец SrW N5", ""]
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
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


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

    print("Смесь 70/30: доли", [(r["phase_id"], r["w_percent"]) for r in mixture.get("rows", [])])
    print("  Rwp =", (mixture.get("metrics") or {}).get("Rwp"), "| график:", mixture.get("plot"))
    if srw.get("checked"):
        print("SrW N5: точек", (srw.get("profile") or {}).get("n_points"),
              "| режимы:", list((srw.get("modes") or {}).keys()))
    else:
        print("SrW N5: не проверен —", srw.get("reason"))
    print("Сводный отчёт:", args.doc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
