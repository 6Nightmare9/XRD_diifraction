#!/usr/bin/env python3
"""Итоговая сводка приёмки по реальному измерению SrW N5.

Скрипт прогоняет ядро на реальном файле `data/measurements/*.mdi` и собирает
сводку по четырём прогонам:

* монохроматический Kα (λ из заголовка) — без уточнения решёток и с уточнением;
* дублет Cu Kα1/Kα2 — без уточнения решёток и с уточнением.

Результат: `acceptance/srw_n5_final/srw_n5_summary.json`,
`acceptance/srw_n5_final/srw_n5_summary.csv` и два графика (профиль, расчёт,
штрихи отражений и остаток). В сводке по каждой принятой фазе указан источник
исходной ячейки, какие параметры решётки уточнялись, их начальные и конечные
значения, ограничения симметрии и фактический статус.

Запуск:

    python3 tools/make_srw_summary.py [--binary build/core/xrd-core]
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "acceptance" / "srw_n5_final"
SEQ = ROOT / "acceptance" / "radiation_sequential"


def run_core(binary: Path, arguments: list[str], out_json: Path) -> dict:
    command = [str(binary)] + arguments + ["--out", str(out_json)]
    subprocess.run(command, check=True, capture_output=True, text=True)
    return json.loads(out_json.read_text(encoding="utf-8"))


def d_spacing(hkl, cell) -> float:
    """Межплоскостное расстояние по метрическому тензору ячейки (Å)."""
    a, b, c = cell["a"], cell["b"], cell["c"]
    alpha = math.radians(cell.get("alpha", 90.0))
    beta = math.radians(cell.get("beta", 90.0))
    gamma = math.radians(cell.get("gamma", 90.0))
    g = [[a * a, a * b * math.cos(gamma), a * c * math.cos(beta)],
         [a * b * math.cos(gamma), b * b, b * c * math.cos(alpha)],
         [a * c * math.cos(beta), b * c * math.cos(alpha), c * c]]
    det = (g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1])
           - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0])
           + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]))
    if abs(det) < 1e-12:
        return 0.0
    inv = [[0.0] * 3 for _ in range(3)]
    inv[0][0] = (g[1][1] * g[2][2] - g[1][2] * g[2][1]) / det
    inv[0][1] = (g[0][2] * g[2][1] - g[0][1] * g[2][2]) / det
    inv[0][2] = (g[0][1] * g[1][2] - g[0][2] * g[1][1]) / det
    inv[1][0] = inv[0][1]
    inv[1][1] = (g[0][0] * g[2][2] - g[0][2] * g[2][0]) / det
    inv[1][2] = (g[0][2] * g[1][0] - g[0][0] * g[1][2]) / det
    inv[2][0] = inv[0][2]
    inv[2][1] = inv[1][2]
    inv[2][2] = (g[0][0] * g[1][1] - g[0][1] * g[1][0]) / det
    h, k, l = hkl
    value = (h * h * inv[0][0] + k * k * inv[1][1] + l * l * inv[2][2]
             + 2 * h * k * inv[0][1] + 2 * h * l * inv[0][2] + 2 * k * l * inv[1][2])
    return 1.0 / math.sqrt(value) if value > 0 else 0.0


def stick_positions(phases, wavelength: float, two_theta_max: float):
    """Положения штрихов отражений принятых фаз: [(2θ, высота, цвет)]."""
    sticks = []
    colors = ["#2e8b57", "#b8860b"]
    for index, phase in enumerate(phases):
        cell = phase.get("cell") or {}
        if not cell:
            continue
        intensities = phase.get("reference_intensities") or []
        for number, hkl in enumerate(phase.get("hkl") or []):
            spacing = d_spacing(hkl, cell)
            if spacing <= 0:
                continue
            argument = wavelength / (2.0 * spacing)
            if argument >= 1.0:
                continue
            two_theta = 2.0 * math.degrees(math.asin(argument))
            if two_theta > two_theta_max:
                continue
            height = 0.0
            if number < len(intensities):
                item = intensities[number]
                height = float(item.get("value", item.get("intensity", 0.0))
                              if isinstance(item, dict) else item or 0.0)
            sticks.append((two_theta, height, colors[index % len(colors)]))
    return sticks


def plot(refine: dict, measured: dict, phases, wavelength: float, title: str, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x = refine["two_theta_deg"]
    calc = refine["calculated_intensity"]
    residual = refine["residual"]
    obs = measured["intensity"]
    fig, (ax_top, ax_bottom) = plt.subplots(
        2, 1, figsize=(11.0, 7.0), sharex=True,
        gridspec_kw={"height_ratios": [3, 1], "hspace": 0.06})
    ax_top.plot(x, obs, color="#1f6fb4", linewidth=0.8, label="измерение")
    ax_top.plot(x, calc, color="#c0392b", linewidth=1.1, label="суммарный расчёт")
    for two_theta, height, color in stick_positions(phases, wavelength,
                                                   measured["two_theta_range_deg"][1]):
        ax_top.plot([two_theta, two_theta], [0.0, max(height, 1.0) * 0.9],
                    color=color, linewidth=0.7, alpha=0.8)
    ax_top.set_ylabel("интенсивность, counts")
    ax_top.set_title(title)
    ax_top.legend(loc="upper right", fontsize=9)
    ax_top.grid(alpha=0.25)

    ax_bottom.plot(x, residual, color="#7a4fa3", linewidth=0.8,
                   label="остаток Iнабл − Iрасч")
    ax_bottom.axhline(0.0, color="#444444", linewidth=0.8, linestyle="--",
                       label="нулевая линия")
    ax_bottom.set_xlabel("2θ, °")
    ax_bottom.set_ylabel("ΔI, counts")
    ax_bottom.legend(loc="upper right", fontsize=9)
    ax_bottom.grid(alpha=0.25)
    fig.savefig(path, dpi=140)
    plt.close(fig)


def phase_rows(refine: dict) -> list[dict]:
    """Строки по фазам: источник ячейки, уточняемые параметры, статусы."""
    rows = []
    for cell in refine.get("cells", []) or []:
        details = cell.get("cell_parameter_details") or []
        refined = [item["name"] for item in details if item.get("status") == "refined"]
        fixed = [item["name"] for item in details if item.get("status") == "fixed"]
        unstable = [item["name"] for item in details if item.get("status") == "unstable"]
        rows.append({
            "phase_id": cell.get("phase_id"),
            "cell_status": cell.get("status"),
            "n_reflections": cell.get("n_reflections"),
            "n_refined_parameters": cell.get("n_refined_parameters"),
            "refined_parameters": refined,
            "fixed_parameters": fixed,
            "unstable_parameters": unstable,
            "a": cell.get("a"), "b": cell.get("b"), "c": cell.get("c"),
            "alpha": cell.get("alpha"), "beta": cell.get("beta"),
            "gamma": cell.get("gamma"),
            "parameters": details,
        })
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=str(ROOT / "build" / "core" / "xrd-core"))
    parser.add_argument("--mdi", default=None)
    args = parser.parse_args()

    binary = Path(args.binary).resolve()
    if not binary.is_file():
        print(f"не найден исполняемый файл ядра: {binary}", file=sys.stderr)
        return 2
    mdi = Path(args.mdi) if args.mdi else next(
        (ROOT / "data" / "measurements").glob("*.mdi"), None)
    if mdi is None:
        print("в data/measurements нет файла .mdi", file=sys.stderr)
        return 2
    OUT.mkdir(parents=True, exist_ok=True)

    profile = run_core(binary, ["profile", "--input", str(mdi)], OUT / "profile.json")
    sequence = json.loads((SEQ / "sequential_search_mono.json").read_text(encoding="utf-8"))
    phases = sequence.get("active_phases", [])
    phases_path = OUT / "phases.json"
    phases_path.write_text(json.dumps(
        {"phases": [{"phase_id": p["phase_id"], "name": p.get("name", p["phase_id"]),
                      "source": p.get("source", ""), "system": p.get("system", "cubic"),
                      "cell": p["cell"], "hkl": p["hkl"],
                      "reference_intensities": p.get("reference_intensities", [])}
                     for p in phases]}, ensure_ascii=False, indent=1), encoding="utf-8")

    runs = {}
    for label, extra, refine_cell in (
            ("mono_fixed", [], False),
            ("mono_refined_cell", ["--refine-cell"], True),
            ("doublet_fixed", ["--doublet"], False),
            ("doublet_refined_cell", ["--doublet", "--refine-cell"], True)):
        arguments = ["refine", "--input", str(mdi), "--phases", str(phases_path),
                     "--method", "le_bail", "--weights", "unit"] + extra
        runs[label] = run_core(binary, arguments, OUT / f"refine_{label}.json")

    summary = {
        "schema": "xrdtoolkit/srw-n5-acceptance/2",
        "measurement": {
            "path": str(mdi.relative_to(ROOT)),
            "n_points": profile["n_points"],
            "two_theta_range_deg": profile["two_theta_range_deg"],
            "step_deg": profile["step_deg"],
            "wavelength_from_header": profile["wavelength"]["components"][0]["wavelength_A"],
            "sigma": profile["sigma"],
            "sigma_reason": profile["sigma_reason"],
            "tail": profile["tail"],
        },
        "phase_selection": {
            "active_phase_ids": sequence.get("active_phase_ids"),
            "steps": sequence.get("steps"),
            "note": "кандидат выбран по улучшению Rwp при совместной пробной "
                    "подгонке, а не по имени файла",
        },
        "runs": {},
    }
    for label, data in runs.items():
        metrics = data.get("metrics", {})
        optimizer = data.get("optimizer", {}) or {}
        summary["runs"][label] = {
            "spectrum": data.get("spectrum"),
            "weights_scheme": data.get("weights_scheme"),
            "weights_scheme_label": data.get("weights_scheme_label"),
            "metrics": metrics,
            "metrics_reasons": data.get("metrics_reasons"),
            "optimizer": optimizer,
            "n_observations": data.get("n_observations"),
            "n_independent_parameters": data.get("n_independent_parameters"),
            "phases": phase_rows(data),
            "quantification": data.get("quantification"),
        }
    (OUT / "srw_n5_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    # Окончания строк — LF (правило репозитория .gitattributes).
    with (OUT / "srw_n5_summary.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["прогон", "показатель", "значение", "примечание"])
        for label, data in summary["runs"].items():
            metrics = data["metrics"]
            reasons = data.get("metrics_reasons") or {}
            for key in ("Rp", "Rwp", "SSE", "RMSE", "weighted_SSE", "Rexp", "GOF",
                        "chi2", "chi2_red", "n_observations", "n_independent_parameters"):
                writer.writerow([label, key, metrics.get(key, ""), reasons.get(key, "")])
            writer.writerow([label, "weights_scheme_label", data.get("weights_scheme_label", ""), ""])
            optimizer = data.get("optimizer") or {}
            writer.writerow([label, "optimizer.status", optimizer.get("status", ""),
                             optimizer.get("stop_reason", "")])
            writer.writerow([label, "optimizer.n_iterations", optimizer.get("n_iterations", ""),
                             "итераций оптимизатора"])
            writer.writerow([label, "optimizer.n_function_evals",
                             optimizer.get("n_function_evals", ""), "вычислений целевой функции"])
            for phase in data["phases"]:
                writer.writerow([
                    label, "ячейка " + str(phase["phase_id"]),
                    "a={:.5f} b={:.5f} c={:.5f}".format(phase["a"], phase["b"], phase["c"]),
                    "статус решётки: {}; уточнено параметров: {}; отражений: {}; "
                    "уточнялись: {}; зафиксированы симметрией: {}".format(
                        phase["cell_status"], phase["n_refined_parameters"],
                        phase["n_reflections"], ",".join(phase["refined_parameters"]) or "—",
                        ",".join(phase["fixed_parameters"]) or "—")])

    plot(runs["mono_refined_cell"], profile, phases, 1.54184,
         "SrW N5 — монохроматический Kα 1,54184 Å, решётки уточнены по измерению",
         OUT / "srw_n5_mono_profile_residual.png")
    plot(runs["doublet_refined_cell"], profile, phases, 1.54184,
         "SrW N5 — дублет Cu Kα1/Kα2, решётки уточнены по измерению",
         OUT / "srw_n5_doublet_profile_residual.png")

    for label in runs:
        print(f"{label}: Rwp={runs[label]['metrics'].get('Rwp'):.6f}")
    print("готово:", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
