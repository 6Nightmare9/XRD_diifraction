#!/usr/bin/env python3
"""Проверка кандидатов на известные ошибки старой версии xrdtoolkit.

Каждый кандидат проверяется реальным запуском; результат пишется в
baseline/known_issues_data.json и печатается в консоль (на русском).

Кандидаты:
  (a) локализованная причина остановки уточнения не совпадает с сообщением scipy;
  (b) конвертер POW COD пишет относительные интенсивности (I/Ic внутри фазы)
      в колонку rir;
  (c) для файлов без столбца σ статистические величины недоступны корректно
      (с причиной, а не с подставленным числом);
  (d) прочие расхождения: fit.csv ↔ refinement.json/analysis.json,
      phases.csv ↔ candidates.json.

Запускать из корня проекта:  .venv/bin/python baseline/scripts/04_check_known_issues.py
"""

from __future__ import annotations

import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

BASELINE = ROOT / "baseline"
RUNS = BASELINE / "runs"
PROBES = BASELINE / "probes"
OUT_JSON = BASELINE / "known_issues_data.json"

EXAMPLES = ["demo_mix_70_30", "demo_single_nacl", "demo_mixed_amorphous"]


def sample_dir(base: Path) -> Path:
    """Каталог результатов одного образца (внутри — единственный подкаталог)."""
    return next(p for p in base.iterdir() if p.is_dir())


def rel(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def run(cmd: list[str], log: Path) -> dict:
    """Запускает команду, сохраняет вывод в log, возвращает код и текст."""
    log.parent.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True,
                          env={**os.environ})
    log.write_text(
        f"$ {' '.join(cmd)}\n\n--- stdout ---\n{proc.stdout}\n--- stderr ---\n{proc.stderr}",
        encoding="utf-8")
    return {"cmd": " ".join(cmd), "returncode": proc.returncode,
            "stdout": proc.stdout, "stderr": proc.stderr, "log": rel(log)}


# ---------------------------------------------------------------------------
# (a) локализованная причина остановки ↔ сообщение scipy
# ---------------------------------------------------------------------------

def check_a() -> dict:
    from scipy.optimize._lsq import least_squares as _lsq_mod  # noqa: F401
    from scipy.optimize._lsq.least_squares import TERMINATION_MESSAGES

    from xrdtoolkit.refine import Engine

    mapping = []
    for status in sorted(TERMINATION_MESSAGES):
        class _Fake:
            pass
        fake = _Fake()
        fake.status = status
        fake.message = TERMINATION_MESSAGES[status]
        mapping.append({
            "status": status,
            "scipy_message": TERMINATION_MESSAGES[status],
            "xrdtoolkit_stop_reason": Engine._stop_reason(fake),
        })

    runs = []
    for name in EXAMPLES:
        report = json.loads(
            (sample_dir(RUNS / name / "refine") / "refinement.json").read_text(encoding="utf-8"))
        runs.append({
            "example": name,
            "file": rel(sample_dir(RUNS / name / "refine") / "refinement.json"),
            "status": report.get("status"),
            "converged": report.get("converged"),
            "message": report.get("message"),
            "stop_reason": report.get("stop_reason"),
            "stop_reason_matches_message": report.get("stop_reason", "").endswith(
                report.get("message", "")),
        })

    # расхождение есть, если локализованная подпись и сообщение scipy
    # называют РАЗНЫЕ критерии сходимости
    def criterion(text: str, local: bool = False) -> str:
        """Ищет критерий сходимости (gtol/ftol/xtol) в тексте.

        Для локализованной подписи берётся только часть ДВОЕТОЧИЯ
        (в скобках), иначе поиск нашёл бы «ftol» из приписанного сообщения
        scipy и расхождение не было бы видно.
        """
        if local:
            text = text.split(":")[0]
        for key in ("gtol", "ftol", "xtol"):
            if key in text:
                return key
        return "не указан"

    mismatches = []
    for item in runs:
        local = criterion(item["stop_reason"], local=True)
        scipy_key = criterion(item["message"])
        if local != scipy_key:
            mismatches.append({
                "example": item["example"],
                "xrdtoolkit_criterion": local,
                "scipy_criterion": scipy_key,
                "stop_reason": item["stop_reason"],
                "message": item["message"],
            })

    table_mismatch = []
    for item in mapping:
        local = criterion(item["xrdtoolkit_stop_reason"], local=True)
        scipy_key = criterion(item["scipy_message"])
        if local != scipy_key:
            table_mismatch.append({**item,
                                   "xrdtoolkit_criterion": local,
                                   "scipy_criterion": scipy_key})

    return {
        "title": "(a) подпись причины остановки уточнения",
        "scipy_termination_messages": dict(TERMINATION_MESSAGES),
        "status_mapping": mapping,
        "runs": runs,
        "mismatches": mismatches,
        "status_table_mismatches": table_mismatch,
        "confirmed": bool(mismatches) and bool(table_mismatch),
    }


# ---------------------------------------------------------------------------
# (b) соглашения по колонке rir в конвертере POW COD
# ---------------------------------------------------------------------------

def check_b_real() -> dict:
    probes = PROBES / "powcod"
    tool = ROOT / "tools" / "build_rir_table_from_powcod.py"
    log_dir = BASELINE / "logs"

    cases = []
    for name in ("relative_only", "column_ic", "column_ic_other", "with_rir"):
        sq = probes / f"{name}.sq"
        out_csv = probes / f"rir_{name}.csv"
        out_json = probes / f"report_{name}.json"
        info = run([sys.executable, str(tool), "--input", str(sq),
                    "--out", str(out_csv), "--report", str(out_json)],
                   log_dir / f"powcod_{name}.log")
        rows = list(csv.DictReader(out_csv.open(encoding="utf-8"))) if out_csv.exists() else []
        cases.append({
            "fixture": rel(sq),
            "table": list(csv.reader(sq.open(encoding="utf-8"))) if False else None,
            "returncode": info["returncode"],
            "stdout": info["stdout"].strip(),
            "log": info["log"],
            "result_rows": rows,
            "rir": rows[0]["rir"] if rows else None,
            "rir_source": rows[0]["rir_source"] if rows else None,
            "note": rows[0]["note"] if rows else None,
        })

    # состояние поставленной базы
    sample_db = ROOT / "data" / "reference_db_cod_sample.csv"
    db_rows = list(csv.DictReader(sample_db.open(encoding="utf-8")))
    per_phase = {}
    for row in db_rows:
        entry = per_phase.setdefault(row["phase_id"], {
            "rir": row.get("rir"), "rir_source": row.get("rir_source"),
            "max_relative_intensity": None, "n": 0})
        entry["n"] += 1
        try:
            value = float(row["relative_intensity"])
        except (TypeError, ValueError):
            continue
        if entry["max_relative_intensity"] is None or value > entry["max_relative_intensity"]:
            entry["max_relative_intensity"] = value

    # вторая сборка той же базы — с внешней таблицей rir из колонки "Ic"
    cod_tool = ROOT / "tools" / "build_reference_db_from_cod.py"
    db_with_ic = PROBES / "cod_out" / "db_with_ic_other.csv"
    db_structure = PROBES / "cod_out" / "db_structure.csv"
    chain = {}
    if db_with_ic.exists() and db_structure.exists():
        def read_rir(path: Path, phase: str):
            for row in csv.DictReader(path.open(encoding="utf-8")):
                if row["phase_id"] == phase:
                    return {"rir": row["rir"], "rir_source": row["rir_source"],
                            "note": row["note"]}
            return None
        chain = {
            "with_external_ic_table": read_rir(db_with_ic, "COD-1000041"),
            "structure_only": read_rir(db_structure, "COD-1000041"),
        }
        chain["log"] = rel(log_dir / "cod_build_with_ic.log")

    # в поставляемой базе rir не совпадает с относительными интенсивностями
    mixing_in_shipped = [
        {"phase_id": pid, "rir": e["rir"], "max_relative_intensity": e["max_relative_intensity"]}
        for pid, e in per_phase.items()
        if e["rir"] and e["max_relative_intensity"] is not None
        and abs(float(e["rir"]) - e["max_relative_intensity"]) < 1e-9
        and pid != "COD-1000017"
    ]

    return {
        "title": "(b) соглашения по колонке rir (POW COD)",
        "cases": cases,
        "shipped_sample_db": {
            "file": rel(sample_db),
            "rows": len(db_rows),
            "per_phase": per_phase,
            "phases_where_rir_equals_max_relative_intensity": mixing_in_shipped,
        },
        "downstream_chain": chain,
        "confirmed": bool(mixing_in_shipped) or any(
            c["rir_source"] == "powcod" and c["rir"] == "100" for c in cases),
    }


# ---------------------------------------------------------------------------
# (c) файлы без столбца σ
# ---------------------------------------------------------------------------

def check_c() -> dict:
    work = PROBES / "nosigma_run"
    log_dir = BASELINE / "logs"
    info = {}
    profile_header = None
    if work.exists():
        profile = next((work / "pre").glob("*/profile.csv"))
        profile_header = profile.read_text(encoding="utf-8").splitlines()[0].split(",")
        report = json.loads(
            (sample_dir(work / "refine") / "refinement.json").read_text(encoding="utf-8"))
        factors = report["r_factors"]
        info = {
            "input": report["input"],
            "r_factors": factors,
            "statistical_values_are_null": all(
                factors.get(key) is None for key in ("chi2", "chi2_red", "Rexp", "GOF")),
            "reasons_present": bool(factors.get("chi2_reason")) and bool(factors.get("unavailable_reason")),
        }
    return {
        "title": "(c) данные без столбца σ",
        "profile_header": profile_header,
        "detail": info,
        "confirmed": bool(info) and not info.get("statistical_values_are_null"),
    }


# ---------------------------------------------------------------------------
# (d) сверка fit.csv ↔ refinement.json/analysis.json, phases.csv ↔ candidates.json
# ---------------------------------------------------------------------------

def read_csv_rows(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def check_d() -> dict:
    out = []
    for name in EXAMPLES:
        refine_dir = sample_dir(RUNS / name / "refine")
        pre_dir = sample_dir(RUNS / name / "pre")
        final_dir = sample_dir(RUNS / name / "an_final")
        ident_dir = sample_dir(RUNS / name / "an_identify")

        report = json.loads((refine_dir / "refinement.json").read_text(encoding="utf-8"))
        final = json.loads((final_dir / "analysis.json").read_text(encoding="utf-8"))
        candidates = json.loads((ident_dir / "candidates.json").read_text(encoding="utf-8"))

        fit = read_csv_rows(refine_dir / "fit.csv")
        pre_profile = read_csv_rows(pre_dir / "profile.csv")
        iterations = read_csv_rows(refine_dir / "iterations.csv")
        reflections = read_csv_rows(refine_dir / "reflections.csv")
        phases_csv = read_csv_rows(final_dir / "phases.csv")
        matched = read_csv_rows(final_dir / "matched_lines.csv")

        # --- fit.csv: арифметика и масштаб ---
        residual_ok = True
        max_residual_err = 0.0
        max_residual_rel = 0.0
        for row in fit:
            obs = float(row["intensity_observed"])
            calc = float(row["intensity_calculated"])
            res = float(row["residual"])
            err = abs((obs - calc) - res)
            rel = err / max(1.0, abs(obs), abs(calc))
            max_residual_err = max(max_residual_err, err)
            max_residual_rel = max(max_residual_rel, rel)
            if rel > 1e-5:
                residual_ok = False

        # Rp из fit.csv в двух масштабах
        num = 0.0
        den_observed = 0.0
        den_with_bg = 0.0
        for row, prow in zip(fit, pre_profile):
            num += abs(float(row["residual"]))
            den_observed += abs(float(row["intensity_observed"]))
            den_with_bg += abs(float(prow["intensity_raw"]))
        rp_from_fit_observed = num / den_observed if den_observed else float("nan")
        rp_from_fit_raw = num / den_with_bg if den_with_bg else float("nan")
        rp_reported = report["r_factors"]["Rp"]

        # Rwp: веса 1/(σ·g)², где g = noise_gain; знаменатель — в шкале
        # исходного сигнала (интенсивность сглаженная + фон этапа preprocess)
        noise_gain = report.get("input", {}).get("noise_gain", 1.0)
        num_w = 0.0
        den_w = 0.0
        rwp_reconstructed = None
        for row, prow in zip(fit, pre_profile):
            sigma = float(prow["intensity_sigma"]) * noise_gain
            weight = 1.0 / (sigma ** 2)
            y_obs = float(prow["intensity_detection"]) + float(prow["background"])
            num_w += weight * float(row["residual"]) ** 2
            den_w += weight * y_obs ** 2
        if den_w > 0:
            rwp_reconstructed = math.sqrt(num_w / den_w)
        rwp_reported = report["r_factors"]["Rwp"]

        # --- итерации ---
        iterations_ok = len(iterations) == report["n_iterations"]

        # --- отражения ---
        reflections_ok = len(reflections) == len(report.get("reflections", []))

        # --- phases.csv ↔ candidates.json ---
        cand = {c["phase_id"]: c for c in candidates["candidates"]}
        phase_rows = {p["phase_id"]: p for p in phases_csv}
        same_set = set(cand) == set(phase_rows)
        score_diffs = []
        cell_diffs = []
        for pid, crow in phase_rows.items():
            if pid not in cand:
                continue
            if abs(float(crow["score"]) - float(cand[pid]["score"])) > 1e-3:
                score_diffs.append({"phase_id": pid,
                                    "phases_csv": crow["score"],
                                    "candidates_json": cand[pid]["score"]})
            # ячейка: в candidates.json — эталонная, в phases.csv — уточнённая
            ref_a = cand[pid]["cell"]["a"]
            final_a = next((p["cell"]["a"] for p in final["phases"]
                             if p["phase_id"] == pid), None)
            ref_cell = report.get("phases", [])
            cell_diffs.append({
                "phase_id": pid,
                "a_reference_candidates": ref_a,
                "a_refined_refinement_json": next(
                    (p["cell"]["a"] for p in ref_cell if p["phase_id"] == pid), None),
                "a_refined_analysis_json": final_a,
                "a_phases_csv": float(crow["a"]) if crow["a"] else None,
            })

        # --- analysis.json ↔ refinement.json: ячейки и доли ---
        quant_ok = True
        quant_detail = []
        for phase in final.get("phases", []):
            quant = phase.get("quantification", {})
            quant_detail.append({
                "phase_id": phase["phase_id"],
                "w_percent": quant.get("w_percent"),
                "status": quant.get("status"),
                "method": quant.get("method"),
                "rir": quant.get("rir"),
            })
            if quant.get("status") == "ok" and quant.get("w_percent") is None:
                quant_ok = False
        total_w = sum(q["w_percent"] for q in quant_detail
                      if q["w_percent"] is not None)
        if quant_detail and abs(total_w - 100.0) > 1e-3:
            quant_ok = False

        # --- matched_lines.csv ↔ analysis.json ---
        matched_count_ok = len(matched) > 0

        out.append({
            "example": name,
            "fit_rows": len(fit),
            "n_observations_reported": report["n_observations"],
            "fit_rows_match_n_observations": len(fit) == report["n_observations"],
            "residual_arithmetic_ok": residual_ok,
            "max_residual_error": max_residual_err,
            "max_residual_relative_error": max_residual_rel,
            "Rp_reported": rp_reported,
            "Rp_from_fit_csv_observed_scale": rp_from_fit_observed,
            "Rp_from_fit_csv_raw_scale": rp_from_fit_raw,
            "Rp_relative_difference_observed": abs(rp_from_fit_observed - rp_reported) / rp_reported,
            "Rp_relative_difference_raw": abs(rp_from_fit_raw - rp_reported) / rp_reported,
            "Rwp_reported": rwp_reported,
            "Rwp_reconstructed_from_fit_and_profile": rwp_reconstructed,
            "Rwp_relative_difference": (
                abs(rwp_reconstructed - rwp_reported) / rwp_reported
                if rwp_reconstructed is not None else None),
            "noise_gain": noise_gain,
            "iterations_csv_rows": len(iterations),
            "n_iterations_reported": report["n_iterations"],
            "iterations_ok": iterations_ok,
            "reflections_csv_rows": len(reflections),
            "reflections_in_json": len(report.get("reflections", [])),
            "reflections_ok": reflections_ok,
            "phase_sets_equal": same_set,
            "score_differences": score_diffs,
            "cell_comparison": cell_diffs,
            "quantification": quant_detail,
            "quantification_sums_to_100": quant_ok,
            "matched_lines_rows": len(matched),
            "matched_lines_present": matched_count_ok,
        })
    return {"title": "(d) сверка отчётных файлов", "examples": out}


def main() -> int:
    result = {
        "created_utc": subprocess.run(
            ["date", "-u", "+%Y-%m-%dT%H:%M:%SZ"],
            capture_output=True, text=True).stdout.strip(),
        "a_stop_reason": check_a(),
        "b_rir_convention": check_b_real(),
        "c_without_sigma": check_c(),
        "d_cross_checks": check_d(),
    }
    OUT_JSON.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")

    print("=" * 78)
    print("(a) подпись причины остановки уточнения")
    for item in result["a_stop_reason"]["status_mapping"]:
        mark = "  <-- НЕСОВПАДЕНИЕ" if item["status"] in {
            m["status"] for m in result["a_stop_reason"]["status_table_mismatches"]} else ""
        print(f"  status={item['status']}: scipy: {item['scipy_message']!r}")
        print(f"                xrdtoolkit: {item['xrdtoolkit_stop_reason']!r}{mark}")
    print()
    for run_item in result["a_stop_reason"]["runs"]:
        print(f"  {run_item['example']}:")
        print(f"     message     : {run_item['message']}")
        print(f"     stop_reason : {run_item['stop_reason']}")
    print(f"  ПОДТВЕРЖДЕНО: {result['a_stop_reason']['confirmed']}")

    print("=" * 78)
    print("(b) соглашения по колонке rir")
    for case in result["b_rir_convention"]["cases"]:
        print(f"  {case['fixture']}: rir={case['rir']!r} rir_source={case['rir_source']!r}")
        print(f"     примечание: {case['note']}")
    print(f"  поставляемая база data/reference_db_cod_sample.csv: "
          f"rir_source={sorted({p['rir_source'] for p in result['b_rir_convention']['shipped_sample_db']['per_phase'].values()})}")
    print(f"  ПОДТВЕРЖДЕНО (частично): {result['b_rir_convention']['confirmed']}")

    print("=" * 78)
    print("(c) данные без столбца σ")
    info = result["c_without_sigma"]["detail"]
    print(f"  profile.csv: {result['c_without_sigma']['profile_header']}")
    print(f"  статистические величины null: {info.get('statistical_values_are_null')}")
    print(f"  причины указаны: {info.get('reasons_present')}")
    print(f"  chi2_reason: {info.get('r_factors', {}).get('chi2_reason')}")
    print(f"  unavailable_reason: {info.get('r_factors', {}).get('unavailable_reason')}")
    print(f"  ПОДТВЕРЖДЕНО (как дефект): {result['c_without_sigma']['confirmed']}")

    print("=" * 78)
    print("(d) сверка отчётных файлов")
    for item in result["d_cross_checks"]["examples"]:
        print(f"  {item['example']}:")
        print(f"     строк fit.csv={item['fit_rows']} (в отчёте N={item['n_observations_reported']}) "
              f"-> {'ок' if item['fit_rows_match_n_observations'] else 'РАСХОЖДЕНИЕ'}")
        print(f"     residual = observed - calculated: "
              f"{'ок' if item['residual_arithmetic_ok'] else 'РАСХОЖДЕНИЕ'} "
              f"(макс. ошибка {item['max_residual_error']:.3e})")
        print(f"     Rp в отчёте={item['Rp_reported']:.8f}")
        print(f"     Rp из fit.csv (масштаб наблюдённого)={item['Rp_from_fit_csv_observed_scale']:.8f} "
              f"(отн. расхождение {item['Rp_relative_difference_observed']*100:.2f} %)")
        print(f"     Rp из fit.csv (масштаб исходного)={item['Rp_from_fit_csv_raw_scale']:.8f} "
              f"(отн. расхождение {item['Rp_relative_difference_raw']*100:.2f} %)")
        print(f"     Rwp в отчёте={item['Rwp_reported']:.8f}, восстановленный из fit.csv+profile.csv="
              f"{item['Rwp_reconstructed_from_fit_and_profile']:.8f} "
              f"(отн. расхождение {item['Rwp_relative_difference']*100:.4f} %)" if
              item['Rwp_reconstructed_from_fit_and_profile'] is not None else "     Rwp: н/д")
        print(f"     итерации: строк {item['iterations_csv_rows']} vs в отчёте {item['n_iterations_reported']} "
              f"-> {'ок' if item['iterations_ok'] else 'РАСХОЖДЕНИЕ'}")
        print(f"     отражения: строк {item['reflections_csv_rows']} vs в JSON {item['reflections_in_json']} "
              f"-> {'ок' if item['reflections_ok'] else 'РАСХОЖДЕНИЕ'}")
        print(f"     набор фаз phases.csv ↔ candidates.json: {'совпадает' if item['phase_sets_equal'] else 'РАСХОЖДЕНИЕ'}")
        print(f"     расхождения score: {item['score_differences'] or 'нет'}")
        print(f"     доли фаз: {item['quantification']}")
        print(f"     сумма долей = 100 %: {'ок' if item['quantification_sums_to_100'] else 'НЕТ'}")
        for cell in item["cell_comparison"]:
            print(f"       ячейка {cell['phase_id']}: эталон a={cell['a_reference_candidates']}, "
                  f"уточнено a={cell['a_refined_refinement_json']} / {cell['a_refined_analysis_json']} / "
                  f"phases.csv {cell['a_phases_csv']}")

    print("=" * 78)
    print(f"Машинно-читаемый отчёт: {rel(OUT_JSON)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
