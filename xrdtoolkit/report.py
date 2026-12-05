"""Отчёт по образцу: метрики, фазы, кандидаты и причины недоступных величин.

Отчёт собирается из файлов результата конвейера (refinement.json,
phases.csv, candidates.json) и записывается в двух форматах:

* JSON — полный отчёт по контракту (schema, created_utc, program,
  program_version, config, метрики с причинами, фазы, кандидаты и решения);
* CSV — сводка показателей (одна строка на величину).

Недоступные величины записываются как null, рядом — конкретная причина
(например, «в файле отсутствуют σ»).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from . import SCHEMA_VERSION, __version__
from .utils import utc_now_iso, write_csv

#: Столбцы сводного CSV.
SUMMARY_COLUMNS = ["item", "value", "unit", "reason"]

#: Порядок метрик в отчёте.
METRIC_ORDER = ("Rp", "Rwp", "Rexp", "GOF", "chi2", "chi2_red", "SSE", "RMSE")


def _read_json(path: Path) -> dict:
    if not path.exists():
        return {}
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return payload if isinstance(payload, dict) else {}


def _read_csv_rows(path: Path) -> list[dict]:
    if not path.exists():
        return []
    from .utils import read_csv_rows

    return read_csv_rows(path)


def _metric_rows(r_factors: dict) -> tuple[dict, dict]:
    """Метрики и причины их недоступности."""
    metrics: dict[str, Any] = {
        "Rp": r_factors.get("Rp"),
        "Rwp": r_factors.get("Rwp"),
        "Rexp": r_factors.get("Rexp"),
        "GOF": r_factors.get("GOF"),
        "chi2": r_factors.get("chi2"),
        "chi2_red": r_factors.get("chi2_red"),
        "SSE": r_factors.get("sum_of_squares"),
        "RMSE": None,
    }
    sse = r_factors.get("sum_of_squares")
    n = r_factors.get("n_observations")
    if sse is not None and n:
        try:
            metrics["RMSE"] = math.sqrt(float(sse) / float(n))
        except (TypeError, ValueError, ZeroDivisionError):
            metrics["RMSE"] = None
    reasons: dict[str, str] = {}
    unavailable = r_factors.get("unavailable_reason")
    chi2_reason = r_factors.get("chi2_reason")
    for key in ("Rexp", "GOF"):
        if metrics.get(key) is None and unavailable:
            reasons[key] = str(unavailable)
    for key in ("chi2", "chi2_red"):
        if metrics.get(key) is None and chi2_reason:
            reasons[key] = str(chi2_reason)
    return metrics, reasons


def build_sample_report(result_dir: str | Path, config: dict | None = None) -> dict:
    """Собирает отчёт по образцу из каталога результатов."""
    root = Path(result_dir)
    report: dict[str, Any] = {
        "schema": SCHEMA_VERSION,
        "kind": "report",
        "sample_id": root.name,
        "created_utc": utc_now_iso(),
        "program": "xrdtoolkit",
        "program_version": __version__,
        "config": config or {},
    }
    notes: list[str] = []

    refinement = _read_json(root / "ref" / "refinement.json")
    if refinement:
        r_factors = refinement.get("r_factors") or {}
        metrics, reasons = _metric_rows(r_factors)
        report["metrics"] = metrics
        report["metrics_reasons"] = reasons
        report["weights_scheme"] = refinement.get("weights_scheme")
        report["optimizer"] = refinement.get("optimizer") or {
            "status": refinement.get("refinement_status"),
            "n_iterations": refinement.get("n_iterations"),
            "stop_reason": refinement.get("stop_reason"),
            "message": refinement.get("message"),
            "parameters_at_bounds": refinement.get("parameters_at_bounds") or [],
        }
        report["method"] = refinement.get("method")
        report["input"] = refinement.get("input")
        report["n_observations"] = refinement.get("n_observations")
        report["n_independent_parameters"] = refinement.get("n_independent_parameters")
        report["wavelength_spectrum"] = refinement.get("wavelength_spectrum")
        report["phases_refined"] = refinement.get("phases") or []
    else:
        report["metrics"] = {key: None for key in METRIC_ORDER}
        report["metrics_reasons"] = {
            "Rp": "уточнение не выполнялось — файл ref/refinement.json не найден",
            "Rwp": "уточнение не выполнялось — файл ref/refinement.json не найден",
            "Rexp": "уточнение не выполнялось — файл ref/refinement.json не найден",
            "GOF": "уточнение не выполнялось — файл ref/refinement.json не найден",
            "chi2": "уточнение не выполнялось — файл ref/refinement.json не найден",
            "chi2_red": "уточнение не выполнялось — файл ref/refinement.json не найден",
            "SSE": "уточнение не выполнялось — файл ref/refinement.json не найден",
            "RMSE": "уточнение не выполнялось — файл ref/refinement.json не найден",
        }
        report["optimizer"] = {}
        report["phases_refined"] = []
        notes.append("уточнение не выполнялось — показатели недоступны")

    phases = _read_csv_rows(root / "an" / "phases.csv")
    if not phases:
        phases = _read_csv_rows(root / "ident" / "phases.csv")
    report["phases"] = phases
    if not phases:
        notes.append("файл phases.csv не найден — состав фаз неизвестен")

    candidates_payload = _read_json(root / "an" / "candidates.json")
    if not candidates_payload:
        candidates_payload = _read_json(root / "ident" / "candidates.json")
    ranked = _read_json(root / "candidates_ranked.json")
    decisions = {str(item.get("phase_id")): item
                 for item in (ranked.get("candidates") or [])}
    candidates: list[dict] = []
    for entry in list(candidates_payload.get("candidates") or []) + list(
            candidates_payload.get("alternatives") or []):
        phase_id = str(entry.get("phase_id") or "")
        if not phase_id:
            continue
        if any(item["phase_id"] == phase_id for item in candidates):
            continue
        decision = decisions.get(phase_id)
        candidates.append({
            "phase_id": phase_id,
            "name": entry.get("name"),
            "score": entry.get("score"),
            "n_matched": entry.get("n_matched") or len(entry.get("matched_lines") or []),
            "rir": entry.get("rir"),
            "decision": (decision or {}).get("decision"),
            "decision_reason": (decision or {}).get("decision_reason"),
            "trial": (decision or {}).get("trial"),
            "status": (decision or {}).get("status"),
            "exclusion_reason": (decision or {}).get("exclusion_reason"),
        })
    report["candidates"] = candidates
    report["candidate_engine"] = ranked.get("engine")
    report["candidate_engine_note"] = ranked.get("engine_note")
    if not ranked:
        notes.append(
            "кандидаты оценены только по score совпадения линий: оценка по "
            "пробной подгонке (ΔRwp, новые объяснённые пики) не выполнялась")

    files: list[dict] = []
    for relative, title in (
        ("pre/profile.csv", "профиль образца"),
        ("pre/peaks.csv", "найденные пики"),
        ("ref/refinement.json", "отчёт уточнения"),
        ("ref/fit.csv", "наблюдаемый, расчётный сигнал и остаток"),
        ("ref/reflections.csv", "отражения по фазам"),
        ("ref/iterations.csv", "журнал итераций уточнения"),
        ("an/phases.csv", "состав фаз"),
        ("an/matched_lines.csv", "сопоставленные линии"),
        ("an/candidates.json", "кандидаты базы эталонов"),
        ("candidates_ranked.json", "решения по кандидатам"),
        ("phases_active.json", "модель фаз образца"),
    ):
        path = root / relative
        if path.exists():
            files.append({"name": relative, "path": str(path), "title": title})
    report["files"] = files
    report["notes"] = notes
    return report


def _summary_rows(report: dict) -> list[dict]:
    """Строки сводного CSV: показатели, фазы и кандидаты."""
    rows: list[dict] = []
    metrics = report.get("metrics") or {}
    reasons = report.get("metrics_reasons") or {}
    units = {"Rp": "%", "Rwp": "%", "Rexp": "%", "GOF": "", "chi2": "",
             "chi2_red": "", "SSE": "counts^2", "RMSE": "counts"}
    for key in METRIC_ORDER:
        value = metrics.get(key)
        if value is None:
            shown = ""
        elif key in ("Rp", "Rwp", "Rexp"):
            shown = f"{float(value) * 100:.4f}"
        else:
            shown = f"{float(value):.6g}"
        rows.append({
            "item": key,
            "value": shown,
            "unit": units.get(key, ""),
            "reason": reasons.get(key) or "",
        })
    for phase in report.get("phases") or []:
        rows.append({
            "item": f"phase:{phase.get('phase_id', '')}",
            "value": phase.get("w_percent") if phase.get("w_percent") is not None else "",
            "unit": "%",
            "reason": phase.get("quant_reason") or phase.get("quant_status") or "",
        })
    for candidate in report.get("candidates") or []:
        rows.append({
            "item": f"candidate:{candidate.get('phase_id', '')}",
            "value": candidate.get("decision") or "",
            "unit": "",
            "reason": candidate.get("decision_reason") or "",
        })
    return rows


def export_sample_report(
    result_dir: str | Path,
    target_dir: str | Path | None = None,
    config: dict | None = None,
) -> dict:
    """Записывает отчёт по образцу (JSON + сводный CSV).

    Возвращает пути к записанным файлам.
    """
    root = Path(result_dir)
    target = Path(target_dir) if target_dir else root
    target.mkdir(parents=True, exist_ok=True)
    report = build_sample_report(root, config=config)
    json_path = target / f"{root.name}_report.json"
    csv_path = target / f"{root.name}_report.csv"
    json_path.write_text(json.dumps(report, ensure_ascii=False, indent=2),
                         encoding="utf-8")
    write_csv(csv_path, SUMMARY_COLUMNS, _summary_rows(report))
    return {
        "ok": True,
        "json": str(json_path),
        "csv": str(csv_path),
        "report": report,
    }
