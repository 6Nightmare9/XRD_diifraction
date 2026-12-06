#!/usr/bin/env python3
"""Сравнительная таблица по SrW N5: решение «до» и «после» правки ранжирования.

Скрипт читает два отчёта команды xrd-core rank для ОДНОГО и того же шага
последовательного подбора (оценка второй фазы при активном наборе из первой
фазы):

  * «до»    — архивный ночной прогон (acceptance/lattice/srw_search/steps);
  * «после» — прогон с исправленным ядром (acceptance/ranking_fix/...).

Для COD-1526955 и COD-1011082 выводятся: решение, Rwp активной и совместной
моделей, улучшение в процентных пунктах, число совпавших hkl, число РАЗНЫХ
новых экспериментальных пиков и их наблюдаемые 2θ, а для спорных совпадений —
hkl, уточнённый 2θ, отклонение и конкурирующая активная фаза.

Запуск:
    python3 acceptance/ranking_fix/make_srw_comparison.py
"""

from __future__ import annotations

import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OLD_RANK = os.path.join(ROOT, "acceptance", "ranking_fix", "srw_mono_before",
                        "steps", "rank_step1.json")
ARCHIVE_RANK = os.path.join(ROOT, "acceptance", "lattice", "srw_search", "steps",
                          "rank_step1.json")
NEW_RANK = os.path.join(ROOT, "acceptance", "ranking_fix", "srw_mono", "steps",
                        "rank_step1.json")
DOUBLET_RANK = os.path.join(ROOT, "acceptance", "ranking_fix",
                             "srw_doublet_refine_cell", "steps", "rank_step1.json")
OUT_MD = os.path.join(ROOT, "acceptance", "ranking_fix", "srw_comparison.md")
OUT_JSON = os.path.join(ROOT, "acceptance", "ranking_fix", "srw_line_matches.json")

FOCUS = ("COD-1526955", "COD-1011082")


def load(path):
    if not os.path.exists(path):
        return {}
    with open(path, encoding="utf-8") as stream:
        return json.load(stream)


def candidate(report, phase_id):
    for item in report.get("candidates") or []:
        if item.get("phase_id") == phase_id:
            return item
    return {}


def counters(item):
    """Счётчики карточки кандидата (с учётом старых имён)."""
    trial = item.get("trial") or {}
    return {
        "n_matched": trial.get("n_matched"),
        "n_matched_reflections": trial.get("n_matched_reflections",
                                           trial.get("n_matched")),
        "n_matched_peaks": trial.get("n_matched_peaks"),
        "n_exclusive": trial.get("n_exclusive"),
        "n_newly_explained": trial.get("n_newly_explained"),
        "rwp_before": trial.get("rwp_before"),
        "rwp_after": trial.get("rwp_after"),
        "delta_rwp_percent_points": trial.get("delta_rwp_percent_points"),
    }


def distinct_new_peaks(item):
    """Пики, впервые объяснённые кандидатом, с их наблюдаемым 2θ.

    Новый формат: флаг exclusive и идентификатор пика (observed_peak_index) —
    дедупликация по индексу пика в измерении; в список попадают только
    независимые свидетельства.
    Старый формат: флага нет, поэтому доступны только пары «несколько hkl на
    один пик» — именно такие пики давали старому счётчику голоса.
    """
    matched = item.get("matched_ref") or []
    if not matched:
        return []
    if "exclusive" in matched[0]:
        seen = {}
        for line in matched:
            if not line.get("exclusive"):
                continue
            key = line.get("observed_peak_index")
            if key is None:
                key = round(line.get("observed_two_theta_deg", 0.0), 6)
            if key in seen:
                continue
            seen[key] = {
                "observed_peak_index": line.get("observed_peak_index"),
                "observed_two_theta_deg": line.get("observed_two_theta_deg"),
                "lines": [],
            }
            seen[key]["lines"].append(line)
        return list(seen.values())
    by_peak = {}
    for line in matched:
        key = round(line.get("observed_two_theta_deg", 0.0), 6)
        by_peak.setdefault(key, []).append(line)
    return [{"observed_peak_index": None,
             "observed_two_theta_deg": key,
             "lines": lines}
            for key, lines in by_peak.items() if len(lines) > 1]


def describe(item):
    """Краткая сводка по кандидату для таблицы."""
    if not item:
        return {}
    lines = []
    for peak in distinct_new_peaks(item):
        hkls = []
        for line in peak["lines"]:
            hkls.append({
                "hkl": line.get("hkl"),
                "two_theta_deg": line.get("two_theta_deg"),
                "deviation_deg": line.get("deviation_deg"),
                "reflection_id": line.get("reflection_id"),
                "group_id": line.get("group_id"),
                "observed_peak_index": line.get("observed_peak_index"),
                "exclusive": line.get("exclusive"),
                "overlap": line.get("overlap"),
                "redistributed": line.get("redistributed"),
            })
        lines.append({
            "observed_peak_index": peak.get("observed_peak_index"),
            "observed_two_theta_deg": peak.get("observed_two_theta_deg"),
            "n_lines": len(hkls),
            "lines": hkls,
        })
    return {
        "phase_id": item.get("phase_id"),
        "name": item.get("name"),
        "decision": item.get("decision"),
        "decision_reason": item.get("decision_reason"),
        "counters": counters(item),
        "distinct_new_peaks": lines,
    }


def fmt(value, digits=6):
    if value is None:
        return "—"
    if isinstance(value, float):
        return ("%%.%df" % digits) % value
    return str(value)


def archive_agreement(archive, phase_id):
    """Сверка с архивным ночным прогоном: те же решения и те же Rwp.

    Архивный прогон сделан на другой машине, поэтому сверка показывает, что
    среда воспроизводит ночные числа, а различие «до/после» — не следствие
    другого окружения.
    """
    old_item = candidate(archive, phase_id)
    if not old_item:
        return None
    return {
        "decision": old_item.get("decision"),
        "rwp_before": counters(old_item)["rwp_before"],
        "rwp_after": counters(old_item)["rwp_after"],
        "n_exclusive": counters(old_item)["n_exclusive"],
        "n_newly_explained": counters(old_item)["n_newly_explained"],
    }


def main():
    old = load(OLD_RANK)
    new = load(NEW_RANK)
    doublet = load(DOUBLET_RANK)
    archive = load(ARCHIVE_RANK)

    rows = []
    payload = {
        "measurement": "data/measurements/SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi",
        "step": "оценка второй фазы при активном наборе из первой фазы (rank_step1)",
        "before_source": os.path.relpath(OLD_RANK, ROOT),
        "before_archive_source": os.path.relpath(ARCHIVE_RANK, ROOT),
        "after_source": os.path.relpath(NEW_RANK, ROOT),
        "doublet_source": os.path.relpath(DOUBLET_RANK, ROOT) if doublet else None,
        "phases": {},
    }
    for phase_id in FOCUS:
        old_item = candidate(old, phase_id)
        new_item = candidate(new, phase_id)
        payload["phases"][phase_id] = {
            "before": describe(old_item),
            "after": describe(new_item),
            "doublet_refine_cell": describe(candidate(doublet, phase_id)),
        }
        payload["phases"][phase_id]["before_archive"] = archive_agreement(
            archive, phase_id)
        rows.append((phase_id, old_item, new_item, candidate(doublet, phase_id)))

    lines = []
    lines.append("# SrW N5: вторая фаза — решение до и после правки ранжирования")
    lines.append("")
    lines.append("Измерение: data/measurements/SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi")
    lines.append("Шаг: оценка второй фазы при активном наборе из первой фазы (rank_step1).")
    lines.append("Rwp — доля (безразмерная величина); улучшение — в процентных пунктах (п.п.).")
    lines.append("")
    for phase_id, old_item, new_item, doublet_item in rows:
        title = (new_item or old_item).get("name", "—")
        lines.append("## %s (%s)" % (phase_id, title))
        lines.append("")
        lines.append("| Величина | ДО (ночной прогон) | ПОСЛЕ (исправленное ядро) |")
        lines.append("|---|---|---|")
        old_c = counters(old_item)
        new_c = counters(new_item)
        lines.append("| Решение | %s | %s |" % (old_item.get("decision"),
                                                 new_item.get("decision")))
        lines.append("| Rwp активной модели (до) | %s | %s |" % (
            fmt(old_c["rwp_before"]), fmt(new_c["rwp_before"])))
        lines.append("| Rwp совместной модели (после) | %s | %s |" % (
            fmt(old_c["rwp_after"]), fmt(new_c["rwp_after"])))
        lines.append("| Улучшение, п.п. | %s | %s |" % (
            fmt(old_c["delta_rwp_percent_points"], 3),
            fmt(new_c["delta_rwp_percent_points"], 3)))
        lines.append("| Совпавших теоретических отражений | %s | %s |" % (
            fmt(old_c["n_matched_reflections"]), fmt(new_c["n_matched_reflections"])))
        lines.append("| РАЗНЫХ пиков образца, сопоставленных с кандидатом | — | %s |"
                     % fmt(new_c["n_matched_peaks"]))
        lines.append("| Независимых свидетельств (разных новых пиков) | %s | %s |" % (
            fmt(old_c["n_newly_explained"]), fmt(new_c["n_newly_explained"])))
        lines.append("| Причина решения | %s | %s |" % (
            (old_item.get("decision_reason") or "—").replace("|", "/"),
            (new_item.get("decision_reason") or "—").replace("|", "/")))
        lines.append("")
        lines.append("### Спорные совпадения (пики, впервые объяснённые кандидатом)")
        lines.append("")
        exclusive_after = set()
        for peak in describe(new_item).get("distinct_new_peaks", []):
            exclusive_after.add(round(peak["observed_two_theta_deg"] or 0.0, 6))
        for label, item in (("ДО", old_item), ("ПОСЛЕ", new_item),
                            ("ДУБЛЕТ + уточняемые ячейки", doublet_item)):
            peaks = describe(item).get("distinct_new_peaks") if item else []
            if not peaks:
                continue
            lines.append("**%s**" % label)
            lines.append("")
            lines.append("| Наблюдаемый 2θ, ° | hkl | Расчётный 2θ, ° | Отклонение, ° | Идентификатор пика | Роль |")
            lines.append("|---|---|---|---|---|---|")
            for peak in peaks:
                role = ("независимое свидетельство"
                        if label != "ДО"
                        else ("старое «уникальное совпадение» — НОВЫЙ пик"
                              if round(peak["observed_two_theta_deg"] or 0.0, 6)
                              in exclusive_after else "перекрытие: пик объясняет и активная фаза"))
                for entry in peak["lines"]:
                    lines.append("| %s | %s | %s | %s | %s | %s |" % (
                        fmt(peak["observed_two_theta_deg"], 3),
                        "/".join(str(v) for v in (entry["hkl"] or [])),
                        fmt(entry["two_theta_deg"], 4),
                        fmt(entry["deviation_deg"], 4),
                        fmt(entry["observed_peak_index"]), role))
            lines.append("")

    # --- отдельная сводка по конфигурации «дублет + уточняемые ячейки» ---
    lines.append("## Конфигурация «дублет Cu Kα1/Kα2 + уточняемые ячейки»")
    lines.append("")
    lines.append("Тот же шаг (rank_step1), но с дублетом излучения и уточняемыми "
                 "ячейками фаз.")
    lines.append("")
    lines.append("| Фаза | Решение ДО | Решение ПОСЛЕ | Rwp активной | Rwp совместной | "
                 "Улучшение, п.п. | Совпавших отражений | Разных пиков | "
                 "Независимых свидетельств |")
    lines.append("|---|---|---|---|---|---|---|---|---|")
    for phase_id, old_item, new_item, doublet_item in rows:
        d_c = counters(doublet_item)
        lines.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            phase_id,
            (old_item.get("decision") if old_item else "—"),
            (new_item.get("decision") if new_item else "—"),
            fmt(d_c["rwp_before"]), fmt(d_c["rwp_after"]),
            fmt(d_c["delta_rwp_percent_points"], 3),
            fmt(d_c["n_matched_reflections"]), fmt(d_c["n_matched_peaks"]),
            fmt(d_c["n_newly_explained"])))
    lines.append("")

    with open(OUT_MD, "w", encoding="utf-8") as stream:
        stream.write("\n".join(lines) + "\n")
    with open(OUT_JSON, "w", encoding="utf-8") as stream:
        json.dump(payload, stream, ensure_ascii=False, indent=1)
    print("Записано: %s" % os.path.relpath(OUT_MD, ROOT))
    print("Записано: %s" % os.path.relpath(OUT_JSON, ROOT))


if __name__ == "__main__":
    main()
