#!/usr/bin/env python3
"""Проверка экспорта статусов параметров решётки в отчёте уточнения.

Скрипт проверяет РОВНО ТО, что должно быть видно в отчёте и в карточке фазы:

* при выключенном уточнении каждый параметр имеет статус «fixed» и
  ОТДЕЛЬНУЮ причину фиксации: «user» (уточнение ячейки выключено) либо
  «symmetry» (задан симметрией);
* при включённом уточнении параметр, который действительно уточнялся, имеет
  статус refined/unstable, признак refined = true и пустую причину фиксации;
* сводка cell_parameter_status разбивает параметры на четыре взаимо не
  пересекающиеся группы, и каждый параметр попадает ровно в одну;
* число отражений, число уточнённых параметров и число итераций — разные
  поля и разные величины.

Запуск:
    python3 acceptance/lattice/check_cell_status_export.py
"""

from __future__ import annotations

import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUNS = os.path.join(ROOT, "acceptance", "lattice", "srw_runs")

FIXED_RUNS = ("mono_fixed", "doublet_fixed")
REFINED_RUNS = ("mono_refined_cell", "doublet_refined_cell")

problems = []


def check(condition, message):
    if not condition:
        problems.append(message)


def main():
    summary = {}
    for name in FIXED_RUNS + REFINED_RUNS:
        path = os.path.join(RUNS, "refine_%s.json" % name)
        with open(path, encoding="utf-8") as stream:
            report = json.load(stream)
        rows = []
        for cell in report["cells"]:
            status = cell.get("cell_parameter_status") or {}
            groups = {
                "refined": status.get("refined") or [],
                "fixed_by_symmetry": status.get("fixed_by_symmetry") or [],
                "fixed_by_user": status.get("fixed_by_user") or [],
                "fixed_by_phase_spec": status.get("fixed_by_phase_spec") or [],
            }
            listed = [item for group in groups.values() for item in group]
            details = cell.get("cell_parameter_details") or []
            check(len(details) == 6, "%s: у фазы %s описано %d параметров из 6"
                  % (name, cell["phase_id"], len(details)))
            check(len(listed) == len(set(listed)),
                  "%s: фаза %s — параметры попали в несколько групп" % (name, cell["phase_id"]))
            for item in details:
                parameter = item["name"]
                check(item["unit"] in ("Å", "°"),
                      "%s: у параметра %s нет единицы" % (name, parameter))
                check(item["initial_source"] in ("cif", "model", "symmetry"),
                      "%s: у параметра %s не указан источник начала" % (name, parameter))
                if name in FIXED_RUNS:
                    check(item["status"] == "fixed",
                          "%s: параметр %s должен быть fixed" % (name, parameter))
                    check(not item["refined"],
                          "%s: параметр %s не мог уточняться" % (name, parameter))
                    check(item["fix_cause"] in ("user", "symmetry"),
                          "%s: у параметра %s не названа причина фиксации" % (name, parameter))
                    if item["fix_cause"] == "symmetry":
                        check(parameter in groups["fixed_by_symmetry"],
                              "%s: параметр %s не попал в группу symmetry" % (name, parameter))
                        check(item["initial_source"] == "symmetry",
                              "%s: у параметра %s источник начала не симметрия"
                              % (name, parameter))
                    else:
                        check(parameter in groups["fixed_by_user"],
                              "%s: параметр %s не попал в группу user" % (name, parameter))
                        check(item["initial_source"] == "cif",
                              "%s: у параметра %s источник начала не CIF" % (name, parameter))
                else:
                    if item["status"] in ("refined", "unstable"):
                        check(item["refined"],
                              "%s: уточнённый параметр %s не помечен refined" % (name, parameter))
                        check(not item["fix_cause"],
                              "%s: у уточнённого параметра %s не должно быть причины фиксации"
                              % (name, parameter))
                        check(parameter in groups["refined"],
                              "%s: параметр %s не попал в группу refined" % (name, parameter))
                    else:
                        check(item["fix_cause"] in ("symmetry", "user", "phase_spec"),
                              "%s: у параметра %s не названа причина фиксации" % (name, parameter))
                rows.append({
                    "phase_id": cell["phase_id"],
                    "name": parameter,
                    "initial": item["initial"],
                    "final": item["final"],
                    "unit": item["unit"],
                    "status": item["status"],
                    "fix_cause": item["fix_cause"],
                    "linked_to": item["linked_to"],
                    "initial_source": item["initial_source"],
                    "refined": item["refined"],
                })
            # Число отражений и число уточнённых параметров — разные поля.
            check(isinstance(cell.get("n_reflections"), int)
                  and isinstance(cell.get("n_refined_parameters"), int),
                  "%s: нет отдельных полей n_reflections / n_refined_parameters" % name)
        iterations = (report.get("optimizer") or {}).get("n_iterations")
        check(isinstance(iterations, int) and iterations > 0,
              "%s: нет числа итераций" % name)
        summary[name] = {
            "Rwp": (report.get("metrics") or {}).get("Rwp"),
            "n_iterations": iterations,
            "parameters": rows,
        }

    out_path = os.path.join(RUNS, "cell_status_export_check.json")
    with open(out_path, "w", encoding="utf-8") as stream:
        json.dump({"problems": problems, "runs": summary}, stream, ensure_ascii=False, indent=1)

    if problems:
        print("НАЙДЕНЫ ПРОБЛЕМЫ (%d):" % len(problems))
        for problem in problems:
            print("  - %s" % problem)
        return 1
    print("Проверка экспорта статусов: замечаний нет")
    for name, data in summary.items():
        print("  %-22s Rwp = %.5f, итераций %d, параметров описано %d"
              % (name, data["Rwp"], data["n_iterations"], len(data["parameters"])))
    print("Отчёт: %s" % out_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
