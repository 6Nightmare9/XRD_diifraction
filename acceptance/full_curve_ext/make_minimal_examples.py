#!/usr/bin/env python3
"""Минимальные воспроизводимые примеры для исполнителя B (ядро).

Отбирает по одному характерному случаю на каждый класс дефекта, копирует
входные файлы рядом с описанием и ПРОВЕРЯЕТ воспроизводимость: каждый
пример запускается заново командой из README, и полученные от ядра числа
сравниваются с записанными.

Классы примеров:
  single_no_false_split  — одиночный пик: ядро НЕ должно разделять его;
  resolved_pair_missing  — разрешённая пара: вторая компонента пропущена;
  nearly_unresolved      — практически неразрешимая пара: слилась в один максимум;
  doublet_cu            — спектральный дублет Cu Kα1/Kα2;
  noise_no_peaks        — шум без пиков: ложные обнаружения;
  asymmetric_peak        — асимметричный одиночный пик.

Запуск:
    python3 acceptance/full_curve_ext/make_minimal_examples.py \
        --binary build/core/xrd-core --label base --config base
"""

from __future__ import annotations

import argparse
import json
import os
import shlex
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SET_DIR = os.path.join(ROOT, "acceptance", "full_curve_ext")
PROFILES = os.path.join(SET_DIR, "profiles")


# --- сценарии: ключ, заголовок, тип сигнала, приоритетный случай, ожидание

SCENARIOS = [
    ("single_no_false_split",
     "Одиночный пик: ложного разделения быть не должно",
     "single", "ci_single_symmetric",
     "Ядро должно вернуть РОВНО одну компоненту. Если компонент две или "
     "больше — это ложное разделение одиночного максимума."),
    ("resolved_pair_missing",
     "Разрешённая пара: вторая компонента пропущена",
     "pair", "ci_pair_resolved",
     "Истинных компонент две, расстояние между центрами заметно больше "
     "ширины. Ядро обязано вернуть обе: пропуск второй — потеря разрешения."),
    ("nearly_unresolved",
     "Практически неразрешимая пара: компоненты слились",
     "pair", "ci_pair_nearly_unresolved",
     "Расстояние между центрами близко к ширине пика. Две истинные "
     "компоненты слились в один найденный максимум."),
    ("doublet_cu",
     "Спектральный дублет Cu Kα1/Kα2",
     "doublet", "ci_doublet_cu_55",
     "Дублет излучения — это ОДНО отражение с двумя спектральными "
     "компонентами. Ядро не различает спектральную пару и обычную пару "
     "пиков: это проверяемый дефект, а не ошибка набора."),
    ("noise_no_peaks",
     "Шум без пиков: ложные обнаружения",
     "no_peaks", "ci_flat_no_peaks",
     "В профиле нет ни одного пика. Любая найденная компонента — ложное "
     "обнаружение."),
    ("asymmetric_peak",
     "Асимметричный одиночный пик",
     "single_asymmetric", "ci_single_asymmetric",
     "Пик асимметричен (разделённая гауссова). Модель ядра симметрична, "
     "поэтому индивидуальная ширина и площадь восстанавливаются хуже, "
     "чем у симметричного пика."),
]


def load_cases(results_dir):
    """Загрузить сводку по случаям из каталога результатов."""
    cases = {}
    directory = os.path.join(results_dir, "cases")
    for name in sorted(os.listdir(directory)):
        if not name.endswith("_metrics.json"):
            continue
        with open(os.path.join(directory, name), encoding="utf-8") as stream:
            cases[name[:-len("_metrics.json")]] = json.load(stream)
    return cases


def choose(cases, signal_type, preferred):
    """Выбрать случай: предпочтительный, иначе первый с таким типом сигнала."""
    if preferred in cases:
        return preferred
    candidates = [name for name, row in sorted(cases.items())
                  if row.get("signal_type") == signal_type]
    return candidates[0] if candidates else None


def fmt(value, digits=6):
    """Формат числа для отчёта."""
    if value is None:
        return "null"
    if isinstance(value, float):
        return ("%." + str(digits) + "g") % value
    return str(value)


def describe(case_name, row, truth):
    """Собрать ожидаемые (истина) и полученные (ядро) числа."""
    expected = []
    for index, peak in enumerate(truth["peaks"]):
        expected.append({
            "two_theta_deg": peak["two_theta"],
            "area": peak["area"],
            "fwhm_deg": peak["fwhm_truth"],
            "group_id": truth["group_id"][index],
        })
    obtained = []
    for entry in row["components"]:
        if entry.get("matched"):
            obtained.append({
                "two_theta_deg": entry["two_theta_found"],
                "area": entry["area_found"],
                "fwhm_deg": entry["fwhm_found"],
                "center_error_deg": entry["center_error_deg"],
                "fwhm_error_deg": entry["fwhm_error_deg"],
                "area_error_rel": entry["area_error_rel"],
                "ambiguous": entry.get("ambiguous"),
            })
        else:
            obtained.append({
                "two_theta_deg": entry["two_theta"],
                "missing": True,
                "merge_kind": entry.get("merge_kind"),
            })
    return {
        "case": case_name,
        "description": row["description"],
        "regime": row["regime"],
        "signal_type": row["signal_type"],
        "split": row["split"],
        "n_truth_components": row["n_truth_components"],
        "n_found_components": row["n_found_components"],
        "n_false_split_groups": row["n_false_split_groups"],
        "n_missed_components": row["n_missed_components"],
        "n_merged_components": row["n_merged_components"],
        "n_false_positives": row["n_false_positives"],
        "false_positive_centers": row["false_positive_centers"],
        "Rp_truth": row.get("Rp_truth"),
        "RMSE_truth": row.get("RMSE_truth"),
        "expected_components": expected,
        "obtained_components": obtained,
        "found_components": row.get("found_components", []),
        "command": row["command"],
    }


# Путь от каталога примера (acceptance/full_curve_ext/results/<метка>_<конф>/
# minimal_examples/<сценарий>/) до корня репозитория.
REPO_FROM_SCENARIO = "../../../../../.."


def local_command(command, name, binary=None):
    """Команда прогона с локальными путями: вход и выход рядом с примером.

    Путь к ядру заменяется на относительный от корня репозитория, чтобы
    пример воспроизводился в чужом окружении: абсолютный путь песочницы
    переносить нельзя.
    """
    tokens = shlex.split(command)
    output = []
    index = 0
    while index < len(tokens):
        token = tokens[index]
        if token in ("--input", "--out", "--csv") and index + 1 < len(tokens):
            if token == "--input":
                output += [token, "input/" + name + ".txt"]
            elif token == "--out":
                output += [token, "out.json"]
            else:
                output += [token, "out.csv"]
            index += 2
            continue
        output.append(token)
        index += 1
    if binary and output:
        output[0] = REPO_FROM_SCENARIO + "/build/core/xrd-core"
    return " ".join(shlex.quote(token) for token in output)


def verify(out_dir, manifest, binary):
    """Перезапустить ядро на каждом примере и сравнить числа с записанными."""
    results = []
    for data in manifest:
        key = data["scenario"]
        scenario_dir = os.path.join(out_dir, key)
        tokens = shlex.split(data["command"])
        tokens[0] = binary
        completed = subprocess.run(tokens, cwd=scenario_dir,
                                   capture_output=True, text=True)
        report_path = os.path.join(scenario_dir, "out.json")
        if completed.returncode != 0 or not os.path.exists(report_path):
            results.append({"scenario": key, "case": data["case"],
                            "verdict": "FAIL — ядро не отработало: "
                                       + completed.stderr.strip()[:200]})
            continue
        with open(report_path, encoding="utf-8") as stream:
            report = json.load(stream)
        found = report.get("components", [])
        expected_found = data["n_found_components"]
        centers = [component["two_theta_deg"] for component in found]
        # Сравнивается ПОЛНЫЙ список найденных ядром компонент, а не только
        # сопоставленные с истиной: иначе случай с ложными обнаружениями
        # (их нет в истине) выглядел бы как несовпадение.
        recorded = [component["two_theta_deg"]
                    for component in data.get("found_components", [])]
        ok = len(found) == expected_found
        drift = 0.0
        if len(centers) == len(recorded):
            drift = max(abs(a - b) for a, b in zip(centers, recorded))
        else:
            ok = False
        results.append({
            "scenario": key,
            "case": data["case"],
            "verdict": "PASS" if ok else "FAIL",
            "n_found_expected": expected_found,
            "n_found_actual": len(found),
            "center_drift_max_deg": drift,
            "command": data["command"],
        })
    return results


def verified_summary(results):
    """Свод проверки воспроизводимости."""
    passed = sum(1 for item in results if item["verdict"] == "PASS")
    return "воспроизводимость: %d из %d примеров PASS" % (passed, len(results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=os.path.join(ROOT, "build", "core",
                                                          "xrd-core"))
    parser.add_argument("--label", default="base")
    parser.add_argument("--config", default="base")
    parser.add_argument("--results-dir", default="")
    parser.add_argument("--no-verify", action="store_true")
    arguments = parser.parse_args()

    binary = os.path.abspath(arguments.binary)
    if not os.path.exists(binary):
        raise SystemExit("не найден исполняемый файл ядра: " + binary)
    results_dir = os.path.abspath(
        arguments.results_dir
        or os.path.join(SET_DIR, "results",
                        "%s_%s" % (arguments.label, arguments.config)))
    cases = load_cases(results_dir)
    if not cases:
        raise SystemExit("нет разбора случаев: " + results_dir)

    out_dir = os.path.join(results_dir, "minimal_examples")
    if os.path.isdir(out_dir):
        shutil.rmtree(out_dir)
    os.makedirs(out_dir)

    index = ["# Минимальные примеры для исполнителя B (ядро)", "",
             "Каждый пример самодостаточен: входной файл, истина, команда и",
             "ожидаемые/полученные числа. Воспроизведение проверяется",
             "автоматически: make_minimal_examples.py перезапускает ядро на",
             "каждом примере и сравнивает числа с записанными.", "",
             "| сценарий | случай | что должно быть | что получено |",
             "|---|---|---|---|"]
    manifest = []
    for key, title, signal_type, preferred, expectation in SCENARIOS:
        name = choose(cases, signal_type, preferred)
        if name is None:
            index.append("| %s | — | %s | нет случая типа %s |"
                         % (key, expectation, signal_type))
            continue
        row = cases[name]
        with open(os.path.join(PROFILES, name + "_truth.json"),
                  encoding="utf-8") as stream:
            truth = json.load(stream)
        data = describe(name, row, truth)
        data["scenario"] = key
        data["title"] = title
        data["expectation"] = expectation
        command = local_command(data["command"], name, binary)
        data["command"] = command
        manifest.append(data)

        scenario_dir = os.path.join(out_dir, key)
        input_dir = os.path.join(scenario_dir, "input")
        os.makedirs(input_dir, exist_ok=True)
        shutil.copyfile(os.path.join(PROFILES, name + ".txt"),
                        os.path.join(input_dir, name + ".txt"))
        shutil.copyfile(os.path.join(PROFILES, name + "_truth.json"),
                        os.path.join(input_dir, name + "_truth.json"))

        printer = [
            "python3 -c \"import json;"
            "d=json.load(open('out.json'));"
            "[print('  центр %+.5f  FWHM %.5f  площадь %.4f%s' % ("
            "c['two_theta_deg'], c['fwhm_deg'], c['area'], "
            "' НЕОДНОЗНАЧНО' if c.get('ambiguous') else '')) "
            "for c in d['components']]\""
        ]
        runner = ["#!/bin/sh",
                  "# Сценарий: %s (%s)" % (key, name),
                  "# Ядро берётся из переменной XRD_CORE, иначе — из сборки",
                  "# в корне репозитория.",
                  "set -e",
                  'cd "$(dirname "$0")"',
                  'XRD_CORE="${XRD_CORE:-%s/build/core/xrd-core}"' % REPO_FROM_SCENARIO,
                  command.replace(REPO_FROM_SCENARIO + "/build/core/xrd-core",
                                  '"$XRD_CORE"'),
                  'echo "--- компоненты ядра ---"'] + printer
        runner_path = os.path.join(scenario_dir, "run.sh")
        with open(runner_path, "w", encoding="utf-8") as stream:
            stream.write("\n".join(runner) + "\n")
        os.chmod(runner_path, 0o755)

        with open(os.path.join(scenario_dir, "expected.json"), "w",
                  encoding="utf-8") as stream:
            json.dump(data, stream, ensure_ascii=False, indent=2)

        lines = ["# " + title, "",
                 "Случай: " + name + " — " + row["description"], "",
                 "## Вход", "",
                 "* input/" + name + ".txt — измеренный профиль "
                 "(две колонки: 2θ, counts)",
                 "* input/" + name + "_truth.json — истина: полные параметры",
                 "",
                 "## Команда", "", "    " + command, "",
                 "или: sh " + key + "/run.sh", "",
                 "## Ожидается (истина)", "",
                 "| # | центр, ° | FWHM, ° | площадь, counts·° | группа |",
                 "|---|---|---|---|---|"]
        for number, peak in enumerate(data["expected_components"]):
            lines.append("| %d | %.5f | %.5f | %.4f | %d |"
                         % (number + 1, peak["two_theta_deg"],
                            peak["fwhm_deg"], peak["area"], peak["group_id"]))
        if not data["expected_components"]:
            lines.append("| — | (пиков нет) | — | — | — |")
        lines += ["", "## Получено (ядро: полный список найденных компонент)", "",
                  "| # | центр, ° | FWHM, ° | площадь | ошибка центра, ° | "
                  "ошибка FWHM, ° | ошибка площади, % |",
                  "|---|---|---|---|---|---|---|"]
        found = data.get("found_components", [])
        for number, component in enumerate(found):
            # Ошибки относительно истины есть только у сопоставленных
            # компонент; у ложных обнаружений их нет (null).
            def number_or_null(key):
                value = component.get(key)
                return "null" if value is None else "%+.5f" % value

            area_error = component.get("area_error_rel")
            area_text = "null" if area_error is None else "%+.1f" % (100.0 * area_error)
            lines.append("| %d | %.5f | %.5f | %.4f | %s | %s | %s |"
                         % (number + 1, component["two_theta_deg"],
                            component["fwhm_deg"], component["area"],
                            number_or_null("center_error_deg"),
                            number_or_null("fwhm_error_deg"), area_text))
        if not found:
            lines.append("| — | (компонент нет) | — | — | — | — | — |")
        lines += ["",
                  "### Что не найдено", ""]
        for entry in data["obtained_components"]:
            if entry.get("missing"):
                lines.append("* истинная компонента с центром %.5f° — "
                             "НЕ НАЙДЕНА (%s)"
                             % (entry["two_theta_deg"], entry["merge_kind"]))
        if not data["expected_components"]:
            lines.append("* истинных компонент нет — любая найденная "
                         "компонента является ложным обнаружением")
        elif not any(entry.get("missing")
                     for entry in data["obtained_components"]):
            lines.append("* ничего: все истинные компоненты найдены")
        lines += ["",
                  "Свод: групп %d, ложных разделений %d, пропущено компонент %d, "
                  "слито %d, ложных обнаружений %d. Rp(истина) %s, "
                  "RMSE(истина) %s."
                  % (row["n_groups"], row["n_false_split_groups"],
                     row["n_missed_components"], row["n_merged_components"],
                     row["n_false_positives"],
                     fmt(row.get("Rp_truth")), fmt(row.get("RMSE_truth"))),
                  "",
                  "## Что здесь проверяется", "",
                  expectation, ""]
        with open(os.path.join(scenario_dir, "README.md"), "w",
                  encoding="utf-8") as stream:
            stream.write("\n".join(lines))

        index.append("| %s | [%s](%s/README.md) | %s | найдено %d из %d, "
                     "пропущено %d, ложных %d |"
                     % (key, name, key, expectation,
                        row["n_found_components"],
                        row["n_truth_components"],
                        row["n_missed_components"], row["n_false_positives"]))

    with open(os.path.join(out_dir, "manifest.json"), "w",
              encoding="utf-8") as stream:
        json.dump(manifest, stream, ensure_ascii=False, indent=2)

    verified = (None if arguments.no_verify
                else verify(out_dir, manifest, binary))
    index += ["", "## Проверка воспроизводимости", ""]
    if verified is None:
        index.append("SKIPPED: проверка не запускалась (--no-verify).")
    else:
        for item in verified:
            index.append("* %s (%s): %s — найдено компонент %s (ожидалось %s), "
                         "максимальный дрейф центра %s °"
                         % (item["scenario"], item["case"], item["verdict"],
                            item.get("n_found_actual"),
                            item.get("n_found_expected"),
                            fmt(item.get("center_drift_max_deg"))))
        index += ["", verified_summary(verified)]
    with open(os.path.join(out_dir, "README.md"), "w",
              encoding="utf-8") as stream:
        stream.write("\n".join(index) + "\n")

    print("примеров: %d" % len(manifest))
    if verified is not None:
        print(verified_summary(verified))
    return 0


if __name__ == "__main__":
    sys.exit(main())
