#!/usr/bin/env python3
"""Проверка распакованной Windows-поставки xrdtoolkit.

Скрипт запускается ИЗ РАСПАКОВАННОГО АРХИВА и проверяет поставку на реальном
файле пользователя:

    python tools\\verify_distribution.py --dist-dir . "C:\\Users\\...\\образец.mdi"

Используется только стандартная библиотека Python: ни numpy, ни scipy, ни
matplotlib не нужны.

Что проверяется:

1. Раскладка и манифест (только в строгом режиме --dist-dir): в корне
   распакованного архива лежат xrd-core.exe, xrdtoolkit-qt.exe,
   xrdcore_tests.exe, platforms/qwindows.dll, testdata/, manifest.json и
   manifest.txt; SHA-256 каждого файла совпадает с записанным в манифесте.
2. Unicode-пути: один и тот же файл читается под четырьмя именами — ASCII,
   кириллица, знак «°», кириллица вместе с «°»; массивы углов и интенсивностей
   сравниваются ПОТОЧЕЧНО. Дополнительно выполняется экспорт в каталог с
   кириллицей.
3. Обе угловые сетки на файле пользователя: 0,02° (4501 точка) и 0,01°
   (9001 точка). Вторую сетку скрипт строит сам (линейная интерполяция).
4. Метрики по численному эталону: SSE = 20, χ² = 8, χ²red = 4, GOF = 2,
   Rexp ≈ 0,04264.
5. Смесь 70/30: массовые доли фаз 70,28 % и 29,72 %.
6. Запуск окна Qt: самопроверка (--self-test) на файле пользователя.
7. Комплектные тесты ядра из поставки (xrdcore_tests с каталогом testdata/).
   В строгом режиме тесты запускаются БЕЗ --testdata и без XRD_TESTDATA, из
   постороннего рабочего каталога: бинарник обязан сам найти каталог testdata
   рядом с собой.
8. Автономность тестов (только в строгом режиме): те же 166 тестов проходят
   из корня архива, из временного каталога и из каталога с кириллицей и
   знаком «°».

Статусы шагов:

    PASS     — проверка выполнена и пройдена;
    FAIL     — проверка выполнена и провалена;
    SKIPPED  — шаг отключён явным ключом (--skip-qt, --skip-tests);
    NOT RUN  — шаг выполнить не удалось (нет бинарника, нет файла данных,
               запуск невозможен на этой платформе).

Пропущенный или не выполненный шаг НЕ считается пройденным: итог «ПРОЙДЕНО»
ставится только если все шаги имеют статус PASS.

В отчёте фиксируются: платформа, абсолютный путь и SHA-256 каждого
проверенного исполняемого файла, команда запуска, код возврата и краткий
результат.

Код возврата: 0 — все шаги PASS; 1 — есть FAIL, SKIPPED или NOT RUN;
2 — проверку не удалось начать (нет файла, нет бинарников в поставке).

Ключи:

    --dist-dir DIR   проверять только бинарники внутри этого каталога
                     (распакованная поставка). В этом режиме каталог
                     репозитория не участвует в проверке: ни бинарники, ни
                     ресурсы тестов, ни демо-данные смеси не берутся вне
                     поставки. Без ключа — как раньше (режим репозитория).
    --runner CMD     префикс запуска (например, «wine»): команда запуска
                     записывается в отчёт ровно такой, какой выполнялась
    --out DIR        каталог для отчётов (по умолчанию текущий)
    --skip-qt        не запускать окно Qt
    --skip-tests     не запускать комплектные тесты
    --skip-mixture   не проверять смесь 70/30
    --keep-temp      не удалять временный каталог
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
IS_WINDOWS = platform.system().lower().startswith("win")

#: Имена файлов поставки (от Windows-сборки к нативной).
CORE_NAMES = ("xrd-core.exe", "xrd-core")
QT_NAMES = ("xrdtoolkit-qt.exe", "xrdtoolkit-qt")
TEST_NAMES = ("xrdcore_tests.exe", "xrdcore_tests")

#: Численный эталон метрик (docs/CONTRACTS_RU.md).
METRIC_REFERENCE = {"SSE": 20.0, "chi2": 8.0, "chi2_red": 4.0, "GOF": 2.0,
                    "Rexp": 0.04264}
METRIC_REFERENCE_TOLERANCE = {"SSE": 1e-9, "chi2": 1e-9, "chi2_red": 1e-9,
                              "GOF": 1e-9, "Rexp": 1e-5}

#: Истинные доли смеси 70/30 и ожидаемые доли ядра.
MIXTURE_TRUTH = {"SYN-NACL": 70.0, "SYN-QZ": 30.0}
MIXTURE_EXPECTED = {"SYN-NACL": 70.28, "SYN-QZ": 29.72}
MIXTURE_TOLERANCE = 0.5

#: Сетки, которые проверяются на файле пользователя.
GRIDS = (("0,02°", 0.02, 4501), ("0,01°", 0.01, 9001))

PASS, FAIL, SKIPPED, NOT_RUN = "PASS", "FAIL", "SKIPPED", "NOT RUN"

#: Обязательные файлы в корне распакованной поставки.
REQUIRED_ROOT_FILES = ("xrd-core.exe", "xrdtoolkit-qt.exe", "xrdcore_tests.exe",
                        "manifest.json", "manifest.txt")

#: Обязательный платформенный плагин Qt.
REQUIRED_PLUGIN = "platforms/qwindows.dll"

#: Обязательный каталог ресурсов тестов.
REQUIRED_TESTDATA = "testdata"

#: Сколько тестов должно быть в комплекте ядра.
#: Ожидаемое число тестов берётся из манифеста поставки (поле
#: expected_tests): константа здесь была бы устаревшей при каждом
#: добавлении теста. Если манифеста нет, проверяется только, что все
#: тесты прошли.
EXPECTED_TEST_COUNT = None

#: Префикс запуска (--runner). Пустой — запуск напрямую.
RUNNER: list[str] = []

#: Каталог поставки (--dist-dir) и его алиас (--alias-dir).
#:
#: На Wine и на Windows с однобайтовой ANSI-кодировкой (ACP=1252) путь,
#: содержащий кириллицу, недоступен для УЗКИХ путей Windows. Тест-харнесс
#: ядра открывает файл модели через std::ifstream по узкому пути, поэтому
#: каталог поставки с кириллицей для него недоступен. Алиас — тот же
#: каталог поставки, но с именем, представимым в ANSI-кодировке.
DIST_DIR: Path | None = None
ALIAS_DIR: Path | None = None


# --- вспомогательные функции ---------------------------------------------------


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def run(command: list[str], timeout: int = 900, cwd: Path | None = None,
        env: dict | None = None) -> dict:
    """Запускает команду и возвращает код возврата, stdout и stderr.

    cwd — рабочий каталог запуска, env — изменения окружения (значение None
    удаляет переменную). Оба нужны, чтобы доказать автономность поставки:
    комплектные тесты запускаются из чужого каталога и без XRD_TESTDATA.
    """
    printable = " ".join(command)
    record = {"command": printable}
    if cwd is not None:
        record["cwd"] = str(cwd)
    environment = dict(os.environ)
    for key, value in (env or {}).items():
        if value is None:
            environment.pop(key, None)
        else:
            environment[key] = value
    try:
        proc = subprocess.run(command, capture_output=True, text=True,
                              encoding="utf-8", errors="replace", timeout=timeout,
                              cwd=str(cwd) if cwd is not None else None,
                              env=environment)
        record.update({"returncode": proc.returncode,
                       "stdout": (proc.stdout or "")[-20000:],
                       "stderr": (proc.stderr or "")[-20000:]})
    except FileNotFoundError as exc:
        record.update({"returncode": 127, "stdout": "",
                       "stderr": f"команда не найдена: {exc}"})
    except subprocess.TimeoutExpired:
        record.update({"returncode": 124, "stdout": "",
                       "stderr": f"превышено время {timeout} с"})
    except Exception as exc:  # noqa: BLE001 — в отчёте важнее текст, чем тип
        record.update({"returncode": 1, "stdout": "",
                       "stderr": f"ошибка запуска: {exc}"})
    return record


def invocation_path(path: Path) -> Path:
    """Путь, по которому бинарник реально запускается.

    Если задан --alias-dir, файлы поставки запускаются через него: это тот
    же каталог, но с именами, представимыми в ANSI-кодировке Windows.
    """
    if ALIAS_DIR is None or DIST_DIR is None:
        return path
    try:
        relative = path.relative_to(DIST_DIR)
    except ValueError:
        return path
    return ALIAS_DIR / relative


def binary_command(binary: Path, arguments: list[str]) -> list[str]:
    """Команда запуска бинарника с учётом --runner и --alias-dir."""
    return [*RUNNER, str(invocation_path(binary)), *arguments]


def find_binary(names: tuple[str, ...], directories: list[Path]) -> Path | None:
    """Ищет исполняемый файл в каталогах поставки."""
    for name in names:
        for directory in directories:
            candidate = directory / name
            if not candidate.is_file():
                continue
            return candidate
    return None


def binary_record(binary: Path | None) -> dict | None:
    """Абсолютный путь и SHA-256 проверенного исполняемого файла."""
    if binary is None:
        return None
    resolved = binary.resolve()
    return {"path": str(resolved), "sha256": sha256_of(resolved)}


def read_json(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def profile_of(binary: Path, source: Path, out_json: Path) -> dict:
    """Читает профиль ядром и возвращает разобранный JSON."""
    record = run(binary_command(binary, ["profile", "--input", str(source),
                                         "--out", str(out_json)]))
    if record["returncode"] != 0:
        return {"ok": False, "record": record, "data": {}}
    return {"ok": True, "record": record, "data": read_json(out_json)}


def interpolate(x: list[float], y: list[float], target: list[float]) -> list[float]:
    values: list[float] = []
    index = 0
    for point in target:
        while index + 1 < len(x) and x[index + 1] < point:
            index += 1
        if index + 1 >= len(x):
            values.append(y[-1] if y else 0.0)
            continue
        x0, x1 = x[index], x[index + 1]
        if x1 == x0:
            values.append(y[index])
            continue
        t = (point - x0) / (x1 - x0)
        values.append(y[index] + t * (y[index + 1] - y[index]))
    return values


def compare_arrays(left: list[float], right: list[float],
                   tolerance: float) -> tuple[bool, str]:
    """Сравнивает два массива ПОТОЧЕЧНО; возвращает (совпало ли, причина)."""
    if len(left) != len(right):
        return False, f"число значений различается: {len(left)} и {len(right)}"
    for index, (a, b) in enumerate(zip(left, right)):
        if abs(a - b) > tolerance:
            return False, (f"точка {index}: получено {a!r}, ожидалось {b!r} "
                           f"(допуск {tolerance})")
    return True, ""


def step(name: str, status: str, **fields) -> dict:
    return {"name": name, "status": status, **fields}


# --- шаги проверки ------------------------------------------------------------


def step_unicode_paths(binary: Path, mdi: Path, work: Path) -> dict:
    """Один и тот же файл под четырьмя именами плюс экспорт в кириллический каталог."""
    variants = [
        ("ASCII", "ascii", "SrW_N5_synthetic.mdi"),
        ("кириллица", "кириллица", "Образец SrW N5 (синтетика).mdi"),
        ("знак °", "градус °", "Sample 1400 °C (N5).mdi"),
        ("кириллица и °", "смесь кириллица °",
         "SrW_relax_Co3O4_X=2_1400°C_16h_N5 (образец).mdi"),
    ]
    results = []
    reference = None
    ok = True
    for label, directory_name, file_name in variants:
        directory = work / directory_name
        directory.mkdir(parents=True, exist_ok=True)
        target = directory / file_name
        shutil.copyfile(mdi, target)
        out_json = directory / "profile.json"
        profile = profile_of(binary, target, out_json)
        data = profile["data"]
        angles = data.get("two_theta_deg") or []
        intensities = data.get("intensity") or []
        entry = {
            "variant": label,
            "path": str(target),
            "file_name": file_name,
            "command": profile["record"]["command"],
            "returncode": profile["record"]["returncode"],
            "n_points": data.get("n_points"),
            "error": (profile["record"].get("stderr") or "").strip()[:500],
        }
        if not profile["ok"] or not angles:
            entry["ok"] = False
            entry["reason"] = entry["error"] or "профиль не прочитан"
            ok = False
            results.append(entry)
            continue
        if reference is None:
            reference = (angles, intensities)
            entry["ok"] = True
            entry["reason"] = "эталон"
        else:
            angles_ok, angles_reason = compare_arrays(reference[0], angles, 0.0)
            values_ok, values_reason = compare_arrays(reference[1], intensities, 0.0)
            entry["ok"] = angles_ok and values_ok
            entry["reason"] = angles_reason or values_reason
            if not entry["ok"]:
                ok = False
        results.append(entry)

    # Экспорт в каталог с кириллицей: CSV и JSON.
    export_dir = work / "экспорт кириллица °"
    export_dir.mkdir(parents=True, exist_ok=True)
    source = work / variants[3][1] / variants[3][2]
    out_csv = export_dir / "профиль.csv"
    out_json = export_dir / "профиль.json"
    export_record = run(binary_command(binary, ["profile", "--input", str(source),
                                                "--out", str(out_json),
                                                "--csv", str(out_csv)]))
    export_ok = (export_record["returncode"] == 0 and out_json.is_file()
                 and out_csv.is_file() and out_csv.stat().st_size > 0)
    export = {
        "variant": "экспорт в каталог с кириллицей",
        "path": str(export_dir),
        "command": export_record["command"],
        "returncode": export_record["returncode"],
        "ok": export_ok,
        "reason": "" if export_ok else
                  ((export_record.get("stderr") or "").strip()[:300]
                   or "файлы экспорта не созданы"),
    }
    ok = ok and export_ok
    results.append(export)
    return step("Unicode-пути", PASS if ok else FAIL, ok=ok, variants=results)


def step_grids(binary: Path, mdi: Path, work: Path) -> dict:
    """Обе сетки на файле пользователя: 0,02° (4501) и 0,01° (9001)."""
    out_json = work / "profile_reference.json"
    profile = profile_of(binary, mdi, out_json)
    if not profile["ok"]:
        return step("Угловые сетки", FAIL, ok=False,
                    reason="файл пользователя не прочитан ядром",
                    command=profile["record"]["command"],
                    returncode=profile["record"]["returncode"],
                    stderr=profile["record"].get("stderr", "")[:500])
    data = profile["data"]
    angles = data.get("two_theta_deg") or []
    intensities = data.get("intensity") or []
    checks = []
    ok = True
    if not angles:
        return step("Угловые сетки", FAIL, ok=False, reason="профиль пуст")

    first, last = angles[0], angles[-1]
    span = last - first

    for label, step_size, expected_points in GRIDS:
        expected_count = int(round(span / step_size)) + 1
        if abs(step_size - 0.02) < 1e-12:
            measured_step = data.get("step_deg")
            step_ok = measured_step is not None and abs(measured_step - step_size) <= 1e-9
            count_ok = data.get("n_points") == expected_count
            checks.append({
                "grid": label, "step_deg": measured_step,
                "n_points": data.get("n_points"),
                "expected_n_points": expected_count,
                "canonical_points": expected_points,
                "ok": step_ok and count_ok,
                "reason": ("" if step_ok else f"шаг {measured_step} ≠ {step_size}") or
                          ("" if count_ok else
                           f"точек {data.get('n_points')} ≠ {expected_count}"),
            })
            ok = ok and step_ok and count_ok
        else:
            target_angles = [first + step_size * i for i in range(expected_count)]
            target_values = interpolate(angles, intensities, target_angles)
            text_path = work / f"сетка {label}.xy"
            lines = ["# 2theta intensity"]
            for angle, value in zip(target_angles, target_values):
                lines.append(f"{angle:.6f} {value:.6f}")
            text_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            resampled = work / "profile_0.01.json"
            result = profile_of(binary, text_path, resampled)
            data2 = result["data"]
            angles2 = data2.get("two_theta_deg") or []
            intensities2 = data2.get("intensity") or []
            count_ok = data2.get("n_points") == expected_count
            step_ok = (data2.get("step_deg") is not None
                       and abs(data2["step_deg"] - step_size) <= 1e-9)
            angles_ok, angles_reason = compare_arrays(target_angles, angles2, 1e-6)
            values_ok, values_reason = compare_arrays(target_values, intensities2, 1e-4)
            checks.append({
                "grid": label, "step_deg": data2.get("step_deg"),
                "n_points": data2.get("n_points"),
                "expected_n_points": expected_count,
                "canonical_points": expected_points,
                "angles_match": angles_ok, "intensities_match": values_ok,
                "command": result["record"]["command"],
                "returncode": result["record"]["returncode"],
                "ok": (result["ok"] and count_ok and step_ok
                       and angles_ok and values_ok),
                "reason": (result["record"].get("stderr") or "").strip()[:300] or
                          angles_reason or values_reason or
                          ("" if count_ok else
                           f"точек {data2.get('n_points')} ≠ {expected_count}") or
                          ("" if step_ok else f"шаг {data2.get('step_deg')} ≠ {step_size}"),
            })
            ok = ok and checks[-1]["ok"]

    return step("Угловые сетки", PASS if ok else FAIL, ok=ok,
                first_angle=first, last_angle=last, checks=checks)


def step_metrics(binary: Path, work: Path) -> dict:
    """Метрики по численному эталону: SSE=20, χ²=8, χ²red=4, GOF=2, Rexp≈0,04264."""
    observed = work / "эталон (наблюдаемый).txt"
    calculated = work / "эталон (расчётный).txt"
    observed.write_text(
        "two_theta intensity sigma\n"
        "10.0 10.0 1.0\n"
        "20.0 20.0 2.0\n"
        "30.0 30.0 1.0\n", encoding="utf-8")
    calculated.write_text(
        "two_theta intensity\n"
        "10.0 8.0\n"
        "20.0 16.0\n"
        "30.0 30.0\n", encoding="utf-8")
    out_json = work / "metrics.json"
    record = run(binary_command(binary, ["metrics", "--observed", str(observed),
                                         "--calculated", str(calculated),
                                         "--params", "1", "--out", str(out_json)]))
    data = read_json(out_json)
    metrics = data.get("metrics") or {}
    checks = []
    ok = record["returncode"] == 0
    for name, expected in METRIC_REFERENCE.items():
        got = metrics.get(name)
        tolerance = METRIC_REFERENCE_TOLERANCE[name]
        good = got is not None and abs(float(got) - expected) <= tolerance
        checks.append({"metric": name, "got": got, "expected": expected,
                       "tolerance": tolerance, "ok": good})
        ok = ok and good
    rexp = metrics.get("Rexp")
    exact_ok = rexp is not None and abs(float(rexp) - math.sqrt(2.0 / 1100.0)) <= 1e-12
    checks.append({"metric": "Rexp = sqrt(2/1100)", "got": rexp,
                   "expected": math.sqrt(2.0 / 1100.0), "ok": exact_ok})
    ok = ok and exact_ok
    return step("Метрики (численный эталон)", PASS if ok else FAIL, ok=ok,
                checks=checks, command=record["command"],
                returncode=record["returncode"])


def find_mixture_files(dist_dir: Path | None) -> tuple[Path | None, Path | None]:
    """Ищет демо-данные смеси.

    В строгом режиме (--dist-dir) источник только один — распакованная
    поставка: каталог репозитория не участвует в проверке. В режиме
    репозитория допускается каталог исходников.
    """
    candidates: list[tuple[Path, str]] = []
    if dist_dir is not None:
        # В поставке ресурсы лежат как testdata/examples/data и
        # testdata/examples/models — так их раскладывает упаковщик.
        candidates.append((dist_dir / "testdata", "examples"))
    else:
        candidates.append((ROOT, "examples"))
    for base, prefix in candidates:
        profile = base / prefix / "data" / "demo_mix_70_30.xy"
        model = base / prefix / "models" / "model_mix.json"
        if profile.is_file() and model.is_file():
            return profile, model
    return None, None


def step_mixture(binary: Path, work: Path, dist_dir: Path | None) -> dict:
    """Смесь 70/30: доли фаз 70,28 % и 29,72 % при конфиге приёмки."""
    profile, model = find_mixture_files(dist_dir)
    if profile is None or model is None:
        return step("Смесь 70/30", NOT_RUN, ok=False,
                    reason="в поставке нет демо-данных смеси "
                           "(testdata/examples/data, testdata/examples/models)")
    phases = json.loads(model.read_text(encoding="utf-8"))
    rir = {"SYN-NACL": 100.0, "SYN-QZ": 46.0}
    payload = {"phases": []}
    for phase in phases["phases"]:
        cell = phase.get("cell") or {}
        item = {
            "phase_id": phase["phase_id"], "name": phase.get("name", ""),
            "source": "verify_distribution", "system": phase.get("crystal_system", "cubic"),
            "cell": {"a": cell.get("a", 1.0), "b": cell.get("b", cell.get("a", 1.0)),
                     "c": cell.get("c", cell.get("a", 1.0)),
                     "alpha": cell.get("alpha", 90.0), "beta": cell.get("beta", 90.0),
                     "gamma": cell.get("gamma", 90.0)},
            "hkl": phase["hkl"],
            "reference_intensities": phase["reference_intensities"],
        }
        if phase["phase_id"] in rir:
            item["rir"] = {"value": rir[phase["phase_id"]]}
        payload["phases"].append(item)
    phases_path = work / "смесь (фазы).json"
    phases_path.write_text(json.dumps(payload, ensure_ascii=False, indent=1),
                           encoding="utf-8")
    out_json = work / "mixture_refine.json"
    record = run(binary_command(binary, ["refine", "--input", str(profile),
                                         "--phases", str(phases_path),
                                         "--out", str(out_json)]))
    data = read_json(out_json)
    rows = []
    ok = record["returncode"] == 0
    for phase in data.get("phases") or []:
        phase_id = phase.get("phase_id")
        got = phase.get("w_percent")
        expected = MIXTURE_EXPECTED.get(phase_id)
        truth = MIXTURE_TRUTH.get(phase_id)
        good = (got is not None and expected is not None
                and abs(float(got) - expected) <= MIXTURE_TOLERANCE)
        ok = ok and good
        rows.append({"phase_id": phase_id, "w_percent": got, "expected": expected,
                     "truth": truth,
                     "error_pp": (float(got) - truth) if got is not None else None,
                     "quant_status": phase.get("quant_status"), "ok": good})
    if not rows:
        ok = False
    return step("Смесь 70/30", PASS if ok else FAIL, ok=ok, rows=rows,
                metrics=data.get("metrics"), command=record["command"],
                returncode=record["returncode"],
                reason="" if rows else "отчёт уточнения не содержит фаз")


def step_qt_self_test(binary: Path, mdi: Path, work: Path) -> dict:
    """Самопроверка окна Qt на файле пользователя."""
    report = work / "qt_report.json"
    model = work / "смесь (фазы).json"
    arguments = ["--self-test", str(mdi), "--report", str(report)]
    if model.is_file():
        arguments += ["--model", str(model)]
    record = run(binary_command(binary, arguments))
    data = read_json(report)
    profile_points = ((data.get("profile") or {}).get("n_points"))
    ok = record["returncode"] == 0 and bool(data)
    reason = ""
    if record["returncode"] != 0:
        reason = ((record.get("stderr") or "").strip()[:300]
                  or f"код возврата {record['returncode']}")
    elif not data:
        reason = "отчёт не создан"
    return step("Окно Qt (--self-test)", PASS if ok else FAIL, ok=ok,
                command=record["command"], returncode=record["returncode"],
                reason=reason, n_points=profile_points,
                stdout=(record.get("stdout") or "")[-2000:],
                stderr=(record.get("stderr") or "")[-2000:])


def step_layout(dist_dir: Path) -> dict:
    """Раскладка распакованной поставки и целостность манифеста.

    Проверяется, что в корне архива лежат все обязательные файлы, что
    платформенный плагин и каталог ресурсов тестов на месте и что SHA-256
    каждого файла совпадает с записанным в манифесте.
    """
    checks: list[dict] = []
    ok = True

    def add(item: str, good: bool, reason: str = "", **extra) -> None:
        nonlocal ok
        checks.append({"item": item, "ok": good, "reason": reason, **extra})
        ok = ok and good

    for name in REQUIRED_ROOT_FILES:
        target = dist_dir / name
        add(name, target.is_file(),
            "" if target.is_file() else "файл отсутствует в корне поставки",
            path=str(target))
    plugin = dist_dir / REQUIRED_PLUGIN
    add(REQUIRED_PLUGIN, plugin.is_file(),
        "" if plugin.is_file() else "платформенный плагин отсутствует")
    testdata = dist_dir / REQUIRED_TESTDATA
    add(REQUIRED_TESTDATA + "/", testdata.is_dir(),
        "" if testdata.is_dir() else "каталог ресурсов тестов отсутствует")

    manifest = read_json(dist_dir / "manifest.json")
    for key, label in (("revision", "ревизия исходников"),
                       ("architecture", "архитектура"),
                       ("build_date", "дата сборки")):
        value = manifest.get(key)
        add(f"манифест: {label}", bool(value),
            "" if value else "поле не заполнено", value=value)
    compilers = manifest.get("compilers") or {}
    for name, info in compilers.items():
        add(f"манифест: компилятор {name}", bool(info.get("version")),
            "" if info.get("version") else "версия компилятора не записана",
            value=info.get("version"))
    qt_info = manifest.get("qt") or {}
    add("манифест: версия Qt5", bool(qt_info.get("version")),
        "" if qt_info.get("version") else "версия Qt5 не записана",
        value=qt_info.get("version"))

    entries = list(manifest.get("files") or []) + list(manifest.get("testdata") or [])
    if not entries:
        add("манифест: список файлов", False,
            "в манифесте нет ни одного файла")
    for entry in entries:
        target = dist_dir / entry.get("path", "")
        if not target.is_file():
            add(entry.get("path", "?"), False, "файл из манифеста отсутствует")
            continue
        digest = sha256_of(target)
        good = digest == entry.get("sha256")
        add(entry.get("path", "?"), good,
            "" if good else f"SHA-256 не совпадает: {digest}",
            sha256=digest, expected=entry.get("sha256"))
    return step("Раскладка и манифест", PASS if ok else FAIL, ok=ok, checks=checks)


def step_tests(binary: Path, testdata: Path | None, strict: bool = False,
               expected_total: int | None = None,
               work: Path | None = None) -> dict:
    """Комплектные тесты ядра из поставки.

    В строгом режиме (--dist-dir) тесты запускаются БЕЗ --testdata и без
    XRD_TESTDATA, из постороннего рабочего каталога: так проверяется, что
    бинарник сам находит каталог testdata рядом с собой.
    """
    if not strict and (testdata is None or not testdata.is_dir()):
        return step("Комплектные тесты ядра", NOT_RUN, ok=False,
                    reason=f"нет каталога ресурсов тестов: {testdata}")
    command = binary_command(binary, []) if strict else \
        binary_command(binary, [f"--testdata={testdata}"])
    cwd = None
    env = None
    if strict and work is not None:
        cwd = work / "рабочий каталог"
        cwd.mkdir(parents=True, exist_ok=True)
        env = {"XRD_TESTDATA": None}
    record = run(command, timeout=1800, cwd=cwd, env=env)
    output = (record.get("stdout") or "")
    match = re.search(r"(\d+)\s+тестов,\s+(\d+)\s+провалов", output)
    total = int(match.group(1)) if match else None
    failed = int(match.group(2)) if match else None
    ok = (record["returncode"] == 0 and total is not None and failed == 0)
    reason = ""
    if not ok:
        reason = ((record.get("stderr") or "").strip()[:300]
                  or f"код возврата {record['returncode']}"
                  or "не удалось разобрать итоговую строку")
    return step("Комплектные тесты ядра", PASS if ok else FAIL, ok=ok,
                command=record["command"], returncode=record["returncode"],
                cwd=record.get("cwd"), total=total, failed=failed,
                expected_total=expected_total,
                testdata=(str(testdata) if testdata is not None
                          else "автоматически (каталог testdata рядом с exe)"),
                reason=reason, tail=output[-1500:])


def expected_tests(dist_dir: Path) -> int | None:
    """Ожидаемое число тестов из манифеста поставки (если манифест есть)."""
    manifest = read_json(dist_dir / "manifest.json")
    value = manifest.get("expected_tests")
    return int(value) if isinstance(value, int) and value > 0 else None


def step_autonomy(binary: Path, dist_dir: Path, work: Path) -> dict:
    """Автономность тестов: каталог ресурсов находится из любого каталога.

    Прогоняется три раза: из корня распакованного архива, из временного
    каталога и из каталога с кириллицей и знаком «°». Переменная
    XRD_TESTDATA не задаётся, ключ --testdata не передаётся.
    """
    variants = [
        ("корень архива", dist_dir),
        ("временный каталог", work / "временный каталог"),
        ("каталог с кириллицей и °", work / "каталог ° кириллица"),
    ]
    results = []
    ok = True
    for label, directory in variants:
        directory.mkdir(parents=True, exist_ok=True)
        record = run(binary_command(binary, []), timeout=1800, cwd=directory,
                     env={"XRD_TESTDATA": None})
        output = record.get("stdout") or ""
        match = re.search(r"(\d+)\s+тестов,\s+(\d+)\s+провалов", output)
        total = int(match.group(1)) if match else None
        failed = int(match.group(2)) if match else None
        expected = expected_tests(dist_dir)
        good = (record["returncode"] == 0 and failed == 0
                and (expected is None or total == expected))
        ok = ok and good
        results.append({
            "variant": label, "cwd": str(directory),
            "command": record["command"], "returncode": record["returncode"],
            "total": total, "failed": failed, "ok": good,
            "reason": "" if good else
                      ((record.get("stderr") or "").strip()[:300]
                       or f"тестов {total}, провалов {failed}"),
        })
    return step("Автономность тестов (любой рабочий каталог)",
                PASS if ok else FAIL, ok=ok, variants=results)


# --- отчёт --------------------------------------------------------------------


def report_text(report: dict) -> str:
    lines = ["Проверка распакованной поставки xrdtoolkit", ""]
    lines.append(f"Дата:              {report['date']}")
    lines.append(f"Платформа:         {report['platform']}")
    lines.append(f"Каталог поставки:  {report['dist_dir'] or 'не задан (режим репозитория)'}")
    lines.append(f"Каталог-алиас:     {report.get('alias_dir') or 'не задан'}")
    lines.append(f"Префикс запуска:   {' '.join(report['runner']) or 'нет'}")
    lines.append(f"Файл пользователя: {report['mdi'] or 'не задан'}")
    for key, title in (("core", "Ядро"), ("qt", "Окно"), ("tests", "Тесты")):
        binary = report["binaries"].get(key)
        if binary:
            lines.append(f"{title + ':':<18} {binary['path']}")
            lines.append(f"{'SHA-256:':<18} {binary['sha256']}")
        else:
            lines.append(f"{title + ':':<18} не найден")
    lines.append(f"Итог:              {report['summary']}")
    lines.append("")
    for step_data in report["steps"]:
        lines.append(f"[{step_data['status']}] {step_data.get('name', '')}")
        if step_data.get("command"):
            lines.append(f"    команда: {step_data['command']}")
        if step_data.get("returncode") is not None:
            lines.append(f"    код возврата: {step_data['returncode']}")
        if step_data.get("reason"):
            lines.append(f"    причина: {step_data['reason']}")
        for check in step_data.get("checks", []) or []:
            mark = "ok" if check.get("ok") else "провал"
            label = (check.get("metric") or check.get("grid")
                     or check.get("item") or "")
            if check.get("item"):
                lines.append(f"    - {label} [{mark}]")
            else:
                lines.append(f"    - {label}: "
                             f"получено {check.get('got', check.get('n_points'))}"
                             f", ожидалось {check.get('expected', check.get('expected_n_points'))} [{mark}]")
            if check.get("reason"):
                lines.append(f"      причина: {check['reason']}")
        for variant in step_data.get("variants", []) or []:
            mark = "ok" if variant.get("ok") else "провал"
            points = variant.get("n_points")
            suffix = f": {points} точек" if points is not None else ""
            lines.append(f"    - {variant.get('variant')}{suffix} [{mark}]")
            if variant.get("total") is not None:
                lines.append(f"      тестов: {variant.get('total')}, "
                             f"провалов: {variant.get('failed')}")
            if variant.get("cwd"):
                lines.append(f"      рабочий каталог: {variant['cwd']}")
            if variant.get("reason") and not variant.get("ok"):
                lines.append(f"      причина: {variant['reason']}")
        for row in step_data.get("rows", []) or []:
            mark = "ok" if row.get("ok") else "провал"
            lines.append(f"    - {row.get('phase_id')}: {row.get('w_percent')} % "
                         f"(ожидалось {row.get('expected')} %) [{mark}]")
        if step_data.get("total") is not None:
            lines.append(f"    тестов: {step_data['total']}, "
                         f"провалов: {step_data['failed']}")
    lines.append("")
    return "\n".join(lines)


def main(argv=None) -> int:
    global RUNNER, DIST_DIR, ALIAS_DIR
    parser = argparse.ArgumentParser(
        description="Проверка распакованной Windows-поставки xrdtoolkit")
    parser.add_argument("mdi", nargs="?", default=None,
                        help="путь к файлу измерения пользователя (.mdi)")
    parser.add_argument("--dist-dir", default=None,
                        help="проверять только бинарники внутри этого каталога")
    parser.add_argument("--alias-dir", default=None,
                        help="дополнительный путь к той же поставке (например, "
                             "символическая ссылка или DOS-устройство Wine) с "
                             "именами, представимыми в ANSI-кодировке Windows. "
                             "Нужен, когда путь к поставке содержит кириллицу: "
                             "узкие пути Windows (ACP=1252) не позволяют "
                             "тест-харнесу открыть файл по такому пути")
    parser.add_argument("--runner", default="",
                        help="префикс запуска бинарников (например, wine)")
    parser.add_argument("--out", default=".", help="каталог для отчётов")
    parser.add_argument("--skip-qt", action="store_true", help="не запускать окно Qt")
    parser.add_argument("--skip-tests", action="store_true",
                        help="не запускать комплектные тесты")
    parser.add_argument("--skip-mixture", action="store_true",
                        help="не проверять смесь 70/30")
    parser.add_argument("--keep-temp", action="store_true",
                        help="не удалять временный каталог")
    args = parser.parse_args(argv)

    RUNNER = args.runner.split() if args.runner.strip() else []

    dist_dir = Path(args.dist_dir).resolve() if args.dist_dir else None
    if dist_dir is not None and not dist_dir.is_dir():
        print(f"ОШИБКА: каталог поставки не найден: {dist_dir}", file=sys.stderr)
        return 2
    DIST_DIR = dist_dir
    ALIAS_DIR = None
    if args.alias_dir:
        ALIAS_DIR = Path(args.alias_dir)
        if not ALIAS_DIR.is_dir():
            print(f"ОШИБКА: каталог-алиас не найден: {ALIAS_DIR}", file=sys.stderr)
            return 2

    # В режиме --dist-dir бинарники ищутся ТОЛЬКО внутри распакованной поставки.
    search: list[Path]
    if dist_dir is not None:
        search = [dist_dir]
    else:
        search = [ROOT / "build" / "core", ROOT / "core" / "bin",
                  ROOT / "windows_build", ROOT]

    core = find_binary(CORE_NAMES, search)
    if core is None:
        print("ОШИБКА: в поставке нет исполняемого файла ядра "
              "(xrd-core.exe)", file=sys.stderr)
        return 2
    qt = find_binary(QT_NAMES, search)
    tests = find_binary(TEST_NAMES, search)
    testdata = (invocation_path(dist_dir / "testdata")
                if dist_dir is not None else (
                    core.parent / "testdata"
                    if (core.parent / "testdata").is_dir() else None))

    mdi: Path | None = None
    if args.mdi:
        mdi = Path(args.mdi).expanduser()
        if not mdi.is_file():
            print(f"ОШИБКА: файл не найден: {mdi}", file=sys.stderr)
            return 2
        mdi = mdi.resolve()

    out_dir = Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="xrd_verify_"))
    (work / "кириллица °").mkdir(parents=True, exist_ok=True)

    steps: list[dict] = []
    try:
        if dist_dir is not None:
            steps.append(step_layout(dist_dir))
        if mdi is None:
            steps.append(step("Unicode-пути", NOT_RUN, ok=False,
                              reason="файл измерения не задан"))
            steps.append(step("Угловые сетки", NOT_RUN, ok=False,
                              reason="файл измерения не задан"))
        else:
            steps.append(step_unicode_paths(core, mdi, work))
            steps.append(step_grids(core, mdi, work))
        steps.append(step_metrics(core, work))

        if args.skip_mixture:
            steps.append(step("Смесь 70/30", SKIPPED, ok=False,
                              reason="пропущено по --skip-mixture"))
        else:
            steps.append(step_mixture(core, work, dist_dir))

        if args.skip_qt:
            steps.append(step("Окно Qt (--self-test)", SKIPPED, ok=False,
                              reason="пропущено по --skip-qt"))
        elif qt is None:
            steps.append(step("Окно Qt (--self-test)", NOT_RUN, ok=False,
                              reason="исполняемый файл окна не найден в поставке"))
        elif mdi is None:
            steps.append(step("Окно Qt (--self-test)", NOT_RUN, ok=False,
                              reason="файл измерения не задан"))
        else:
            steps.append(step_qt_self_test(qt, mdi, work))

        if args.skip_tests:
            steps.append(step("Комплектные тесты ядра", SKIPPED, ok=False,
                              reason="пропущено по --skip-tests"))
        elif tests is None:
            steps.append(step("Комплектные тесты ядра", NOT_RUN, ok=False,
                              reason="исполняемый файл тестов не найден в поставке"))
        else:
            steps.append(step_tests(
                tests, testdata, strict=dist_dir is not None, work=work,
                expected_total=(expected_tests(dist_dir) if dist_dir else None)))
            if dist_dir is not None:
                steps.append(step_autonomy(tests, dist_dir, work))
    finally:
        if not args.keep_temp:
            shutil.rmtree(work, ignore_errors=True)
        else:
            print(f"Временный каталог сохранён: {work}")

    statuses = [item["status"] for item in steps]
    all_pass = all(status == PASS for status in statuses)
    if all_pass:
        summary = "ПРОЙДЕНО"
    elif FAIL in statuses:
        summary = "ЕСТЬ ПРОВАЛЫ"
    else:
        summary = "НЕ ПОЛНОСТЬЮ (есть пропущенные или не выполненные шаги)"

    report = {
        "schema": "xrdtoolkit/verify/2",
        "date": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "platform": platform.platform(),
        "dist_dir": str(dist_dir) if dist_dir else None,
        "alias_dir": str(ALIAS_DIR) if ALIAS_DIR else None,
        "runner": RUNNER,
        "mdi": str(mdi) if mdi else None,
        "binaries": {
            "core": binary_record(core),
            "qt": binary_record(qt),
            "tests": binary_record(tests),
        },
        "summary": summary,
        "ok": all_pass,
        "steps": steps,
    }
    (out_dir / "verify_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2, default=str) + "\n",
        encoding="utf-8")
    (out_dir / "verify_report.txt").write_text(report_text(report), encoding="utf-8")

    print(report_text(report))
    print(f"Отчёты: {out_dir / 'verify_report.txt'}, {out_dir / 'verify_report.json'}")
    if not all_pass:
        print("ПРОВАЛ: не все шаги имеют статус PASS.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
