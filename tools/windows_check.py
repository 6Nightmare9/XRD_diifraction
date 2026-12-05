#!/usr/bin/env python3
"""Проверка поставки xrdtoolkit на Windows. Запускает пользователь, логи присылает обратно.

Скрипт ничего не устанавливает и не меняет в системе: он только собирает,
запускает и записывает команды, коды возврата и числа.

Запуск из распакованного архива:

    python tools\\windows_check.py --mdi "C:\\Users\\Nightmare\\Desktop\\Новая папка (5)\\SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi"

Полезные ключи:

    --out windows_check      каталог для логов и отчётов (по умолчанию windows_check)
    --skip-build             не пересобирать, использовать готовые бинарники
    --skip-qt                не собирать и не проверять окно на Qt5
    --skip-launchers         не запускать start_gui.bat / start_desktop.bat
    --expected-first 178 --expected-last 37
                             ожидаемые первая и последняя интенсивности реального файла

Что проверяется:

1. окружение (версии Python, CMake, компилятора, Qt);
2. окончания строк обоих .bat — должны быть CRLF;
3. сборка ядра и ctest из корня сборки (--no-tests=error);
4. полная сборка с Qt и, если доступен windeployqt, сборка Windows-поставки окна;
5. импорт реального .mdi через CLI — обязательные утверждения;
6. смесь 70/30 — массовые доли (ошибка не больше 5 процентных пунктов);
7. самопроверка окна Qt (--self-test) с отчётом;
8. запуск start_gui.bat (HTTP-ответ) и start_desktop.bat (появление процесса окна).

Итог: windows_check/report.txt (читаемый лог) и windows_check/report.json (машиночитаемая сводка).
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
IS_WINDOWS = platform.system().lower().startswith("win")


# --- вспомогательные функции ---------------------------------------------------


def run(command: list[str] | str, cwd: Path | None = None, timeout: int = 1800,
        shell: bool = False) -> dict:
    """Запускает команду и возвращает код возврата, stdout и stderr."""
    if isinstance(command, list):
        printable = " ".join(command)
    else:
        printable = command
    record = {"command": printable, "cwd": str(cwd or ROOT)}
    try:
        proc = subprocess.run(command, cwd=str(cwd or ROOT), capture_output=True, text=True,
                              encoding="utf-8", errors="replace", timeout=timeout, shell=shell)
        record.update({"returncode": proc.returncode,
                       "stdout": proc.stdout[-20000:],
                       "stderr": proc.stderr[-20000:]})
    except FileNotFoundError as exc:
        record.update({"returncode": 127, "stdout": "", "stderr": f"команда не найдена: {exc}"})
    except subprocess.TimeoutExpired as exc:
        record.update({"returncode": 124, "stdout": (exc.stdout or "")[-20000:] if exc.stdout else "",
                       "stderr": f"превышено время ожидания {timeout} с"})
    except Exception as exc:  # noqa: BLE001 — в отчёте важнее текст, чем тип
        record.update({"returncode": 1, "stdout": "", "stderr": f"ошибка запуска: {exc}"})
    return record


def tool_version(command: list[str]) -> str:
    """Первая строка версии инструмента либо причина, почему её получить не удалось."""
    record = run(command, timeout=60)
    text = (record["stdout"] or record["stderr"] or "").strip().splitlines()
    if record["returncode"] == 127:
        return "не найден"
    return text[0][:200] if text else f"нет вывода (код {record['returncode']})"


def find_binary(candidates: list[Path]) -> Path | None:
    for path in candidates:
        if path.exists():
            return path
    return None


#: Предпочитать свежую сборку (build/) поставочным бинарникам (core/bin, qt/bin).
#: Иначе проверка может запустить старый файл и дать ложную ошибку.
PREFER_BUILD = True


def core_binary() -> Path | None:
    name = "xrd-core.exe" if IS_WINDOWS else "xrd-core"
    order = [ROOT / "build" / "core" / name,
             ROOT / "core" / "bin" / name,
             ROOT / "build_core" / name]
    if not PREFER_BUILD:
        order = [ROOT / "core" / "bin" / name,
                 ROOT / "build" / "core" / name,
                 ROOT / "build_core" / name]
    return find_binary(order)


def qt_binary() -> Path | None:
    name = "xrdtoolkit-qt.exe" if IS_WINDOWS else "xrdtoolkit-qt"
    order = [ROOT / "build" / "qt" / name, ROOT / "qt" / "bin" / name]
    if not PREFER_BUILD:
        order = [ROOT / "qt" / "bin" / name, ROOT / "build" / "qt" / name]
    return find_binary(order)


# --- шаги проверки -------------------------------------------------------------


def step_environment() -> dict:
    tools = {
        "python": [sys.executable, "--version"],
        "cmake": ["cmake", "--version"],
        "ctest": ["ctest", "--version"],
        "g++": ["g++", "--version"],
        "clang++": ["clang++", "--version"],
        "cl": ["cl"],
        "mingw": ["x86_64-w64-mingw32-g++", "--version"],
        "qmake": ["qmake", "-v"],
        "windeployqt": ["windeployqt", "--help"],
        "ninja": ["ninja", "--version"],
    }
    versions = {name: tool_version(cmd) for name, cmd in tools.items()}
    return {"ok": True, "platform": platform.platform(),
            "python_executable": sys.executable, "tools": versions}


def step_line_endings() -> dict:
    """Оба .bat в поставке должны иметь окончания строк CRLF."""
    files = sorted(ROOT.glob("*.bat")) + sorted((ROOT / "tools").glob("*.bat"))
    details = []
    ok = True
    for path in files:
        data = path.read_bytes()
        crlf = data.count(b"\r\n")
        lf_only = data.count(b"\n") - crlf
        good = lf_only == 0 and crlf > 0
        ok = ok and good
        details.append({"file": str(path.relative_to(ROOT)), "crlf": crlf,
                        "lf_without_cr": lf_only, "ok": good})
    if not files:
        return {"ok": False, "details": [], "note": "в поставке нет ни одного .bat"}
    return {"ok": ok, "details": details}


def step_build_core(skip: bool) -> dict:
    """Сборка ядра и ctest из корня сборки."""
    build = ROOT / "build"
    if skip:
        return {"ok": True, "skipped": True, "note": "сборка пропущена по --skip-build"}
    configure = run(["cmake", "-S", str(ROOT), "-B", str(build), "-DCMAKE_BUILD_TYPE=Release"])
    if configure["returncode"] != 0:
        return {"ok": False, "configure": configure}
    build_run = run(["cmake", "--build", str(build), "--parallel"])
    if build_run["returncode"] != 0:
        return {"ok": False, "configure": configure, "build": build_run}
    ctest = run(["ctest", "--test-dir", str(build), "--output-on-failure", "--no-tests=error"])
    tests = None
    for line in (ctest["stdout"] or "").splitlines():
        if "tests passed" in line or "tests failed" in line:
            tests = line.strip()
    return {"ok": ctest["returncode"] == 0, "configure": configure, "build": build_run,
            "ctest": ctest, "ctest_summary": tests}


def step_build_qt(skip: bool) -> dict:
    """Полная сборка с Qt и, при наличии windeployqt, сборка Windows-поставки окна."""
    if skip:
        return {"ok": True, "skipped": True, "note": "Qt пропущен по --skip-qt"}
    build = ROOT / "build"
    result: dict = {}
    configure = run(["cmake", "-S", str(ROOT), "-B", str(build), "-DCMAKE_BUILD_TYPE=Release"])
    result["configure"] = configure
    if configure["returncode"] != 0:
        result.update({"ok": False, "note": "конфигурация с Qt не выполнена (Qt5 не установлен?)"})
        return result
    build_run = run(["cmake", "--build", str(build), "--parallel"])
    result["build"] = build_run
    binary = qt_binary()
    result["binary"] = str(binary) if binary else None
    result["ok"] = build_run["returncode"] == 0 and binary is not None
    if IS_WINDOWS and binary is not None:
        deploy_dir = ROOT / "windows_check" / "qt_deploy"
        deploy_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(binary, deploy_dir / binary.name)
        deploy = run(["windeployqt", "--release", "--no-translations", str(deploy_dir / binary.name)])
        result["windeployqt"] = deploy
        result["deploy_dir"] = str(deploy_dir)
        result["deployed_files"] = len(list(deploy_dir.glob("*")))
    return result


def step_windows_qt_delivery(out_dir: Path, mdi: Path | None, skip: bool) -> dict:
    """Запуск уже собранной Windows-поставки окна (windows_build/)."""
    if skip:
        return {"ok": True, "skipped": True, "note": "окно пропущено по --skip-qt"}
    if not IS_WINDOWS:
        return {"ok": True, "skipped": True,
                "note": "Windows-поставка окна проверяется только на Windows"}
    binary = ROOT / "windows_build" / "xrdtoolkit-qt.exe"
    if not binary.exists():
        return {"ok": False,
                "note": "в поставке нет windows_build/xrdtoolkit-qt.exe — соберите его "
                        "командой QT_WIN=<путь к Qt5 для Windows> sh tools/build_qt_windows.sh"}
    profile = mdi if mdi is not None and mdi.exists() else ROOT / "examples" / "data" / "demo_mix_70_30.xy"
    report = out_dir / "qt_delivery_report.json"
    record = run([str(binary), "--self-test", str(profile),
                  "--model", str(out_dir / "mixture_phases.json"),
                  "--report", str(report)])
    if record["returncode"] != 0:
        return {"ok": False, "command": record,
                "note": "самопроверка поставки окна завершилась ошибкой"}
    try:
        data = json.loads(report.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "command": record, "note": f"отчёт не прочитан: {exc}"}
    phases = ((data.get("refinement") or {}).get("phases")) or []
    return {"ok": True, "command": record, "phases": phases,
            "metrics": (data.get("refinement") or {}).get("metrics")}


def step_mdi_import(mdi: Path | None, expected: dict) -> dict:
    """Читает реальный .mdi через CLI и проверяет обязательные утверждения."""
    binary = core_binary()
    if binary is None:
        return {"ok": False, "note": "не найден исполняемый файл ядра (core/bin/xrd-core)"}
    if mdi is None:
        return {"ok": False, "note": "не передан путь к реальному .mdi (--mdi)"}
    if not mdi.exists():
        return {"ok": False, "note": f"файл не найден: {mdi}"}
    out = ROOT / "windows_check" / "profile_real.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    record = run([str(binary), "profile", "--input", str(mdi), "--out", str(out)])
    if record["returncode"] != 0:
        return {"ok": False, "command": record, "note": "команда profile завершилась ошибкой"}
    try:
        data = json.loads(out.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "command": record, "note": f"не удалось прочитать JSON: {exc}"}

    two_theta = data.get("two_theta_deg") or []
    intensity = data.get("intensity") or []
    wavelength = (data.get("wavelength") or {}).get("components") or [{}]
    tail = data.get("tail") or {}
    checks = []

    def add(name: str, got, want, tolerance: float | None = None) -> None:
        if want is None:
            ok = got is None
        elif tolerance is None:
            ok = got == want
        else:
            ok = got is not None and abs(float(got) - float(want)) <= tolerance
        checks.append({"check": name, "got": got, "expected": want, "ok": ok})

    add("число точек", data.get("n_points"), expected["n_points"])
    add("первый угол 2θ, °", two_theta[0] if two_theta else None, expected["first_angle"], 1e-6)
    add("последний угол 2θ, °", two_theta[-1] if two_theta else None, expected["last_angle"], 1e-6)
    add("шаг, °", data.get("step_deg"), expected["step"], 1e-9)
    add("первая интенсивность", intensity[0] if intensity else None, expected["first_intensity"])
    add("последняя интенсивность", intensity[-1] if intensity else None, expected["last_intensity"])
    add("длина волны из заголовка, Å",
        wavelength[0].get("wavelength_A") if wavelength else None, expected["wavelength"], 1e-6)
    add("неопределённости отсутствуют", data.get("sigma"), None)
    add("хвост присутствует", tail.get("present"), True)
    # хвост сравнивается численно: в реальном файле это «-1. 0. 0.»,
    # в каноническом варианте — «-1 0 0»
    tail_numbers = []
    for token in str(tail.get("raw", "")).replace(".", " ").split():
        try:
            tail_numbers.append(float(token))
        except ValueError:
            continue
    add("хвост равен -1 0 0", tail_numbers[:3] == [-1.0, 0.0, 0.0], True)
    add("хвост исключён из профиля", len(two_theta), expected["n_points"])
    return {"ok": all(item["ok"] for item in checks), "checks": checks,
            "header_lines": (data.get("source") or {}).get("header_lines"),
            "sigma_reason": data.get("sigma_reason"), "warnings": data.get("warnings")}


def step_mixture(out_dir: Path) -> dict:
    """Смесь 70/30: массовые доли должны отличаться от истинных не больше чем на 5 п.п."""
    binary = core_binary()
    if binary is None:
        return {"ok": False, "note": "не найден исполняемый файл ядра"}
    profile = ROOT / "examples" / "data" / "demo_mix_70_30.xy"
    model = ROOT / "examples" / "models" / "model_mix.json"
    if not profile.exists() or not model.exists():
        return {"ok": False, "note": "в поставке нет демо-данных смеси 70/30"}
    phases = json.loads(model.read_text(encoding="utf-8"))
    rir = {"SYN-NACL": 100.0, "SYN-QZ": 46.0}
    payload = {"phases": []}
    for phase in phases["phases"]:
        cell = phase.get("cell") or {}
        item = {
            "phase_id": phase["phase_id"], "name": phase.get("name", ""),
            "source": "windows_check", "system": phase.get("crystal_system", "cubic"),
            "cell": {"a": cell.get("a", 1.0), "b": cell.get("b", cell.get("a", 1.0)),
                     "c": cell.get("c", cell.get("a", 1.0)),
                     "alpha": cell.get("alpha", 90.0), "beta": cell.get("beta", 90.0),
                     "gamma": cell.get("gamma", 90.0)},
            "hkl": phase["hkl"], "reference_intensities": phase["reference_intensities"],
        }
        if phase["phase_id"] in rir:
            item["rir"] = {"value": rir[phase["phase_id"]]}
        payload["phases"].append(item)
    phases_path = out_dir / "mixture_phases.json"
    phases_path.parent.mkdir(parents=True, exist_ok=True)
    phases_path.write_text(json.dumps(payload, ensure_ascii=False, indent=1), encoding="utf-8")
    report_path = out_dir / "mixture_refine.json"
    record = run([str(binary), "refine", "--input", str(profile), "--phases", str(phases_path),
                  "--out", str(report_path)])
    if record["returncode"] != 0:
        return {"ok": False, "command": record}
    data = json.loads(report_path.read_text(encoding="utf-8"))
    truth = {"SYN-NACL": 70.0, "SYN-QZ": 30.0}
    rows = []
    ok = True
    for phase in data.get("phases", []):
        got = phase.get("w_percent")
        want = truth.get(phase["phase_id"])
        good = got is not None and want is not None and abs(float(got) - want) <= 5.0
        ok = ok and good
        rows.append({"phase_id": phase["phase_id"], "w_percent": got, "truth": want,
                     "status": phase.get("quant_status"), "reason": phase.get("quant_reason"),
                     "ok": good})
    metrics = data.get("metrics") or {}
    return {"ok": ok, "rows": rows, "Rwp": metrics.get("Rwp"), "Rp": metrics.get("Rp"),
            "quantification": data.get("quantification")}


def step_qt_self_test(mdi: Path | None, out_dir: Path, skip: bool) -> dict:
    """Самопроверка окна Qt: профиль → фон → пики → уточнение → отчёт."""
    if skip:
        return {"ok": True, "skipped": True, "note": "окно пропущено по --skip-qt"}
    binary = qt_binary()
    if binary is None:
        return {"ok": False, "note": "не найден исполняемый файл окна (qt/bin/xrdtoolkit-qt)"}
    profile = mdi if mdi is not None and mdi.exists() else ROOT / "examples" / "data" / "demo_mix_70_30.xy"
    report = out_dir / "qt_report.json"
    record = run([str(binary), "--self-test", str(profile),
                  "--model", str(out_dir / "mixture_phases.json"),
                  "--report", str(report)])
    if record["returncode"] != 0:
        return {"ok": False, "command": record, "note": "самопроверка окна завершилась ошибкой"}
    try:
        data = json.loads(report.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "command": record, "note": f"отчёт окна не прочитан: {exc}"}
    phases = ((data.get("refinement") or {}).get("phases")) or []
    return {"ok": True, "command": record, "phases": phases,
            "metrics": (data.get("refinement") or {}).get("metrics"),
            "quantification": data.get("quantification")}


def step_launchers(skip: bool, out_dir: Path) -> dict:
    """Запуск start_gui.bat (HTTP-ответ) и start_desktop.bat (процесс окна)."""
    if skip:
        return {"ok": True, "skipped": True, "note": "лаунчеры пропущены по --skip-launchers"}
    if not IS_WINDOWS:
        return {"ok": True, "skipped": True,
                "note": "лаунчеры проверяются только на Windows"}
    result: dict = {"ok": True}
    web = ROOT / "start_gui.bat"
    desktop = ROOT / "start_desktop.bat"

    if web.exists():
        log = open(out_dir / "start_gui.log", "w", encoding="utf-8", errors="replace")
        proc = subprocess.Popen(["cmd", "/c", str(web)], cwd=str(ROOT), stdout=log, stderr=log,
                                creationflags=getattr(subprocess, "CREATE_NEW_CONSOLE", 0))
        http_ok = False
        http_status = None
        deadline = time.time() + 45
        while time.time() < deadline:
            try:
                with urllib.request.urlopen("http://127.0.0.1:8765/", timeout=3) as response:
                    http_status = response.status
                    http_ok = 200 <= response.status < 400
                    break
            except (urllib.error.URLError, OSError):
                time.sleep(1)
        try:
            subprocess.run(["taskkill", "/T", "/F", "/PID", str(proc.pid)],
                           capture_output=True, text=True, timeout=30)
        except Exception:  # noqa: BLE001
            pass
        log.close()
        result["web"] = {"ok": http_ok, "http_status": http_status, "log": "start_gui.log"}
        result["ok"] = result["ok"] and http_ok
    else:
        result["web"] = {"ok": False, "note": "start_gui.bat не найден"}
        result["ok"] = False

    if desktop.exists():
        log = open(out_dir / "start_desktop.log", "w", encoding="utf-8", errors="replace")
        proc = subprocess.Popen(["cmd", "/c", str(desktop)], cwd=str(ROOT), stdout=log, stderr=log,
                                creationflags=getattr(subprocess, "CREATE_NEW_CONSOLE", 0))
        time.sleep(8)
        listing = run(["powershell", "-NoProfile", "-Command",
                       "Get-CimInstance Win32_Process -Filter \"Name like 'python%'\" | "
                       "Select-Object ProcessId,CommandLine | ConvertTo-Json -Depth 2"], timeout=60)
        found = "xrdtoolkit.desktop" in (listing["stdout"] or "") or "desktop" in (listing["stdout"] or "")
        try:
            subprocess.run(["taskkill", "/T", "/F", "/PID", str(proc.pid)],
                           capture_output=True, text=True, timeout=30)
        except Exception:  # noqa: BLE001
            pass
        log.close()
        result["desktop"] = {"ok": found, "process_listing": (listing["stdout"] or "")[-4000:],
                             "log": "start_desktop.log"}
        result["ok"] = result["ok"] and found
    else:
        result["desktop"] = {"ok": False, "note": "start_desktop.bat не найден"}
        result["ok"] = False
    return result


# --- основная программа --------------------------------------------------------


def main() -> int:
    parser = argparse.ArgumentParser(description="Проверка поставки xrdtoolkit на Windows")
    parser.add_argument("--mdi", default="", help="путь к реальному файлу .mdi")
    parser.add_argument("--out", default="windows_check", help="каталог для логов и отчётов")
    parser.add_argument("--skip-build", action="store_true", help="не пересобирать")
    parser.add_argument("--skip-qt", action="store_true", help="не собирать и не проверять окно")
    parser.add_argument("--skip-launchers", action="store_true", help="не запускать .bat")
    parser.add_argument("--expected-points", type=int, default=4501)
    parser.add_argument("--expected-first-angle", type=float, default=5.0)
    parser.add_argument("--expected-last-angle", type=float, default=95.0)
    parser.add_argument("--expected-step", type=float, default=0.02)
    parser.add_argument("--expected-first", type=float, default=178.0)
    parser.add_argument("--expected-last", type=float, default=37.0)
    parser.add_argument("--expected-wavelength", type=float, default=1.54184)
    args = parser.parse_args()

    global PREFER_BUILD
    PREFER_BUILD = not args.skip_build

    out_dir = (ROOT / args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    mdi = Path(args.mdi) if args.mdi else None

    expected = {
        "n_points": args.expected_points,
        "first_angle": args.expected_first_angle,
        "last_angle": args.expected_last_angle,
        "step": args.expected_step,
        "first_intensity": args.expected_first,
        "last_intensity": args.expected_last,
        "wavelength": args.expected_wavelength,
    }

    steps: list[tuple[str, dict]] = []
    steps.append(("окружение", step_environment()))
    steps.append(("окончания строк .bat", step_line_endings()))
    steps.append(("сборка ядра и ctest", step_build_core(args.skip_build)))
    steps.append(("сборка с Qt", step_build_qt(args.skip_qt)))
    steps.append(("Windows-поставка окна", step_windows_qt_delivery(out_dir, mdi, args.skip_qt)))
    steps.append(("импорт реального .mdi", step_mdi_import(mdi, expected)))
    steps.append(("смесь 70/30", step_mixture(out_dir)))
    steps.append(("самопроверка окна", step_qt_self_test(mdi, out_dir, args.skip_qt)))
    steps.append(("лаунчеры .bat", step_launchers(args.skip_launchers, out_dir)))

    report = {"created": time.strftime("%Y-%m-%dT%H:%M:%S"),
              "root": str(ROOT), "platform": platform.platform(),
              "mdi": str(mdi) if mdi else None,
              "steps": {name: value for name, value in steps}}
    (out_dir / "report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2),
                                         encoding="utf-8")

    lines = ["Проверка поставки xrdtoolkit", "=" * 60,
             f"каталог: {ROOT}", f"платформа: {platform.platform()}",
             f"реальный .mdi: {mdi if mdi else 'не передан'}", ""]
    failed = []
    for name, value in steps:
        ok = bool(value.get("ok"))
        note = value.get("note", "")
        lines.append(f"[{'OK' if ok else 'ОШИБКА'}] {name}" + (f" — {note}" if note else ""))
        if not ok:
            failed.append(name)
        for key in ("checks", "rows", "details"):
            for item in value.get(key, []) or []:
                lines.append("    " + json.dumps(item, ensure_ascii=False))
        for key in ("ctest_summary", "Rwp", "Rp"):
            if value.get(key) is not None:
                lines.append(f"    {key}: {value[key]}")
    lines.append("")
    lines.append(f"Итог: {'все шаги пройдены' if not failed else 'есть ошибки: ' + ', '.join(failed)}")
    text = "\n".join(lines) + "\n"
    (out_dir / "report.txt").write_text(text, encoding="utf-8")
    print(text)
    print(f"Логи: {out_dir}")
    return 0 if not failed else 1


if __name__ == "__main__":
    raise SystemExit(main())
