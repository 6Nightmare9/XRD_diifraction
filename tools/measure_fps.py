#!/usr/bin/env python3
"""Измерение отзывчивости окна xrdtoolkit: частота кадров при масштабировании
и перетаскивании маркеров.

Инструмент запускает собранную цель xrdtoolkit-qt-fps (Qt5) и печатает
сводку по повторам. Если дисплея нет, поднимается свой X-сервер (Xvfb) на
все повторы сразу.

Измерение отражает ту среду, в которой запущен инструмент: в Linux-песочнице
это программная отрисовка под Xvfb. На целевой рабочей станции с аппаратным
ускорением значение будет другим — измерять нужно там же.

Запуск:
    python tools/measure_fps.py                       # профиль по умолчанию
    python tools/measure_fps.py --points 20000 --repeat 3
    python tools/measure_fps.py --profile data/profil.xy --mode drag
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BINARY = ROOT / "build" / "qt" / "xrdtoolkit-qt-fps"


class Display:
    """Свой X-сервер для измерений, если переменная DISPLAY не задана."""

    def __init__(self) -> None:
        self.process: subprocess.Popen | None = None
        self.name = ""

    def __enter__(self) -> "Display":
        current = os.environ.get("DISPLAY", "")
        if current:
            self.name = current
            return self
        xvfb = shutil.which("Xvfb")
        if xvfb is None:
            raise SystemExit("ошибка: нет DISPLAY и не найден Xvfb — измерение невозможно")
        for number in range(90, 140):
            if os.path.exists(f"/tmp/.X{number}-lock"):
                continue
            socket = Path(f"/tmp/.X11-unix/X{number}")
            self.process = subprocess.Popen(
                [xvfb, f":{number}", "-screen", "0", "1600x1000x24", "-nolisten", "tcp"],
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            for _ in range(100):
                if socket.exists():
                    self.name = f":{number}"
                    return self
                if self.process.poll() is not None:
                    break
                time.sleep(0.1)
            self.process.terminate()
            self.process = None
        raise SystemExit("ошибка: не удалось запустить Xvfb")

    def __exit__(self, *args: object) -> None:
        if self.process is not None:
            self.process.terminate()
            try:
                self.process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                self.process.kill()
            self.process = None


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Измерение частоты кадров окна xrdtoolkit")
    parser.add_argument("--profile", default="", help="файл профиля (по умолчанию — синтетический)")
    parser.add_argument("--points", type=int, default=7000, help="точек в синтетическом профиле")
    parser.add_argument("--size", default="1280x860", help="размер окна, например 1280x860")
    parser.add_argument("--steps", type=int, default=20, help="шагов на каждое действие")
    parser.add_argument("--mode", default="both", choices=["zoom", "drag", "both"], help="что измерять")
    parser.add_argument("--decimation", action="store_true", help="с прореживанием экранной кривой")
    parser.add_argument("--repeat", type=int, default=3, help="число повторов измерения")
    parser.add_argument("--binary", default=str(DEFAULT_BINARY), help="путь к xrdtoolkit-qt-fps")
    parser.add_argument("--json", action="store_true", help="вывести результат в JSON")
    return parser.parse_args()


def parse_output(text: str) -> dict[str, str]:
    """Разбирает вывод программы в пары «ключ: значение»."""
    values: dict[str, str] = {}
    for line in text.splitlines():
        if ":" not in line:
            continue
        key, _, value = line.partition(":")
        values[key.strip()] = value.strip()
    return values


def run_once(binary: Path, args: argparse.Namespace, display: str) -> dict[str, str]:
    command = [str(binary),
               "--points", str(args.points),
               "--size", args.size,
               "--steps", str(args.steps),
               "--mode", args.mode]
    if args.profile:
        command += ["--profile", args.profile]
    if args.decimation:
        command += ["--decimation"]

    environment = dict(os.environ)
    environment["DISPLAY"] = display
    completed = subprocess.run(command, capture_output=True, text=True, check=False,
                               env=environment, timeout=600)
    if completed.returncode != 0:
        sys.stderr.write(completed.stdout)
        sys.stderr.write(completed.stderr)
        raise SystemExit(f"ошибка: программа измерения завершилась с кодом {completed.returncode}")
    return parse_output(completed.stdout)


def number(values: dict[str, str], key: str) -> float:
    try:
        return float(values.get(key, "0").replace(",", "."))
    except ValueError:
        return 0.0


def summary(values: list[float]) -> dict[str, float]:
    if not values:
        return {"min": 0.0, "median": 0.0, "max": 0.0}
    return {
        "min": round(min(values), 1),
        "median": round(statistics.median(values), 1),
        "max": round(max(values), 1),
    }


def main() -> int:
    args = parse_arguments()
    binary = Path(args.binary)
    if not binary.exists():
        raise SystemExit(
            "ошибка: не найден " + str(binary) + "\n"
            "соберите цель измерения: cmake -S . -B build -DCMAKE_BUILD_TYPE=Release "
            "&& cmake --build build -j --target xrdtoolkit-qt-fps"
        )

    with Display() as display:
        runs = [run_once(binary, args, display.name) for _ in range(max(1, args.repeat))]

    zoom = [number(run, "fps_zoom") for run in runs]
    drag = [number(run, "fps_drag") for run in runs]
    zoom_best = [number(run, "fps_zoom_best") for run in runs]
    drag_best = [number(run, "fps_drag_best") for run in runs]
    total = [number(run, "fps_total") for run in runs]
    points = [number(run, "points_total") for run in runs]
    frames = [number(run, "frames_total") for run in runs]

    result = {
        "binary": str(binary),
        "points_total": int(points[0]) if points else 0,
        "frames_total": int(frames[0]) if frames else 0,
        "zoom": summary(zoom),
        "drag": summary(drag),
        "zoom_best": summary(zoom_best),
        "drag_best": summary(drag_best),
        "total": summary(total),
        "runs": runs,
    }

    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
        return 0

    print("=== Отзывчивость окна xrdtoolkit (Qt5) ===")
    print(f"программа:       {binary}")
    print(f"размер профиля:  {result['points_total']} точек")
    print(f"перерисовок:     {result['frames_total']}")
    print(f"повторов:        {len(runs)}, шагов на действие: {args.steps}")
    print(f"прореживание:    {'включено' if args.decimation else 'выключено'}")
    print("")
    print("частота кадров, кадр/с")
    print(f"  масштабирование:    мин {result['zoom']['min']:>6}  "
          f"медиана {result['zoom']['median']:>6}  макс {result['zoom']['max']:>6}")
    print(f"  перетаскивание:     мин {result['drag']['min']:>6}  "
          f"медиана {result['drag']['median']:>6}  макс {result['drag']['max']:>6}")
    print(f"  всё вместе:         мин {result['total']['min']:>6}  "
          f"медиана {result['total']['median']:>6}  макс {result['total']['max']:>6}")
    print("")
    print("тот же замер по лучшему кадру (без помех от других процессов)")
    print(f"  масштабирование:    {result['zoom_best']['max']:>6} кадр/с")
    print(f"  перетаскивание:     {result['drag_best']['max']:>6} кадр/с")
    print("")
    print("Измерение выполнено в той же среде, где запущен инструмент")
    print("(в Linux-песочнице — программная отрисовка под Xvfb, без аппаратного")
    print("ускорения); на рабочей станции с GPU значение будет другим.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
