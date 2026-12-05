"""Снимки нативного окна (tkinter) для документации.

Скрипт запускается **внутри** X-сессии (Xvfb на CI, обычный дисплей на
рабочей машине), создаёт окно, добавляет демонстрационные данные,
досчитывает очередь и снимает окно утилитами ``xwd`` (ImageMagick).

Запуск:
    xvfb-run -a python tools/make_desktop_screenshot.py --out docs/images
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _require(tool: str) -> str | None:
    return shutil.which(tool)


def capture(app, out_path: Path) -> None:
    """Снимает окно приложения в PNG (через xwd + convert или import)."""
    xwd = _require("xwd")
    convert = _require("convert")
    grab = _require("import")
    if not ((xwd and convert) or grab):
        raise SystemExit("не найдены утилиты xwd/convert или import")
    app.root.update_idletasks()
    app.root.update()
    x = app.root.winfo_rootx()
    y = app.root.winfo_rooty()
    width = app.root.winfo_width()
    height = app.root.winfo_height()
    crop = f"{width}x{height}+{x}+{y}"
    if xwd and convert:
        with tempfile.TemporaryDirectory() as tmp:
            dump = Path(tmp) / "window.xwd"
            with dump.open("wb") as handle:
                subprocess.run([xwd, "-root", "-silent"], stdout=handle, check=True)
            subprocess.run(
                [convert, str(dump), "-crop", crop, "+repage", str(out_path)],
                check=True,
            )
    else:
        subprocess.run(
            [grab, "-window", "root", "-crop", crop, "+repage", str(out_path)],
            check=True,
        )
    print(f"Снимок: {out_path} ({width}×{height})")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Снимки нативного окна xrdtoolkit")
    parser.add_argument("--out", default="docs/images", help="каталог для снимков")
    parser.add_argument("--work-dir", default=None, help="каталог результатов")
    parser.add_argument("--height", type=int, default=1180,
                        help="высота окна для снимка (по умолчанию 1180)")
    parser.add_argument("--no-process", action="store_true",
                        help="не обрабатывать очередь (только вкладка «Обработка»)")
    args = parser.parse_args(argv)

    if not os.environ.get("DISPLAY"):
        raise SystemExit("нет DISPLAY — запустите через xvfb-run")

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    work_dir = Path(args.work_dir) if args.work_dir else ROOT / "out" / "desktop_shots"
    shutil.rmtree(work_dir, ignore_errors=True)

    from xrdtoolkit.desktop.app import DesktopApp

    app = DesktopApp(work_dir=str(work_dir))
    app.root.geometry(f"1360x{args.height}+0+0")
    app.root.update()
    app.root.update_idletasks()

    # --- очередь файлов в левой панели --------------------------------------
    app._add_demo()
    app.left_notebook.select(app.tab_files)
    app.root.update()
    time.sleep(0.6)
    capture(app, out_dir / "desktop_main.png")

    if args.no_process:
        app._on_close()
        return 0

    # --- обработка и сопоставление -------------------------------------------
    app._start()
    deadline = time.time() + 900
    while time.time() < deadline:
        app.root.update()
        state = app.session.state()
        if not app._batch_active and not state.get("busy"):
            break
        time.sleep(0.2)
    app.root.update()
    time.sleep(0.5)

    selection = app.queue_tree.get_children()
    if selection:
        # берём первый успешно обработанный образец (демо-файл намеренно
        # повреждён — на нём результата нет)
        chosen = None
        for item in app.session.state()["items"]:
            if item.get("status") == "done" and item.get("id") in selection:
                chosen = item["id"]
                break
        if chosen is None:
            chosen = selection[0]
        app.queue_tree.selection_set(chosen)
        app._open_result()
        app.root.update()
        # перекрестие на главном пике — так видно отсчёт 2θ и d
        view = app.match_panel.view
        data = app.match_panel.data
        if data is not None and data.phases and data.phases[0].lines:
            peak = max(data.phases[0].lines, key=lambda line: line.intensity)
            view.event_generate("<Motion>", x=view._data_to_canvas_x(peak.two_theta),
                                 y=120)
            app.root.update()
        time.sleep(0.8)
        capture(app, out_dir / "desktop_result.png")

    # --- вкладка «Расчёт по составу» ---------------------------------------
    tab = app.tab_theory
    app.notebook.select(app.tab_theory_area)
    tab.formula_var.set("CaCO3")
    tab.group_var.set("167")
    tab._on_group_change()
    tab.cell_vars["a"].set("4.99")
    tab.cell_vars["c"].set("17.06")
    tab.calculate()
    app.root.update()
    time.sleep(0.8)
    capture(app, out_dir / "desktop_theory.png")
    app.notebook.select(app.tab_result)
    app.left_notebook.select(app.tab_process)
    app.root.update()

    app._on_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
