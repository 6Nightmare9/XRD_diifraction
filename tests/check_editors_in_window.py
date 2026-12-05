"""Проверка редакторов фона и пиков в нативном окне (xvfb).

Скрипт обрабатывает демонстрационный образец, включает режим правки опор,
добавляет и перетаскивает опорную точку, вычитает фон, включает режим
правки пиков, меняет FWHM и проверяет, что правки сохранились в файле
проекта и восстановились при повторном открытии.

Запуск:
    xvfb-run -a .venv/bin/python tests/check_editors_in_window.py
"""

from __future__ import annotations

import json
import shutil
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

DEMO = ROOT / "examples" / "data" / "demo_mix_70_30.xy"


def wait_idle(app, timeout: float = 600.0) -> None:
    """Ждёт окончания обработки очереди."""
    deadline = time.time() + timeout
    while time.time() < deadline:
        state = app.session.state()
        finished = all(item["status"] in ("done", "failed", "error")
                       for item in state["items"])
        if not state["busy"] and finished:
            return
        app.root.update()
        time.sleep(0.1)
    raise RuntimeError("обработка не завершилась")


def main() -> int:
    from xrdtoolkit.desktop.app import DesktopApp

    work = Path(tempfile.mkdtemp(prefix="xrd-editors-"))
    app = DesktopApp(work_dir=str(work / "work"))
    try:
        app.root.update()
        app.session.add_items([{"name": DEMO.name, "path": str(DEMO)}])
        app.mode_var.set("identify")
        app._start()
        wait_idle(app)
        item = app.session.state()["items"][0]
        app.queue_tree.selection_set(item["id"])
        app._open_result()
        app.root.update()
        app.root.update_idletasks()
        panel = app.match_panel
        view = panel.view
        print(f"результаты: {item['result_dir']}")
        print(f"фаз в виде: {len(panel.data.phases)}")
        print(f"слои: raw={len(panel.raw_profile())}, "
              f"фон={len(panel.background_profile())}, "
              f"скорректированный={len(panel.corrected_profile())}")
        print(f"пиков в редакторе: {len(panel.peak_editor.peaks())}")
        print(f"опорных точек: {len(panel.background_editor.anchors())}")

        # --- 1. режим правки опор -----------------------------------------
        panel.toggle_anchor_mode()
        app.root.update()
        print(f"кнопка «Править опорные точки» нажата: "
              f"{panel.btn_anchors.instate(['selected'])}")
        peak_button_state = panel.btn_peaks.instate(["selected"])
        print(f"кнопка «Редактировать пики» нажата: {peak_button_state}")

        # щелчок по графику — новая опорная точка
        px = view.data_to_canvas_x(25.0)
        py = view.data_to_canvas_y(200.0)
        view.event_generate("<Button-1>", x=px, y=py)
        view.event_generate("<ButtonRelease-1>", x=px, y=py)
        app.root.update()
        anchors = panel.background_editor.anchors()
        print(f"после щелчка опорных точек: {len(anchors)}")
        if anchors:
            anchor = anchors[0]
            print(f"  опора: 2θ={anchor['two_theta_deg']:.3f}°, "
                  f"I={anchor['intensity']:.1f}")
            # перетаскиваем маркер: нажатие на маркер, движение, отпускание
            marker_x = view.data_to_canvas_x(anchor["two_theta_deg"])
            marker_y = view.data_to_canvas_y(anchor["intensity"])
            new_px = view.data_to_canvas_x(28.0)
            new_py = view.data_to_canvas_y(600.0)
            view.event_generate("<Button-1>", x=marker_x, y=marker_y)
            view.event_generate("<B1-Motion>", x=new_px, y=new_py)
            view.event_generate("<ButtonRelease-1>", x=new_px, y=new_py)
            app.root.update()
            moved = panel.background_editor.anchors()[0]
            print(f"  после перетаскивания: 2θ={moved['two_theta_deg']:.3f}°, "
                  f"I={moved['intensity']:.1f}")

        # --- проверка: после выхода из режима перекрестие работает --------
        panel.toggle_anchor_mode()
        app.root.update()
        view.event_generate("<Motion>", x=view.data_to_canvas_x(30.0), y=120)
        app.root.update()
        print(f"после выхода из режима правки перекрестие: "
              f"«{panel.cursor_text}»")
        panel.toggle_anchor_mode()
        app.root.update()

        # --- 2. вычитание фона --------------------------------------------
        panel.detect_background()
        app.root.update()
        print(f"фон определён: {len(panel.background_profile())} точек, "
              f"максимум {max(panel.background_profile()):.1f}")
        print(f"кривая фона в слое «поверх»: "
              f"{len(view.find_withtag('bg_curve'))} элементов")
        print(f"показан слой: {panel._display} "
              f"(исходный сигнал: {panel._display == 'raw'})")
        before = panel.corrected_profile()
        panel.subtract_background()
        app.root.update()
        corrected = panel.corrected_profile()
        raw = panel.raw_profile()
        print(f"фон вычтен: скорректированный максимум "
              f"{max(corrected):.1f} (исходный {max(raw):.1f})")
        print(f"статус панели: «{panel._status_var.get()}»")
        print(f"подсказка: «{panel.hint_var.get()}»")
        print(f"пиков после пересчёта: {len(panel.peak_editor.peaks())}")

        # --- 3. режим правки пиков -----------------------------------------
        panel.toggle_peak_mode()
        app.root.update()
        print(f"кнопка «Редактировать пики» нажата: "
              f"{panel.btn_peaks.instate(['selected'])}")
        print(f"кнопка «Править опорные точки» нажата: "
              f"{panel.btn_anchors.instate(['selected'])}")
        overlay_items = view.find_withtag("overlay")
        print(f"элементов в слое «поверх»: {len(overlay_items)}")

        peaks = panel.peak_editor.peaks()
        if peaks:
            index = 0
            before_fwhm = peaks[index]["fwhm_deg"]
            before_source = peaks[index]["source"]
            panel.peak_editor.set_fwhm(index, before_fwhm + 0.25)
            app.root.update()
            after = panel.peak_editor.peaks()[index]
            print(f"пик {index}: 2θ={after['two_theta_deg']:.3f}°, "
                  f"FWHM {before_fwhm:.4f} → {after['fwhm_deg']:.4f}°, "
                  f"source {before_source} → {after['source']}, "
                  f"fwhm_source {after['fwhm_source']}")

            # перетаскивание метки ширины
            peak = panel.peak_editor.peaks()[index]
            marker_x = view.data_to_canvas_x(
                peak["two_theta_deg"] + 0.5 * peak["fwhm_deg"])
            marker_y = view.data_to_canvas_y(0.5 * peak["intensity"])
            target_x = view.data_to_canvas_x(
                peak["two_theta_deg"] + 0.5 * peak["fwhm_deg"] + 0.2)
            view.event_generate("<Button-1>", x=marker_x, y=marker_y)
            view.event_generate("<B1-Motion>", x=target_x, y=marker_y)
            view.event_generate("<ButtonRelease-1>", x=target_x, y=marker_y)
            app.root.update()
            dragged = panel.peak_editor.peaks()[index]
            print(f"  после перетаскивания метки: FWHM "
                  f"{dragged['fwhm_deg']:.4f}°")

        # --- 4. отмена и повтор --------------------------------------------
        if panel.peak_editor.can_undo():
            panel.undo_edit()
            app.root.update()
            print(f"после отмены FWHM: "
                  f"{panel.peak_editor.peaks()[0]['fwhm_deg']:.4f}°")
            panel.redo_edit()
            app.root.update()
            print(f"после повтора FWHM: "
                  f"{panel.peak_editor.peaks()[0]['fwhm_deg']:.4f}°")

        # --- 5. файл проекта ------------------------------------------------
        project = panel.project_path()
        print(f"файл проекта: {project}")
        if project and project.exists():
            payload = json.loads(project.read_text(encoding="utf-8"))
            print(f"  опорных точек в файле: "
                  f"{len(payload['background']['anchors'])}")
            print(f"  сплайн: {payload['background']['spline']}")
            print(f"  ручных пиков в файле: {len(payload['peaks'])}")
        else:
            print("  файл проекта не создан!")

        # --- 6. восстановление при повторном открытии -----------------------
        anchors_before = panel.background_editor.anchors()
        peaks_before = panel.peak_editor.peaks()
        panel.load_result(item["result_dir"])
        app.root.update()
        anchors_after = panel.background_editor.anchors()
        peaks_after = panel.peak_editor.peaks()
        print(f"после повторного открытия: опор {len(anchors_after)}, "
              f"пиков {len(peaks_after)}")
        if anchors_before:
            print(f"  опора восстановлена: 2θ="
                  f"{anchors_after[0]['two_theta_deg']:.3f}°, "
                  f"I={anchors_after[0]['intensity']:.1f}")
        manual = [peak for peak in peaks_after if peak["source"] == "manual"]
        if manual:
            print(f"  ручной пик восстановлен: 2θ="
                  f"{manual[0]['two_theta_deg']:.3f}°, "
                  f"FWHM={manual[0]['fwhm_deg']:.4f}°")
        print(f"  сплайн: {panel.background_editor.spline()}")
        return 0
    finally:
        try:
            app._on_close()
        except Exception:
            pass
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main())
