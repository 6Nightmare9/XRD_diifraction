"""Нативное окно (tkinter): сборка, обработка кнопками, совпадение с CLI.

Тесты требуют tkinter и виртуального дисплея. Если их нет — проверка
пропускается (на машине без GUI это штатно, а не ошибка).
"""

from __future__ import annotations

import csv
import gc
import json
import os
import select
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pytest

from tests.conftest import CONFIG_PATH, DATA_DIR, run_cli

ROOT = Path(__file__).resolve().parents[1]
DEMO = DATA_DIR / "demo_mix_70_30.xy"

pytestmark = pytest.mark.skipif(
    shutil.which("Xvfb") is None,
    reason="нужен Xvfb для запуска окна без реального дисплея",
)


@pytest.fixture(scope="module")
def display() -> str:
    """Поднимает виртуальный дисплей Xvfb на время проверки.

    Номер дисплея выбирает сам Xvfb (``-displayfd``) — так не бывает конфликта
    с остатками предыдущих запусков.
    """
    read_fd, write_fd = os.pipe()
    os.set_inheritable(write_fd, True)
    process = subprocess.Popen(
        ["Xvfb", "-displayfd", str(write_fd), "-screen", "0", "1400x1000x24"],
        stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, pass_fds=(write_fd,),
    )
    os.close(write_fd)
    # Чтение с таймаутом: если Xvfb не стартовал (нет ресурсов, сбой запуска),
    # чтение без ограничения времени hang'нуло бы весь прогон.
    deadline = time.time() + 20.0
    raw = ""
    while time.time() < deadline:
        ready, _, _ = select.select([read_fd], [], [], 1.0)
        if ready:
            raw = os.read(read_fd, 32)
            break
    os.close(read_fd)
    number = raw.decode("ascii", "ignore").strip()
    if not number.isdigit():
        process.terminate()
        stderr = b""
        try:
            stderr = process.stderr.read() if process.stderr else b""
        except Exception:  # pragma: no cover
            pass
        pytest.skip("Xvfb не сообщил номер дисплея"
                   + (f": {stderr.decode('utf-8', 'ignore')[:200]}" if stderr else ""))
    previous = os.environ.get("DISPLAY")
    os.environ["DISPLAY"] = f":{number}"
    yield f":{number}"
    if previous is None:
        os.environ.pop("DISPLAY", None)
    else:
        os.environ["DISPLAY"] = previous
    process.terminate()
    try:
        process.wait(timeout=10)
    except subprocess.TimeoutExpired:  # pragma: no cover
        process.kill()


@pytest.fixture
def app(display, tmp_path, monkeypatch):
    """Окно приложения с подменёнными диалогами (чтобы тест не зависал)."""
    sys.path.insert(0, str(ROOT))
    from tkinter import messagebox

    monkeypatch.setattr(messagebox, "showinfo", lambda *a, **k: None)
    monkeypatch.setattr(messagebox, "showwarning", lambda *a, **k: None)
    monkeypatch.setattr(messagebox, "showerror", lambda *a, **k: None)
    try:
        from xrdtoolkit.desktop.app import DesktopApp
    except ImportError as error:  # pragma: no cover
        pytest.skip(f"tkinter недоступен: {error}")
    window = DesktopApp(work_dir=str(tmp_path / "work"))
    yield window
    # Закрываем окно тем же путём, что и пункт меню «Выход»: он отменяет
    # таймер опроса. Если уничтожить root напрямую, отложенный вызов `after`
    # остаётся в Tcl и освобождается позже (уже в другом модуле тестов, в
    # браузерном интерфейсе с рабочими потоками) — это приводит к аварийному
    # завершению интерпретатора («Fatal Python error: Aborted»).
    try:
        window._on_close()
    except Exception:  # pragma: no cover
        try:
            window.root.destroy()
        except Exception:
            pass
    try:
        gc.collect()
    except Exception:  # pragma: no cover
        pass


def _wait_idle(window, timeout: float = 600.0) -> None:
    deadline = time.time() + timeout
    while time.time() < deadline:
        state = window.session.state()
        finished = all(item["status"] in ("done", "failed", "error")
                       for item in state["items"])
        if not state["busy"] and finished:
            break
        window.root.update()
        time.sleep(0.1)
    else:  # pragma: no cover
        pytest.fail("обработка не завершилась")


# --- построение окна -------------------------------------------------------


def test_window_builds_with_match_layout(app):
    """Окно собрано в стиле Match!: левая панель, сопоставление, отчёт."""
    app.root.update()
    left_titles = [app.left_notebook.tab(tab, "text").strip()
                   for tab in app.left_notebook.tabs()]
    assert left_titles == ["Задание", "Файлы"]
    bottom_titles = [app.notebook.tab(tab, "text").strip()
                     for tab in app.notebook.tabs()]
    assert bottom_titles == ["Отчёт", "Настройки", "Расчёт по составу"]
    # сопоставление — центральная часть окна, отчёт — под ним
    assert app.match_panel is not None
    assert app.match_panel.view.winfo_exists()


def test_window_has_menu_and_buttons(app):
    app.root.update()
    menu_labels = [app.menubar.entrycget(index, "label")
                   for index in range(1, int(app.menubar.index("end")) + 1)]
    assert menu_labels == ["Файл", "Обработка", "Вид", "Справка"]
    # кнопки управления очередью и запуском присутствуют
    assert app.run_button.cget("text").startswith("Обработать")
    assert app.toolbar_run_button.cget("text").startswith("Обработать")
    # строка состояния показывает отсчёт перекрестия
    assert "2θ" in app._cursor_var.get()


def test_mode_buttons_switch_hint(app):
    app.root.update()
    app.mode_var.set("refine")
    app._on_mode_change()
    assert "JSON" in app.mode_hint.cget("text")
    app.mode_var.set("identify")
    app._on_mode_change()
    assert "баз" in app.mode_hint.cget("text")


# --- параметры -------------------------------------------------------------


def test_widgets_feed_session_config(app):
    app.refine_input.set("corrected")
    app.refine_method.set("pawley")
    app.width_model.set("constant_fwhm")
    app.max_iterations.set("77")
    app.min_score.set("55")
    app.plot_smoothing.set("31")
    app.counts_var.set(True)
    app.two_min.set("12")
    app.two_max.set("70")
    app.background_method.set("snip")
    app._push_params()
    config = app.session.build_config()
    assert config["refine"]["input"] == "corrected"
    assert config["refine"]["method"] == "pawley"
    assert config["refine"]["width"]["model"] == "constant_fwhm"
    assert config["refine"]["max_iterations"] == 77
    assert config["refine"]["counts"] is True
    assert config["refine"]["plot_smoothing_points"] == 31
    assert config["analyze"]["min_score"] == 55.0
    assert config["preprocess"]["two_theta_min_deg"] == 12.0
    assert config["preprocess"]["two_theta_max_deg"] == 70.0
    assert config["preprocess"]["background"]["method"] == "snip"


def test_bad_json_does_not_break_params(app):
    app._advanced_text.insert("1.0", "{это не json")
    app._push_params()
    assert app.session.params["advanced"]["refine"]["input"] == "smoothed"
    assert "не разобран" in app._advanced_hint.get()


# --- обработка кнопками ----------------------------------------------------


def test_demo_files_processed_through_buttons(app):
    app.session.add_demo_files()
    app._refresh_queue()
    assert len(app.queue_tree.get_children()) == 4
    app.mode_var.set("identify")
    app._start()
    _wait_idle(app)
    state = app.session.state()
    assert state["done"] == 3
    assert state["failed"] == 1


def test_result_tab_shows_metrics_and_phases(app):
    app.session.add_items([{"name": DEMO.name, "path": str(DEMO)}])
    app.mode_var.set("identify")
    app._start()
    _wait_idle(app)
    state = app.session.state()
    item = state["items"][0]
    app.queue_tree.selection_set(item["id"])
    app._open_result()
    app.root.update()

    rows = app.metrics_tree.get_children()
    assert len(rows) == 6
    values = {app.metrics_tree.item(row, "values")[0]: app.metrics_tree.item(row, "values")[1]
              for row in rows}
    assert any("Rwp" in key and "2,03" in str(value) for key, value in values.items())
    assert any("GOF" in key for key in values)
    assert len(app.phases_tree.get_children()) == 2
    convergence = app.convergence_text.get("1.0", "end")
    assert "smoothed" in convergence
    assert "×0,180" in convergence
    # графики встроены в окно
    assert len(app.plots_canvas.find_all()) >= 4


def test_desktop_matches_cli(app, tmp_path):
    """Числа нативного окна совпадают с расчётом командной строки."""
    app.session.add_items([{"name": DEMO.name, "path": str(DEMO)}])
    app.mode_var.set("identify")
    app._start()
    _wait_idle(app)
    item = app.session.state()["items"][0]
    app.queue_tree.selection_set(item["id"])
    app._open_result()
    app.root.update()

    gui_ref = json.loads(
        (Path(item["result_dir"]) / "ref" / "refinement.json").read_text(encoding="utf-8"))
    cli_out = tmp_path / "cli"
    # CLI уточняет тот же профиль xrd-preprocess и с тем же конфигом
    r = run_cli("cli_refine", [str(Path(item["result_dir"]) / "pre"), "--out", str(cli_out),
                               "--config", str(CONFIG_PATH),
                               "--phases",
                               str(Path(item["result_dir"]) / "ident" / "candidates.json")])
    assert r.returncode == 0, r.stderr
    cli_ref = json.loads(
        next(cli_out.glob("*/refinement.json")).read_text(encoding="utf-8"))
    for key in ("Rp", "Rwp", "Rexp", "GOF", "chi2", "chi2_red"):
        assert gui_ref["r_factors"][key] == pytest.approx(
            cli_ref["r_factors"][key], rel=1e-9), key
    assert gui_ref["input"]["kind"] == cli_ref["input"]["kind"]


def test_open_result_folder_does_not_fail(app):
    app.session.add_items([{"name": DEMO.name, "path": str(DEMO)}])
    app._refresh_queue()
    item = app.session.state()["items"][0]
    app.queue_tree.selection_set(item["id"])
    app._open_result_folder()  # не должно бросать исключений


# --- сопоставление в стиле Match! -------------------------------------------

def _process_demo(app):
    """Обрабатывает демо-файл и ждёт окончания."""
    app.session.add_items([{"name": DEMO.name, "path": str(DEMO)}])
    app.mode_var.set("identify")
    app._start()
    _wait_idle(app)
    item = app.session.state()["items"][0]
    app.queue_tree.selection_set(item["id"])
    app._open_result()
    app.root.update()
    return item


def test_match_view_shows_layers_after_processing(app):
    """После обработки вид показывает профиль и полосы найденных фаз."""
    _process_demo(app)
    data = app.match_panel.data
    assert data is not None
    assert len(data.phases) == 2
    assert data.x and data.y
    # список фаз заполнен, у каждой фазы есть свои линии
    rows = app.match_panel.phases_tree.get_children()
    assert len(rows) == 2
    for phase in data.phases:
        assert phase.lines
    # список кандидатов: принятые и отклонённые
    assert len(app.match_panel.candidates_tree.get_children()) >= 2


def test_match_view_crosshair_reports_two_theta_and_d(app):
    """Перекрестие отдаёт 2θ, d и ближайшую линию фазы."""
    _process_demo(app)
    view = app.match_panel.view
    # даём окну разместиться: размер холста меняется при установке перемычек,
    # и пока разметка не устоялась, отсчёт перекрестия «плавает»
    deadline = time.time() + 10.0
    size = None
    while time.time() < deadline:
        app.root.update()
        current = (view.winfo_width(), view.winfo_height())
        if current == size and current[0] > 10:
            break
        size = current
        time.sleep(0.05)
    app.root.update_idletasks()
    x = view._data_to_canvas_x(27.37)
    view.event_generate("<Motion>", x=x, y=120)
    app.root.update()
    text = app.match_panel.cursor_text
    value = float(text.split("2θ = ")[1].split("°")[0].replace(",", "."))
    assert value == pytest.approx(27.37, abs=0.1)
    assert "d = 3.2" in text          # d(111) NaCl ≈ 3,256 Å
    assert "SYN-NACL" in text
    assert "(111)" in text
    # та же строка сразу появляется в строке состояния окна
    assert "27." in app._cursor_var.get()


def test_match_view_zoom_changes_range(app):
    _process_demo(app)
    view = app.match_panel.view
    full = (view._x_min, view._x_max)
    view.zoom_in()
    assert view._x_max - view._x_min < full[1] - full[0]
    view.zoom_fit()
    assert (view._x_min, view._x_max) == pytest.approx(full)


def test_match_view_toggles_phase_visibility(app):
    _process_demo(app)
    panel = app.match_panel
    phase_id = panel.data.phases[0].phase_id
    panel.phases_tree.selection_set(phase_id)
    panel._toggle_phase()
    app.root.update()
    assert panel.data.phases[0].visible is False
    assert "скрыта" in panel.phases_tree.item(phase_id, "text")
    panel._toggle_phase()
    app.root.update()
    assert panel.data.phases[0].visible is True


def test_match_view_exports_png(app, tmp_path):
    _process_demo(app)
    target = tmp_path / "слои.png"
    saved = app.match_panel.view.export_png(target)
    assert saved.exists()
    assert saved.stat().st_size > 1000
    assert saved.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_match_view_grid_and_labels_switches(app):
    _process_demo(app)
    panel = app.match_panel
    assert panel.toggle_grid() is False
    assert panel.grid_var.get() is False
    assert panel.toggle_grid() is True
    assert panel.toggle_labels() is False
    assert panel.toggle_calculated() is False
    assert panel.calc_var.get() is False


# --- излучение: выбор режима и запись в конфигурацию --------------------


def test_wavelength_components_recorded_in_config(app):
    """Дублет записывается в конфигурацию по контракту §1 (аддитивно)."""
    from xrdtoolkit import spectrum

    app.spectrum_mode.set(spectrum.MODE_LABELS[spectrum.MODE_DOUBLET])
    app.wavelength.set("1.5406")
    app.wavelength2.set("1.5444")
    app.spectrum_ratio.set("0.5")
    app._on_spectrum_mode_change()
    app._push_params()
    config = app.session.build_config()
    components = config["wavelength"]["components"]
    assert len(components) == 2
    assert components[0]["wavelength_A"] == pytest.approx(1.5406)
    assert components[1]["wavelength_A"] == pytest.approx(1.5444)
    assert components[0]["intensity_ratio"] == pytest.approx(1.0)
    assert components[1]["intensity_ratio"] == pytest.approx(0.5)
    assert components[0]["role"] == "primary"
    assert components[1]["role"] == "secondary"
    # прежнее поле сохранено: это длина волны основной компоненты
    assert config["wavelength_A"] == pytest.approx(1.5406)


def test_single_frequency_mode_writes_one_component(app):
    from xrdtoolkit import spectrum

    app.spectrum_mode.set(spectrum.MODE_LABELS[spectrum.MODE_SINGLE])
    app.wavelength.set("1.54184")
    app._on_spectrum_mode_change()
    app._push_params()
    config = app.session.build_config()
    components = config["wavelength"]["components"]
    assert len(components) == 1
    assert components[0]["wavelength_A"] == pytest.approx(1.54184)
    assert components[0]["intensity_ratio"] == pytest.approx(1.0)
    assert config["wavelength_A"] == pytest.approx(1.54184)


def test_old_config_without_components_read_as_single_frequency():
    """Старые конфиги читаются как одночастотный спектр."""
    from xrdtoolkit.spectrum import components_from_config

    components = components_from_config({"wavelength_A": 1.54184})
    assert len(components) == 1
    assert components[0].wavelength_A == pytest.approx(1.54184)
    assert components[0].intensity_ratio == pytest.approx(1.0)


def test_saved_config_file_contains_components(app):
    """Файл конфигурации окна хранит новый раздел спектра."""
    from xrdtoolkit import spectrum

    app.spectrum_mode.set(spectrum.MODE_LABELS[spectrum.MODE_DOUBLET])
    app.wavelength.set("1.5406")
    app.wavelength2.set("1.5444")
    app.spectrum_ratio.set("0.5")
    app._push_params()
    saved = app.session.save_config("с дублетом")
    payload = json.loads(Path(saved["path"]).read_text(encoding="utf-8"))
    components = payload["effective_config"]["wavelength"]["components"]
    assert len(components) == 2
    assert payload["params"]["spectrum_mode"] == spectrum.MODE_DOUBLET
    # обратное чтение: параметры восстанавливаются без потерь
    app.session.load_config("с дублетом")
    app._load_params()
    assert app.spectrum_mode.get() == spectrum.MODE_LABELS[spectrum.MODE_DOUBLET]
    assert float(app.wavelength2.get()) == pytest.approx(1.5444)


def test_monochromator_hint_mentions_doublet(app):
    """Подсказка окна: «Monochromator: ON» не означает одну линию."""
    from xrdtoolkit import spectrum

    app.spectrum_mode.set(spectrum.MODE_LABELS[spectrum.MODE_SINGLE])
    app._on_spectrum_mode_change()
    assert "Monochromator" in app.spectrum_hint.get()
    assert "дублет" in app.spectrum_hint.get()


# --- рекомендованная фаза и последовательное добавление фаз ----------------


def test_adding_second_phase_changes_model_and_refits(app):
    """Добавление второй фазы меняет модель и пересчитывает уточнение."""
    item = _process_demo(app)
    session = app.session
    active_before = session.active_phase_model(item["id"])
    known = {str(phase.get("phase_id")) for phase in active_before}
    assert known, "поиск по базе должен дать хотя бы одну фазу"

    candidates = session.candidate_phase_models(item["id"])
    extra = [c for c in candidates if str(c.get("phase_id")) not in known]
    assert extra, "в базе должны быть кандидаты, не вошедшие в активный набор"
    new_id = str(extra[0]["phase_id"])

    refinement_path = Path(item["result_dir"]) / "ref" / "refinement.json"
    before = json.loads(refinement_path.read_text(encoding="utf-8"))
    assert new_id not in [p["phase_id"] for p in before["phases"]]

    result = session.refit_with_phases(item["id"], [new_id])
    assert result["ok"], result.get("error")
    assert new_id in result["active"]

    active_after = session.active_phase_model(item["id"])
    assert len(active_after) == len(active_before) + 1
    assert new_id in {str(p.get("phase_id")) for p in active_after}
    # модель фаз сохранена рядом с результатом
    model_path = Path(item["result_dir"]) / "phases_active.json"
    assert model_path.exists()
    payload = json.loads(model_path.read_text(encoding="utf-8"))
    assert new_id in [p["phase_id"] for p in payload["phases"]]

    # уточнение пересчитано с новым набором фаз
    after = json.loads(refinement_path.read_text(encoding="utf-8"))
    assert new_id in [p["phase_id"] for p in after["phases"]]
    rows = list(csv.DictReader(
        (Path(item["result_dir"]) / "ref" / "reflections.csv").open(encoding="utf-8")))
    assert any(row["phase_id"] == new_id for row in rows)
    # окно обновляет список фаз
    app._show_sample(item["id"])
    app.root.update()
    phase_ids = {app.match_panel.phases_tree.item(row, "text")
                 for row in app.match_panel.phases_tree.get_children()}
    assert any(new_id in text for text in phase_ids)


def test_candidate_evaluation_reports_decision(app):
    """Оценка кандидатов даёт решение с конкретной причиной."""
    item = _process_demo(app)
    payload = app.session.rank_sample_candidates(item["id"], None)
    assert payload.get("ok"), payload.get("error")
    assert payload["candidates"], "оценка должна вернуть кандидатов"
    for entry in payload["candidates"]:
        assert entry["decision"] in ("recommended", "active", "rejected", "ambiguous")
        assert entry["decision_reason"], "для каждого решения нужна причина"
    assert payload.get("engine") in ("xrd-core rank", "эталон Python")
    # решение показывается в панели кандидатов
    app.match_panel.set_evaluation(payload)
    app.root.update()
    assert app.match_panel.candidate_engine.get()


def test_python_ranking_fallback_follows_contract(app):
    """Эталонная оценка на Python: решения, причины и числа пробной подгонки."""
    from xrdtoolkit import ranking, spectrum

    item = _process_demo(app)
    session = app.session
    x, y = session._ranking_profile(item["id"])
    assert x and y
    active = session.active_phase_model(item["id"])
    candidates = session.candidate_phase_models(item["id"])
    assert candidates
    cfg = session.build_config()
    components = spectrum.to_json(spectrum.components_from_config(cfg))
    ranked = ranking.rank_candidates_python(x, y, active, candidates[:2], cfg,
                                            components)
    assert ranked
    for entry in ranked:
        assert entry.decision in ("recommended", "active", "rejected", "ambiguous")
        assert entry.decision_reason, "для решения нужна причина"
        assert entry.rwp_before is not None
        if entry.status == "evaluated":
            assert entry.rwp_after is not None
            assert entry.delta_rwp_percent_points is not None
            # улучшение считается в процентных пунктах
            assert abs(entry.delta_rwp_percent_points
                       - 100.0 * entry.delta_rwp) < 1e-9


def test_adding_phase_uses_decision_and_reports_reason(app, monkeypatch):
    """Фаза с неоднозначным решением не добавляется молча."""
    item = _process_demo(app)
    from tkinter import messagebox

    shown = []
    monkeypatch.setattr(messagebox, "showwarning",
                        lambda *a, **k: shown.append(a[1] if len(a) > 1 else ""))
    asked = []
    monkeypatch.setattr(messagebox, "askyesno",
                        lambda *a, **k: asked.append(a[1] if len(a) > 1 else "") or False)
    app._add_candidate_as_phase("SYN-UNKNOWN", {
        "decision": "ambiguous",
        "decision_reason": "улучшение 0,20 п.п. ниже порога 1,00 п.п.",
    })
    assert asked, "пользователь должен видеть причину неоднозначности"
    assert "ниже порога" in asked[0]


# --- экспорт отчёта --------------------------------------------------------


def _write_profile_without_sigma(source: Path, target: Path) -> Path:
    """Копия профиля без столбца σ — статистические величины недоступны."""
    lines = []
    for line in source.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            lines.append(line)
            continue
        parts = line.split()
        if len(parts) >= 2:
            lines.append(f"{parts[0]} {parts[1]}")
    target.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return target


def test_report_marks_unavailable_metrics_with_reason(app, tmp_path):
    """Недоступные величины — null с конкретной причиной."""
    from xrdtoolkit import report

    profile = _write_profile_without_sigma(DEMO, tmp_path / "no_sigma.xy")
    app.session.add_items([{"name": profile.name, "path": str(profile)}])
    app.mode_var.set("identify")
    app._start()
    _wait_idle(app)
    item = app.session.state()["items"][0]
    saved = report.export_sample_report(item["result_dir"], tmp_path / "out",
                                        config=app.session.build_config())
    data = json.loads(Path(saved["json"]).read_text(encoding="utf-8"))
    assert data["metrics"]["Rwp"] is not None
    for key in ("Rexp", "GOF", "chi2", "chi2_red"):
        assert data["metrics"][key] is None
        assert data["metrics_reasons"][key], f"для {key} нужна причина"
    assert data["schema"] == "xrdtoolkit/2"
    assert data["kind"] == "report"
    assert data["config"]
    # сводный CSV
    text = Path(saved["csv"]).read_text(encoding="utf-8")
    assert "Rwp" in text
    assert "GOF" in text


def test_report_export_button_writes_files(app, tmp_path, monkeypatch):
    """Экспорт отчёта из окна пишет JSON и CSV."""
    import xrdtoolkit.desktop.app as app_module

    item = _process_demo(app)
    monkeypatch.setattr(app_module.filedialog, "askdirectory",
                        lambda **kwargs: str(tmp_path))
    app._export_report()
    files = list(tmp_path.glob("*_report.json"))
    assert files, "отчёт JSON не записан"
    csv_files = list(tmp_path.glob("*_report.csv"))
    assert csv_files, "сводный CSV не записан"
    data = json.loads(files[0].read_text(encoding="utf-8"))
    assert data["kind"] == "report"
    assert data["sample_id"]


# --- вкладка «Расчёт по составу» --------------------------------------------


def test_theory_tab_calculates_quartz(app):
    tab = app.tab_theory
    tab.formula_var.set("SiO2")
    tab.group_var.set("152")
    tab._on_group_change()
    tab.cell_vars["a"].set("4.913")
    tab.cell_vars["c"].set("5.405")
    result = tab.calculate()
    app.root.update()
    assert result is not None
    assert result.space_group_number == 152
    rows = tab.tree.get_children()
    assert len(rows) > 10
    first = tab.tree.item(rows[0], "values")
    assert "4,2548" in first[1]           # d = 4.2548 Å
    assert "20,861" in first[2]           # 2θ = 20.861°
    assert first[3] == "6"               # кратность (100)
    notes = tab.notes_text.get("1.0", "end")
    assert "00l" in notes                # условия погашений
    assert "оценка" in notes             # ограничения расчёта


def test_theory_tab_calculates_from_cif(app):
    """Режим «по структуре»: интенсивности считаются по координатам атомов."""
    tab = app.tab_theory
    tab.cif_var.set(str(ROOT / "tests" / "data" / "cod_1011172.cif"))
    tab.formula_var.set("SiO2")
    tab.group_var.set("152")
    tab._on_group_change()
    result = tab.calculate()
    app.root.update()
    assert result is not None
    assert result.space_group_number == 152
    rows = tab.tree.get_children()
    assert len(rows) > 10
    first = tab.tree.item(rows[0], "values")
    assert "4,2548" in first[1]           # d = 4.2548 Å
    assert "20,861" in first[2]           # 2θ = 20.861°
    assert first[3] == "6"               # кратность (100)
    notes = tab.notes_text.get("1.0", "end")
    assert "по структуре" in notes        # интенсивности не оценка
    assert "по структуре" in tab.summary_var.get()


def test_theory_tab_reports_missing_parameters(app, monkeypatch):
    from tkinter import messagebox

    errors = []
    monkeypatch.setattr(messagebox, "showerror", lambda *a, **k: errors.append(a[1]))
    tab = app.tab_theory
    tab.formula_var.set("SiO2")
    tab.group_var.set("225")
    tab._on_group_change()
    tab.cell_vars["a"].set("")
    assert tab.calculate() is None
    assert errors and "ячейки" in errors[0]


def test_theory_tab_exports_csv_and_model(app, tmp_path):
    tab = app.tab_theory
    tab.formula_var.set("NaCl")
    tab.group_var.set("225")
    tab._on_group_change()
    tab.cell_vars["a"].set("5.62")
    assert tab.calculate() is not None

    csv_path = tmp_path / "lines.csv"
    monkey_target = tab.export_csv
    assert monkey_target is not None

    # экспорт CSV и JSON выполняются через подменённые диалоги
    import xrdtoolkit.desktop.theory_tab as theory_module

    theory_module.filedialog.asksaveasfilename = lambda **kwargs: str(csv_path)
    assert tab.export_csv() == csv_path
    text = csv_path.read_text(encoding="utf-8")
    assert text.splitlines()[0].startswith("h,k,l,d_A")
    assert len(text.splitlines()) > 10

    model_path = tmp_path / "model.json"
    theory_module.filedialog.asksaveasfilename = lambda **kwargs: str(model_path)
    assert tab.save_phase_model() == model_path
    data = json.loads(model_path.read_text(encoding="utf-8"))
    phase = data["phases"][0]
    assert phase["phase_id"] == "NaCl"
    assert phase["crystal_system"] == "cubic"
    assert phase["cell"]["a"] == pytest.approx(5.62)
    assert len(phase["hkl"]) == len(phase["reference_intensities"])
    assert phase["hkl"][0] == [1, 1, 1]
    assert data["meta"]["space_group_number"] == 225


# --- точка входа -----------------------------------------------------------


def test_entry_point_reports_version(capsys):
    from xrdtoolkit.desktop import main

    assert main(["--version"]) == 0
    assert "xrdtoolkit" in capsys.readouterr().out


def test_tkinter_missing_message_is_helpful():
    from xrdtoolkit.desktop import tkinter_missing

    text = tkinter_missing()
    assert "tkinter" in text
    assert "xrdtoolkit.gui" in text
