"""Тесты графического интерфейса xrdtoolkit.

Проверяются: пакетная очередь (3 + 1 файл), частичная ошибка, одноимённые
файлы из разных каталогов, совпадение результатов GUI и CLI (доли, R-факторы,
разностная кривая из fit.csv), работа очереди в настоящем браузере и первый
запуск из собранного архива поставки в каталоге с пробелами в пути.
"""

from __future__ import annotations

import json
import os
import shutil
import socket
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

import pytest

from xrdtoolkit.gui.server import Handler, GuiServer
from xrdtoolkit.gui.session import Session

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "examples" / "data"
CONFIG_PATH = ROOT / "examples" / "config_example.json"
DB_PATH = ROOT / "data" / "reference_db.csv"

MIX = DATA_DIR / "demo_mix_70_30.xy"
SINGLE = DATA_DIR / "demo_single_nacl.xy"
BROKEN = DATA_DIR / "demo_broken.xy"


# ---------------------------------------------------------------------------
# Вспомогательные функции
# ---------------------------------------------------------------------------

def api(base: str, path: str, payload: dict | None = None, method: str | None = None):
    """Запрос к API графического интерфейса."""
    url = base + path
    data = None
    headers = {}
    if payload is not None:
        data = json.dumps(payload).encode("utf-8")
        headers["Content-Type"] = "application/json"
    request = urllib.request.Request(
        url, data=data, headers=headers,
        method=method or ("POST" if data is not None else "GET"))
    with urllib.request.urlopen(request, timeout=60) as response:
        return json.loads(response.read().decode("utf-8"))


def wait_until(predicate, timeout: float = 300.0, interval: float = 0.5) -> bool:
    """Ждёт выполнения условия (истина — успех)."""
    deadline = time.time() + timeout
    while time.time() < deadline:
        if predicate():
            return True
        time.sleep(interval)
    return False


def read_csv_rows(path: Path) -> list[dict]:
    import csv

    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


@pytest.fixture(scope="module")
def gui(tmp_path_factory):
    """Запущенный сервер графического интерфейса на свободном порту."""
    work = tmp_path_factory.mktemp("gui_work")
    session = Session(work_dir=work)
    server = GuiServer(("127.0.0.1", 0), Handler, session)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    host, port = server.server_address[0], server.server_address[1]
    base = f"http://{host}:{port}"
    yield base, session
    server.shutdown()
    server.server_close()
    session.shutdown()


# ---------------------------------------------------------------------------
# Очередь
# ---------------------------------------------------------------------------

def test_queue_accumulates_several_drops(gui):
    """Все файлы одного перетаскивания — отдельные строки; следующее дополняет очередь."""
    base, _ = gui
    api(base, "/api/clear", {})

    first = api(base, "/api/add", {"items": [
        {"name": path.name, "path": str(path)}
        for path in (MIX, SINGLE, BROKEN)
    ]})
    assert len(first["items"]) == 3
    assert len({item["id"] for item in first["items"]}) == 3
    assert [item["name"] for item in first["items"]] == [MIX.name, SINGLE.name, BROKEN.name]

    second = api(base, "/api/add", {"items": [{"name": MIX.name, "path": str(MIX)}]})
    assert len(second["items"]) == 1

    state = api(base, "/api/state")
    assert state["total"] == 4, "очередь должна накапливать файлы из разных перетаскиваний"
    assert state["ready"] == 4


def test_unsupported_format_reports_reason(gui):
    """Для неподдерживаемого формата в строке указана конкретная причина."""
    base, _ = gui
    api(base, "/api/clear", {})
    result = api(base, "/api/add", {"items": [{"name": "protocol.docx", "path": "/tmp/protocol.docx"}]})
    item = result["items"][0]
    assert item["status"] == "error"
    assert "неподдерживаемый формат" in item["message"]
    assert ".xy" in item["message"]


def test_remove_item_from_queue(gui):
    base, _ = gui
    api(base, "/api/clear", {})
    added = api(base, "/api/add", {"items": [{"name": MIX.name, "path": str(MIX)}]})
    item_id = added["items"][0]["id"]
    assert api(base, "/api/remove", {"id": item_id})["ok"]
    assert api(base, "/api/state")["total"] == 0


# ---------------------------------------------------------------------------
# Одноимённые файлы
# ---------------------------------------------------------------------------

def test_same_names_get_separate_results(gui, tmp_path):
    """Два файла с одинаковым именем из разных каталогов — разные id и каталоги."""
    base, _ = gui
    api(base, "/api/clear", {})
    first_dir = tmp_path / "batch_a"
    second_dir = tmp_path / "batch_b"
    first_dir.mkdir()
    second_dir.mkdir()
    shutil.copy2(MIX, first_dir / "sample.xy")
    shutil.copy2(SINGLE, second_dir / "sample.xy")

    api(base, "/api/add", {"items": [
        {"name": "sample.xy", "path": str(first_dir / "sample.xy")},
        {"name": "sample.xy", "path": str(second_dir / "sample.xy")},
    ]})
    result = api(base, "/api/start", {"mode": "peaks"})
    assert result["ok"]
    assert wait_until(lambda: not api(base, "/api/state")["busy"])

    state = api(base, "/api/state")
    items = [i for i in state["items"] if i["name"] == "sample.xy"]
    assert len(items) == 2
    assert items[0]["sample_id"] != items[1]["sample_id"]
    assert items[0]["result_dir"] != items[1]["result_dir"]
    assert all(item["status"] == "done" for item in items)
    for item in items:
        assert Path(item["result_dir"]).is_dir()


# ---------------------------------------------------------------------------
# Пакетная обработка и частичная ошибка
# ---------------------------------------------------------------------------

def test_partial_error_keeps_other_samples(gui):
    """Ошибка одного файла не мешает обработке остальных; причина указана в строке."""
    base, _ = gui
    assert wait_until(lambda: not api(base, "/api/state")["busy"], timeout=300)
    api(base, "/api/clear", {})
    api(base, "/api/add", {"items": [
        {"name": MIX.name, "path": str(MIX)},
        {"name": BROKEN.name, "path": str(BROKEN)},
    ]})
    result = api(base, "/api/start", {"mode": "peaks"})
    assert result["ok"]
    assert wait_until(lambda: not api(base, "/api/state")["busy"])

    state = api(base, "/api/state")
    by_name = {item["name"]: item for item in state["items"]}
    assert by_name[MIX.name]["status"] == "done"
    assert by_name[BROKEN.name]["status"] == "failed"
    assert "NaN" in by_name[BROKEN.name]["message"]
    assert state["progress_text"].startswith("Готово 1 из 2")


def test_retry_failed_files(gui):
    """Кнопка повтора отправляет файлы с ошибкой в обработку снова."""
    base, _ = gui
    api(base, "/api/clear", {})
    api(base, "/api/add", {"items": [{"name": BROKEN.name, "path": str(BROKEN)}]})
    api(base, "/api/start", {"mode": "peaks"})
    assert wait_until(lambda: not api(base, "/api/state")["busy"])
    assert api(base, "/api/state")["failed"] == 1

    result = api(base, "/api/retry", {})
    assert result["ok"]
    assert wait_until(lambda: not api(base, "/api/state")["busy"])
    assert api(base, "/api/state")["failed"] == 1, "ошибка должна воспроизводиться"


# ---------------------------------------------------------------------------
# Совпадение GUI и CLI
# ---------------------------------------------------------------------------

def test_gui_matches_cli(pipeline, gui):
    """Доли, R-факторы и разностная кривая GUI совпадают с результатами CLI."""
    base, _ = gui
    api(base, "/api/clear", {})
    api(base, "/api/add", {"items": [{"name": MIX.name, "path": str(MIX)}]})
    result = api(base, "/api/start", {"mode": "identify"})
    assert result["ok"]
    assert wait_until(lambda: not api(base, "/api/state")["busy"], timeout=600)

    state = api(base, "/api/state")
    item = state["items"][0]
    assert item["status"] == "done", item["message"]
    gui_dir = Path(item["result_dir"])

    # --- состав фаз и доли ---
    gui_phases = {row["phase_id"]: row for row in read_csv_rows(gui_dir / "an" / "phases.csv")}
    cli_phases = {row["phase_id"]: row
                  for row in read_csv_rows(pipeline["an"] / pipeline["mix_id"] / "phases.csv")}
    assert set(gui_phases) == set(cli_phases)
    for phase_id, cli_row in cli_phases.items():
        assert float(gui_phases[phase_id]["w_percent"]) == pytest.approx(
            float(cli_row["w_percent"]), abs=1e-6)
        assert float(gui_phases[phase_id]["a"]) == pytest.approx(float(cli_row["a"]), abs=1e-6)

    # --- R-факторы, χ² ---
    gui_ref = json.loads((gui_dir / "ref" / "refinement.json").read_text(encoding="utf-8"))
    cli_ref = json.loads(
        (pipeline["ref"] / pipeline["mix_id"] / "refinement.json").read_text(encoding="utf-8"))
    for key in ("Rp", "Rwp", "Rexp", "GOF", "chi2", "chi2_red"):
        assert gui_ref["r_factors"][key] == pytest.approx(cli_ref["r_factors"][key], rel=1e-9)

    # --- разностная кривая из fit.csv: знак и значения ---
    gui_fit = read_csv_rows(gui_dir / "ref" / "fit.csv")
    cli_fit = read_csv_rows(pipeline["ref"] / pipeline["mix_id"] / "fit.csv")
    assert len(gui_fit) == len(cli_fit)
    for gui_row, cli_row in zip(gui_fit, cli_fit):
        assert float(gui_row["two_theta_deg"]) == pytest.approx(
            float(cli_row["two_theta_deg"]), abs=1e-9)
        assert float(gui_row["residual"]) == pytest.approx(
            float(cli_row["residual"]), abs=1e-9)
    # знак разности совпадает: положительная — наблюдаемое выше расчётного
    signs_gui = [1 if float(row["residual"]) > 0 else (-1 if float(row["residual"]) < 0 else 0)
                 for row in gui_fit]
    signs_cli = [1 if float(row["residual"]) > 0 else (-1 if float(row["residual"]) < 0 else 0)
                 for row in cli_fit]
    assert signs_gui == signs_cli

    # --- график в стиле Jana2006 и журнал итераций ---
    assert (gui_dir / "ref" / "refinement_jana.png").is_file()
    assert (gui_dir / "ref" / "iterations.csv").is_file()
    iterations = read_csv_rows(gui_dir / "ref" / "iterations.csv")
    assert len(iterations) >= 1
    assert iterations[0]["objective_chi2"] != ""
    assert gui_ref["stop_reason"]

    # --- сводка результата для интерфейса ---
    detail = api(base, f"/api/sample?id={item['id']}")
    report = detail["sample"]["report"]
    keys = {metric["key"] for metric in report["metrics"]}
    assert {"Rp", "Rwp", "Rexp", "GOF", "chi2", "chi2_red"} <= keys
    assert report["difference_curve"] is not None
    assert report["convergence"]["n_iterations"] >= 1
    assert report["phases"]


def test_report_exposes_refinement_input(gui):
    """В сводке видно, по какому входу шло уточнение и насколько подавлен шум."""
    base, _ = gui
    api(base, "/api/clear", {})
    api(base, "/api/add", {"items": [{"name": MIX.name, "path": str(MIX)}]})
    # режим «identify» сам доходит до уточнения по найденным кандидатам
    api(base, "/api/start", {"mode": "identify"})
    assert wait_until(lambda: not api(base, "/api/state")["busy"], timeout=600)
    item = api(base, "/api/state")["items"][0]
    report = api(base, f"/api/sample?id={item['id']}")["sample"]["report"]
    block = report["convergence"]["input"]
    assert block is not None
    assert block["kind"] == "smoothed"
    assert block["sigma_rescaled"] is True
    assert 0.0 < block["noise_gain"] < 1.0


def test_metrics_explain_unavailable_values(gui):
    """Недоступная величина сопровождается конкретной причиной."""
    base, _ = gui
    api(base, "/api/clear", {})
    api(base, "/api/add", {"items": [{"name": MIX.name, "path": str(MIX)}]})
    api(base, "/api/start", {"mode": "identify"})
    assert wait_until(lambda: not api(base, "/api/state")["busy"], timeout=600)
    item = api(base, "/api/state")["items"][0]
    detail = api(base, f"/api/sample?id={item['id']}")["sample"]
    metrics = {metric["key"]: metric for metric in detail["report"]["metrics"]}
    for metric in metrics.values():
        assert metric["hint"], "у каждой величины должно быть пояснение"
    assert metrics["chi2"]["value"] is not None


def test_phases_only_without_refinement(gui):
    """Открытие одного phases.csv показывает состав фаз без попытки построить разность."""
    base, _ = gui
    api(base, "/api/clear", {})
    api(base, "/api/add", {"items": [{"name": MIX.name, "path": str(MIX)}]})
    api(base, "/api/start", {"mode": "peaks"})
    assert wait_until(lambda: not api(base, "/api/state")["busy"], timeout=600)
    item = api(base, "/api/state")["items"][0]
    detail = api(base, f"/api/sample?id={item['id']}")["sample"]
    report = detail["report"]
    assert report["metrics"] == []
    assert report["difference_curve"] is None
    assert any("разностная кривая" in note.lower() for note in report["notes"])


def test_mode_refine_requires_phase_model(gui):
    """Для режима «Уточнить заданные фазы» нужна модель фаз — причина объясняется."""
    base, _ = gui
    api(base, "/api/clear", {})
    api(base, "/api/add", {"items": [{"name": MIX.name, "path": str(MIX)}]})
    result = api(base, "/api/start", {"mode": "refine", "phase_model": ""})
    assert not result["ok"]
    assert "модель" in result["error"] and "фаз" in result["error"]


def test_demo_data_only_on_explicit_request(gui):
    """Демо-данные появляются в очереди только после явной команды."""
    base, _ = gui
    api(base, "/api/clear", {})
    assert api(base, "/api/state")["total"] == 0
    result = api(base, "/api/load-demo", {})
    assert result["ok"]
    assert result["items"], "демо-данные должны добавиться"
    names = {item["name"] for item in result["items"]}
    assert MIX.name in names


# ---------------------------------------------------------------------------
# Настоящий браузер
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def browser():
    playwright = pytest.importorskip("playwright.sync_api",
                                     reason="Playwright не установлен — тест браузера пропущен")
    with playwright.sync_playwright() as driver:
        try:
            instance = driver.chromium.launch(args=["--no-sandbox"])
        except Exception as exc:  # pragma: no cover - нет браузера в системе
            pytest.skip(f"Chromium недоступен: {exc}")
        yield instance
        instance.close()


def test_browser_queue_and_drop(browser, gui):
    """В браузере: выбор файлов даёт отдельные строки, перетаскивание дополняет очередь."""
    base, _ = gui
    api(base, "/api/clear", {})
    page = browser.new_page()
    try:
        page.goto(base + "/", wait_until="domcontentloaded")
        page.wait_for_selector("#dropzone")

        # указываем папку с исходными файлами: сервер возьмёт файлы с диска
        page.fill("#sourceFolder", str(DATA_DIR))

        # «Выбрать файлы…»: три файла — три строки
        page.set_input_files("#fileInput", [str(MIX), str(SINGLE), str(BROKEN)])
        page.wait_for_function(
            "document.querySelectorAll('#queueBody tr').length === 3", timeout=30000)
        rows = page.query_selector_all("#queueBody tr")
        assert len(rows) == 3
        assert page.inner_text("#processBtn").startswith("Обработать 3")

        # перетаскивание ещё одного файла дополняет очередь
        handle = page.evaluate_handle(
            """() => {
                const dt = new DataTransfer();
                dt.items.add(new File(['# тест\\n1 1\\n'], 'dropped_xy.xy',
                                      {type: 'text/plain'}));
                return dt;
            }""")
        page.dispatch_event("#dropzone", "drop", {"dataTransfer": handle})
        page.wait_for_function(
            "document.querySelectorAll('#queueBody tr').length === 4", timeout=30000)
        assert len(page.query_selector_all("#queueBody tr")) == 4

        # в строке виден различимый фрагмент пути и отпечаток файла
        text = page.inner_text("#queueBody")
        assert "data" in text, "в строке должен быть фрагмент пути"
        assert "отпечаток" in text, "в строке должен быть отпечаток файла"

        # кнопка «Обработать N файлов» и прогресс «Готово N из M»
        page.check("#modePeaks")
        page.click("#processBtn")
        page.wait_for_function(
            "document.getElementById('progress').textContent.indexOf('из 4') >= 0",
            timeout=30000)
        # ждём окончания фоновой обработки, чтобы не мешать следующим тестам
        assert wait_until(lambda: not api(base, "/api/state")["busy"], timeout=300)
    finally:
        page.close()


def test_browser_shows_result_and_metrics(browser, gui):
    """После обработки двойной щелчок открывает результат с показателями."""
    base, _ = gui
    assert wait_until(lambda: not api(base, "/api/state")["busy"], timeout=300)
    api(base, "/api/clear", {})
    api(base, "/api/add", {"items": [{"name": MIX.name, "path": str(MIX)}]})
    started = api(base, "/api/start", {"mode": "identify"})
    assert started["ok"], started
    assert wait_until(lambda: not api(base, "/api/state")["busy"], timeout=600)

    page = browser.new_page()
    try:
        page.goto(base + "/", wait_until="domcontentloaded")
        page.wait_for_selector("#queueBody tr")
        page.dblclick("#queueBody tr")
        page.wait_for_selector("#resultPanel:not([hidden])", timeout=30000)
        page.wait_for_selector(".metric", timeout=30000)
        metrics = page.inner_text("#metrics")
        assert "Rwp" in metrics and "χ²" in metrics
        page.wait_for_selector("#convergence table")
        assert "итераций" in page.inner_text("#convergence").lower()
        assert page.query_selector("#plots img") is not None
    finally:
        page.close()


# ---------------------------------------------------------------------------
# Первый запуск из архива поставки
# ---------------------------------------------------------------------------

def test_release_archive_first_run_in_path_with_spaces(tmp_path):
    """Архив запускается из нового каталога с пробелами в пути."""
    import importlib.util  # noqa: PLC0415

    spec = importlib.util.spec_from_file_location(
        "build_release", ROOT / "tools" / "build_release.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    build = module.build

    dist = tmp_path / "dist"
    archive = build(dist, "test")
    assert archive.is_file()

    target = tmp_path / "каталог с пробелами" / "поставка xrdtoolkit"
    target.mkdir(parents=True)
    with zipfile.ZipFile(archive) as zf:
        zf.extractall(target)
    root = target / archive.stem
    assert (root / "xrdtoolkit" / "gui" / "static" / "index.html").is_file()
    assert (root / "start_gui.bat").is_file()
    assert (root / "start_gui.sh").is_file()
    assert (root / "examples" / "data" / MIX.name).is_file()
    assert (root / "data" / "reference_db.csv").is_file()
    assert (root / "requirements.txt").is_file()

    # сервер запускается из распакованного архива
    env = dict(os.environ)
    env["PYTHONPATH"] = str(root)
    env["MPLBACKEND"] = "Agg"
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
    work = target / "results"
    process = subprocess.Popen(
        [sys.executable, "-m", "xrdtoolkit.gui", "--no-browser", "--port", str(port),
         "--work-dir", str(work)],
        cwd=str(root), env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    try:
        base = f"http://127.0.0.1:{port}"
        assert wait_until(lambda: _server_ready(base), timeout=90, interval=0.5)
        state = api(base, "/api/state")
        assert state["database_exists"], "база эталонов должна находиться в архиве"
        assert state["base_config"], "конфигурация пакета должна быть в архиве"

        # обрабатываем демо-файл прямо из архива
        api(base, "/api/add", {"items": [
            {"name": MIX.name, "path": str(root / "examples" / "data" / MIX.name)}]})
        result = api(base, "/api/start", {"mode": "peaks"})
        assert result["ok"]
        assert wait_until(lambda: not api(base, "/api/state")["busy"], timeout=300)
        item = api(base, "/api/state")["items"][0]
        assert item["status"] == "done", item["message"]
        assert (Path(item["result_dir"]) / "pre" / "peaks.csv").is_file()
    finally:
        process.terminate()
        try:
            process.wait(timeout=15)
        except subprocess.TimeoutExpired:  # pragma: no cover
            process.kill()


def _server_ready(base: str) -> bool:
    try:
        with urllib.request.urlopen(base + "/api/state", timeout=5) as response:
            return response.status == 200
    except (urllib.error.URLError, OSError):
        return False
