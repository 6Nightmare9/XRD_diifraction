"""Снимки экрана графического интерфейса для документации.

Запускает локальный сервер, добавляет в очередь демонстрационные данные,
снимает очередь и экран результатов.

Запуск:
    python tools/make_screenshots.py --out docs/images
"""

from __future__ import annotations

import argparse
import shutil
import threading
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "examples" / "data"
MIX = DATA_DIR / "demo_mix_70_30.xy"
SINGLE = DATA_DIR / "demo_single_nacl.xy"
BROKEN = DATA_DIR / "demo_broken.xy"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Снимки экрана графического интерфейса")
    parser.add_argument("--out", default="docs/images", help="каталог для снимков")
    args = parser.parse_args(argv)
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    from playwright.sync_api import sync_playwright

    from xrdtoolkit.gui.server import Handler, GuiServer
    from xrdtoolkit.gui.session import Session

    work = ROOT / "out" / "screenshots"
    shutil.rmtree(work, ignore_errors=True)
    session = Session(work_dir=work)
    server = GuiServer(("127.0.0.1", 0), Handler, session)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    host, port = server.server_address[0], server.server_address[1]
    base = f"http://{host}:{port}"
    print(f"Сервер: {base}")

    try:
        with sync_playwright() as driver:
            browser = driver.chromium.launch(args=["--no-sandbox"])
            page = browser.new_page(viewport={"width": 1500, "height": 1150})
            page.goto(base + "/", wait_until="domcontentloaded")
            page.wait_for_selector("#dropzone")

            # --- очередь: три файла добавлены перетаскиванием/выбором ---
            page.fill("#sourceFolder", str(DATA_DIR))
            page.set_input_files("#fileInput", [str(MIX), str(SINGLE), str(BROKEN)])
            page.wait_for_function(
                "document.querySelectorAll('#queueBody tr').length === 3", timeout=60000)
            page.click("#modeIdentify")
            page.wait_for_timeout(400)
            page.screenshot(path=str(out_dir / "gui_queue.png"), full_page=True)
            print(f"Снимок очереди: {out_dir / 'gui_queue.png'}")

            # --- обработка и экран результата ---
            page.click("#processBtn")
            page.wait_for_function(
                "document.getElementById('progress').textContent.indexOf('из 3') >= 0",
                timeout=60000)
            deadline = time.time() + 600
            while time.time() < deadline and session.state()["busy"]:
                time.sleep(1)
            page.wait_for_timeout(1200)
            page.dblclick("#queueBody tr")
            page.wait_for_selector(".metric", timeout=60000)
            page.wait_for_timeout(1500)

            # экран результата: показатели, сходимость, состав фаз
            page.eval_on_selector("#resultPanel", "el => el.scrollIntoView()")
            page.wait_for_timeout(600)
            page.screenshot(path=str(out_dir / "gui_result.png"))
            print(f"Снимок результата: {out_dir / 'gui_result.png'}")

            # разностная кривая в стиле Jana2006
            jana = page.query_selector("#plots figure img")
            if jana is not None:
                jana.scroll_into_view_if_needed()
                page.wait_for_timeout(600)
                page.screenshot(path=str(out_dir / "gui_jana.png"))
                print(f"Снимок разностной кривой: {out_dir / 'gui_jana.png'}")
            browser.close()
    finally:
        server.shutdown()
        server.server_close()
        session.shutdown()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
