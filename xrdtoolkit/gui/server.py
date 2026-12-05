"""Локальный веб-сервер графического интерфейса xrdtoolkit.

Сервер работает только на ``127.0.0.1`` (никаких внешних запросов) и
отдаёт статическую страницу с очередью drag-and-drop. Расчёт выполняет
общее ядро ``xrdtoolkit.pipeline`` — те же функции вызывают и CLI-программы.
"""

from __future__ import annotations

import argparse
import json
import mimetypes
import sys
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, unquote, urlparse

from .session import Session

STATIC_DIR = Path(__file__).resolve().parent / "static"
DEFAULT_HOST = "127.0.0.1"
DEFAULT_PORT = 8765


class Handler(BaseHTTPRequestHandler):
    """Маршруты графического интерфейса."""

    server_version = "xrdtoolkit-gui/1.0"
    protocol_version = "HTTP/1.1"

    # -- служебное ---------------------------------------------------------

    @property
    def session(self) -> Session:
        return self.server.session  # type: ignore[attr-defined]

    def log_message(self, fmt, *args) -> None:  # pragma: no cover - журнал сервера
        if getattr(self.server, "verbose", False):
            sys.stderr.write(f"[gui] {fmt % args}\n")

    def _read_body(self) -> bytes:
        length = int(self.headers.get("Content-Length") or 0)
        if length <= 0:
            return b""
        return self.rfile.read(length)

    def _read_json(self) -> dict:
        raw = self._read_body()
        if not raw:
            return {}
        try:
            data = json.loads(raw.decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError) as exc:
            raise ValueError(f"некорректный JSON: {exc}") from exc
        return data if isinstance(data, dict) else {}

    def _send_json(self, payload, status: int = 200) -> None:
        body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _send_bytes(self, data: bytes, content_type: str, status: int = 200) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(data)

    def _send_error_json(self, message: str, status: int = 400) -> None:
        self._send_json({"ok": False, "error": message}, status=status)

    # -- GET ----------------------------------------------------------------

    def do_GET(self) -> None:  # noqa: N802 - имя задано базовым классом
        parsed = urlparse(self.path)
        route = parsed.path
        query = parse_qs(parsed.query)
        try:
            if route in ("/", "/index.html"):
                self._serve_static("index.html")
            elif route in ("/app.js", "/style.css", "/favicon.svg"):
                self._serve_static(route.lstrip("/"))
            elif route == "/api/state":
                self._send_json(self.session.state())
            elif route == "/api/configs":
                self._send_json({"ok": True, "configs": self.session.list_configs()})
            elif route == "/api/sample":
                item_id = (query.get("id") or [""])[0]
                detail = self.session.sample_detail(item_id)
                if detail is None:
                    self._send_error_json("элемент очереди не найден", 404)
                else:
                    self._send_json({"ok": True, "sample": detail})
            elif route == "/api/file":
                self._serve_result_file((query.get("path") or [""])[0])
            else:
                self._send_error_json(f"неизвестный маршрут: {route}", 404)
        except Exception as exc:  # pragma: no cover - защита сервера
            self._send_error_json(f"{type(exc).__name__}: {exc}", 500)

    def _serve_static(self, name: str) -> None:
        target = (STATIC_DIR / name).resolve()
        if not str(target).startswith(str(STATIC_DIR.resolve())) or not target.exists():
            self._send_error_json(f"файл не найден: {name}", 404)
            return
        content_type = mimetypes.guess_type(target.name)[0] or "application/octet-stream"
        if content_type.startswith("text/") or content_type == "application/javascript":
            content_type += "; charset=utf-8"
        self._send_bytes(target.read_bytes(), content_type)

    def _serve_result_file(self, raw_path: str) -> None:
        if not raw_path:
            self._send_error_json("не указан путь к файлу", 400)
            return
        target = Path(unquote(raw_path)).resolve()
        allowed = [self.session.results_dir.resolve(), self.session.work_dir.resolve()]
        if not any(str(target).startswith(str(base)) for base in allowed):
            self._send_error_json("файл находится вне каталога результатов", 403)
            return
        if not target.exists() or not target.is_file():
            self._send_error_json(f"файл не найден: {target.name}", 404)
            return
        content_type = mimetypes.guess_type(target.name)[0] or "application/octet-stream"
        if content_type.startswith("text/") or content_type == "application/json":
            content_type += "; charset=utf-8"
        self._send_bytes(target.read_bytes(), content_type)

    # -- POST ---------------------------------------------------------------

    def do_POST(self) -> None:  # noqa: N802
        parsed = urlparse(self.path)
        route = parsed.path
        try:
            if route == "/api/add":
                payload = self._read_json()
                items = payload.get("items") or []
                added = self.session.add_items(items, payload.get("source_folder"))
                self._send_json({"ok": True, "items": added,
                                 "state": self.session.state()})
            elif route == "/api/upload":
                name = self.headers.get("X-File-Name") or "file.dat"
                item_id = self.headers.get("X-Item-Id") or ""
                payload = self._read_body()
                result = self.session.attach_upload(item_id, unquote(name), payload)
                self._send_json({**result, "state": self.session.state()})
            elif route == "/api/remove":
                payload = self._read_json()
                ok = self.session.remove_item(str(payload.get("id") or ""))
                self._send_json({"ok": ok, "state": self.session.state()})
            elif route == "/api/clear":
                self.session.clear()
                self._send_json({"ok": True, "state": self.session.state()})
            elif route == "/api/params":
                payload = self._read_json()
                params = self.session.set_params(payload)
                self._send_json({"ok": True, "params": params,
                                 "state": self.session.state()})
            elif route == "/api/start":
                payload = self._read_json()
                result = self.session.start(payload.get("mode"),
                                            payload.get("phase_model"))
                self._send_json({**result, "state": self.session.state()})
            elif route == "/api/retry":
                result = self.session.start(self.session.params.get("mode"))
                self._send_json({**result, "state": self.session.state()})
            elif route == "/api/load-demo":
                added = self.session.add_demo_files()
                self._send_json({"ok": True, "items": added,
                                 "state": self.session.state()})
            elif route == "/api/config/save":
                payload = self._read_json()
                result = self.session.save_config(str(payload.get("name") or "config"))
                self._send_json({**result, "state": self.session.state()})
            elif route == "/api/config/load":
                payload = self._read_json()
                result = self.session.load_config(str(payload.get("name") or ""))
                self._send_json({**result, "state": self.session.state()})
            elif route == "/api/open":
                payload = self._read_json()
                result = self.session.open_result_folder(str(payload.get("id") or ""))
                self._send_json(result)
            else:
                self._send_error_json(f"неизвестный маршрут: {route}", 404)
        except ValueError as exc:
            self._send_error_json(str(exc), 400)
        except Exception as exc:  # pragma: no cover - защита сервера
            self._send_error_json(f"{type(exc).__name__}: {exc}", 500)


class GuiServer(ThreadingHTTPServer):
    daemon_threads = True
    allow_reuse_address = True

    def __init__(self, address, handler, session: Session, verbose: bool = False):
        super().__init__(address, handler)
        self.session = session
        self.verbose = verbose


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="xrd-gui",
        description=(
            "Графический интерфейс xrdtoolkit: локальный сервер на 127.0.0.1 "
            "с пакетной очередью drag-and-drop."
        ),
    )
    parser.add_argument("--host", default=DEFAULT_HOST,
                        help=f"адрес сервера (по умолчанию {DEFAULT_HOST})")
    parser.add_argument("--port", type=int, default=DEFAULT_PORT,
                        help=f"порт (по умолчанию {DEFAULT_PORT}; 0 — свободный порт)")
    parser.add_argument("--work-dir", default=None,
                        help="каталог результатов и загруженных файлов")
    parser.add_argument("--database", default=None,
                        help="база эталонов (CSV)")
    parser.add_argument("--no-browser", action="store_true",
                        help="не открывать браузер автоматически")
    parser.add_argument("--verbose", action="store_true",
                        help="подробный журнал запросов")
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    session = Session(work_dir=Path(args.work_dir) if args.work_dir else None,
                      database=Path(args.database) if args.database else None)
    server = GuiServer((args.host, args.port), Handler, session, verbose=args.verbose)
    host, port = server.server_address[0], server.server_address[1]
    url = f"http://{host}:{port}/"
    print(f"Графический интерфейс xrdtoolkit: {url}")
    print(f"Каталог результатов: {session.work_dir}")
    print("Остановить сервер: Ctrl+C")
    if not args.no_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nСервер остановлен.")
    finally:
        server.shutdown()
        server.server_close()
        session.shutdown()
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
