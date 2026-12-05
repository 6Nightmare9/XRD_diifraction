"""Нативное окно xrdtoolkit (Tkinter) — без браузера.

Программа использует то же расчётное ядро и ту же сессию очереди, что и
веб-интерфейс (:mod:`xrdtoolkit.gui.session`), поэтому результаты окна,
командной строки и браузера совпадают.

Запуск:

    python -m xrdtoolkit.desktop
    xrd-desktop
"""

from __future__ import annotations

__all__ = ["main", "DesktopApp", "tkinter_missing"]


def tkinter_missing() -> str:
    """Текст подсказки, если tkinter недоступен в этой сборке Python."""
    return (
        "В этой сборке Python нет tkinter — нативное окно запустить нельзя.\n\n"
        "Что делать:\n"
        "  • Windows/macOS: поставьте официальный Python с сайта python.org "
        "(модуль tkinter входит в стандартную поставку);\n"
        "  • Linux: установите пакет python3-tk "
        "(apt install python3-tk, dnf install python3-tkinter);\n"
        "  • как альтернатива: используйте браузерный интерфейс — "
        "python -m xrdtoolkit.gui (он работает всегда, нужен только Python)."
    )


def main(argv: list[str] | None = None) -> int:
    """Точка входа: создаёт окно и запускает цикл событий."""
    import argparse

    parser = argparse.ArgumentParser(
        prog="xrd-desktop",
        description="Нативное окно xrdtoolkit: обработка порошковых дифрактограмм",
    )
    parser.add_argument("--work-dir", default=None,
                        help="каталог для результатов (по умолчанию — results/ рядом с пакетом)")
    parser.add_argument("--database", default=None,
                        help="CSV с базой эталонов")
    parser.add_argument("--version", action="store_true", help="показать версию и выйти")
    args = parser.parse_args(argv)

    from .. import __version__

    if args.version:
        print(f"xrdtoolkit {__version__}")
        return 0

    try:
        import tkinter  # noqa: F401
    except ImportError:
        print(tkinter_missing())
        return 2

    from .app import DesktopApp

    app = DesktopApp(work_dir=args.work_dir, database=args.database)
    app.run()
    return 0
