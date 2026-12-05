"""Графический интерфейс xrdtoolkit — локальный веб-интерфейс.

Запуск: ``python -m xrdtoolkit.gui`` или консольная программа ``xrd-gui``.
"""

from .server import main

__all__ = ["main"]
