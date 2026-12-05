"""Переиспользуемые элементы нативного окна."""

from __future__ import annotations

import tkinter as tk
from tkinter import ttk


class ScrollableArea(ttk.Frame):
    """Прокручиваемая область для содержимого вкладки.

    Нужна, чтобы большие вкладки (отчёт, настройки, расчёт по составу) не
    задавали высоту окна: содержимое прокручивается вертикальной полосой,
    а сама область запрашивает modestную высоту.
    """

    def __init__(self, master, *, height: int = 200, **kwargs) -> None:
        super().__init__(master, **kwargs)
        self.canvas = tk.Canvas(self, highlightthickness=0, bd=0,
                                height=height, background="#f0f0f0")
        self.scrollbar = ttk.Scrollbar(self, orient="vertical",
                                        command=self.canvas.yview)
        self.body = ttk.Frame(self.canvas)
        self._window = self.canvas.create_window((0, 0), window=self.body, anchor="nw")
        self.canvas.configure(yscrollcommand=self.scrollbar.set)
        self.canvas.pack(side="left", fill="both", expand=True)
        self.scrollbar.pack(side="right", fill="y")
        self.body.bind("<Configure>", self._on_body_configure)
        self.canvas.bind("<Configure>", self._on_canvas_configure)
        self.canvas.bind("<MouseWheel>", self._on_wheel)

    def _on_body_configure(self, _event) -> None:
        self.canvas.configure(scrollregion=self.canvas.bbox("all"))

    def _on_canvas_configure(self, event) -> None:
        self.canvas.itemconfigure(self._window, width=event.width)

    def _on_wheel(self, event) -> None:
        delta = getattr(event, "delta", 0)
        if not delta:
            return
        self.canvas.yview_scroll(int(-delta / 120) or (-1 if delta > 0 else 1), "units")
