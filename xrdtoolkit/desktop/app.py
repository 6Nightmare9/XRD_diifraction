"""Нативное окно xrdtoolkit: все операции — кнопками, без браузера.

Окно построено поверх :class:`xrdtoolkit.gui.session.Session` — того же
объекта очереди, что использует веб-интерфейс, поэтому числа в отчётах
совпадают с результатами командной строки.
"""

from __future__ import annotations

import os
import subprocess
import sys
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

from .. import report, spectrum
from ..gui.session import (
    MODE_IDENTIFY,
    MODE_LABELS,
    MODE_PEAKS,
    MODE_REFINE,
    STATUS_DONE,
    STATUS_ERROR,
    STATUS_FAILED,
    Session,
)
from .match_panel import MatchPanel
from .theory_tab import TheoryTab
from .widgets import ScrollableArea

POLL_MS = 400
STATUS_LABELS = {
    "ready": "готов",
    "queued": "в очереди",
    "running": "обработка…",
    "done": "готов",
    "error": "ошибка",
    "failed": "ошибка",
}

BACKGROUND_METHODS = ("polynomial", "snip", "fft_savgol", "manual")
WIDTH_MODELS = ("williamson_hall", "constant_fwhm")
REFINE_METHODS = ("le_bail", "pawley")
REFINE_INPUTS = ("smoothed", "corrected")


NOTE_LIMIT = 118


def _shorten(text: str, limit: int = NOTE_LIMIT) -> str:
    """Усекает длинное пояснение для таблицы (полный текст — по двойному щелчку)."""
    value = str(text or "").replace("\n", " ")
    if len(value) <= limit:
        return value
    cut = value[:limit].rsplit(" ", 1)[0]
    return cut + "…"


def format_number(value) -> str:
    """Число в русской записи: разделитель тысяч — пробел, десятичная запятая."""
    if value is None:
        return "—"
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if abs(number) >= 1000:
        return f"{number:,.2f}".replace(",", " ").replace(".", ",")
    if abs(number) >= 100:
        return f"{number:.1f}".replace(".", ",")
    if abs(number) >= 1:
        return f"{number:.3f}".replace(".", ",")
    return f"{number:.4g}".replace(".", ",")


def _format_cell(key: str, value) -> str:
    """Ячейка таблицы фаз в русском формате: запятая как десятичный разделитель."""
    if value in (None, ""):
        return "—"
    if key == "w_percent":
        try:
            return f"{float(value):.2f}".replace(".", ",")
        except (TypeError, ValueError):
            return str(value)
    if key == "strain":
        try:
            number = float(value)
        except (TypeError, ValueError):
            return str(value)
        if number == 0:
            return "0"
        exponent = int(f"{number:e}".split("e")[1])
        mantissa = number / (10 ** exponent)
        return f"{mantissa:.2f}·10{_superscript(exponent)}"
    if key == "score":
        try:
            return f"{float(value):.1f}".replace(".", ",")
        except (TypeError, ValueError):
            return str(value)
    if key in ("a", "volume_A3", "size_nm"):
        try:
            digits = 5 if key == "a" else 2
            return f"{float(value):.{digits}f}".replace(".", ",")
        except (TypeError, ValueError):
            return str(value)
    return str(value)


def _superscript(exponent: int) -> str:
    digits = "⁰¹²³⁴⁵⁶⁷⁸⁹"
    sign = "⁻" if exponent < 0 else ""
    return sign + "".join(digits[int(d)] for d in str(abs(exponent)))


class DesktopApp:
    """Главное окно программы."""

    def __init__(self, work_dir: str | None = None, database: str | None = None) -> None:
        self.session = Session(
            work_dir=Path(work_dir) if work_dir else None,
            database=Path(database) if database else None,
            open_browser=False,
        )
        self.root = tk.Tk()
        self.root.title("xrdtoolkit — обработка порошковых дифрактограмм")
        self.root.geometry("1380x880")
        self.root.minsize(1040, 700)
        self._photos: list[tk.PhotoImage] = []
        self._poll_id: str | None = None
        self._batch_active = False
        self._batch_mode = MODE_IDENTIFY
        self._batch_phase_model: str | None = None
        self._metric_notes: list[str] = []
        self._config_name = tk.StringVar(value="моя обработка")
        self._advanced_json = tk.StringVar(value="{}")
        self._advanced_hint = tk.StringVar(value="")
        self._status_var = tk.StringVar(value="Готово")
        self._progress_var = tk.StringVar(value="Готово 0 из 0")
        self._build_style()
        self._build_menu()
        self._build_body()
        self._load_params()
        self._start_polling()
        self.root.protocol("WM_DELETE_WINDOW", self._on_close)

    # -- построение окна ----------------------------------------------------

    def _build_style(self) -> None:
        style = ttk.Style(self.root)
        try:
            style.theme_use("clam")
        except tk.TclError:  # pragma: no cover - тема может отсутствовать
            pass
        style.configure("Title.TLabel", font=("TkDefaultFont", 13, "bold"))
        style.configure("Hint.TLabel", foreground="#555555")
        style.configure("Status.TLabel", foreground="#1a5fb4")
        style.configure("Treeview", rowheight=24)
        style.configure("Match.Treeview", font=("TkDefaultFont", 9), rowheight=20)

    def _build_menu(self) -> None:
        menubar = tk.Menu(self.root)

        file_menu = tk.Menu(menubar, tearoff=0)
        file_menu.add_command(label="Добавить файлы…", command=self._add_files,
                              accelerator="Ctrl+O")
        file_menu.add_command(label="Добавить папку…", command=self._add_folder)
        file_menu.add_separator()
        file_menu.add_command(label="Демо-данные", command=self._add_demo)
        file_menu.add_command(label="Очистить очередь", command=self._clear_queue)
        file_menu.add_separator()
        file_menu.add_command(label="Сохранить конфигурацию…", command=self._save_config)
        file_menu.add_command(label="Загрузить конфигурацию…", command=self._load_config)
        file_menu.add_separator()
        file_menu.add_command(label="Выход", command=self._on_close)
        menubar.add_cascade(label="Файл", menu=file_menu)

        run_menu = tk.Menu(menubar, tearoff=0)
        run_menu.add_command(label="Обработать", command=self._start, accelerator="F5")
        run_menu.add_command(label="Повторить файлы с ошибкой", command=self._retry_failed)
        run_menu.add_separator()
        run_menu.add_command(label="Открыть папку с результатами",
                             command=self._open_result_folder)
        menubar.add_cascade(label="Обработка", menu=run_menu)

        view_menu = tk.Menu(menubar, tearoff=0)
        view_menu.add_command(label="Вписать график",
                              command=lambda: self.match_panel.zoom_fit())
        view_menu.add_command(label="Zoom +",
                              command=lambda: self.match_panel.zoom_in())
        view_menu.add_command(label="Zoom −",
                              command=lambda: self.match_panel.zoom_out())
        view_menu.add_separator()
        view_menu.add_command(label="Сетка",
                              command=lambda: self.match_panel.toggle_grid())
        view_menu.add_command(label="Подписи фаз",
                              command=lambda: self.match_panel.toggle_labels())
        view_menu.add_command(label="Расчётный сигнал",
                              command=lambda: self.match_panel.toggle_calculated())
        view_menu.add_separator()
        view_menu.add_command(label="Сохранить рисунок…",
                              command=lambda: self.match_panel.export_png_dialog())
        view_menu.add_command(label="Отчёт", command=lambda: self.notebook.select(self.tab_result))
        view_menu.add_command(label="Настройки",
                              command=lambda: self.notebook.select(self.tab_settings))
        menubar.add_cascade(label="Вид", menu=view_menu)

        help_menu = tk.Menu(menubar, tearoff=0)
        help_menu.add_command(label="Открыть папку с результатами сессии",
                              command=self._open_work_dir)
        help_menu.add_command(label="О программе", command=self._about)
        menubar.add_cascade(label="Справка", menu=help_menu)

        self.root.config(menu=menubar)
        self.menubar = menubar
        self.root.bind("<Control-o>", lambda _e: self._add_files())
        self.root.bind("<F5>", lambda _e: self._start())

    def _build_body(self) -> None:
        """Компоновка окна в стиле Match!.

        Сверху — панель инструментов, слева — задание и очередь файлов,
        в центре — сопоставление (слоёный вид), под ним — отчёт, настройки
        и расчёт по составу. Внизу — строка состояния с отсчётом 2θ/d.
        """
        self._build_toolbar()

        body = ttk.Frame(self.root, padding=(6, 0))
        body.pack(fill="both", expand=True)

        paned = ttk.PanedWindow(body, orient=tk.HORIZONTAL)
        paned.pack(fill="both", expand=True)
        self._main_paned = paned

        # --- левая панель: задание и файлы ---------------------------------
        left = ttk.Frame(paned)
        paned.add(left, weight=0)
        self.left_notebook = ttk.Notebook(left)
        self.left_notebook.pack(fill="both", expand=True)
        self.tab_process = ttk.Frame(self.left_notebook, padding=8)
        self.tab_files = ttk.Frame(self.left_notebook, padding=8)
        self.left_notebook.add(self.tab_process, text="  Задание  ")
        self.left_notebook.add(self.tab_files, text="  Файлы  ")

        # --- центр: сопоставление и отчёт ----------------------------------
        right = ttk.Frame(paned)
        paned.add(right, weight=1)
        vertical = ttk.PanedWindow(right, orient=tk.VERTICAL)
        vertical.pack(fill="both", expand=True)
        self._vertical_paned = vertical

        self.match_panel = MatchPanel(vertical)
        self.match_panel.on_evaluate = self._evaluate_candidates
        self.match_panel.on_add_phase = self._add_candidate_as_phase
        vertical.add(self.match_panel, weight=1)

        self.notebook = ttk.Notebook(vertical)
        vertical.add(self.notebook, weight=0)
        # содержимое вкладок прокручивается: иначе высокая вкладка распирает окно
        self.tab_result = ScrollableArea(self.notebook, height=240)
        self.tab_settings = ScrollableArea(self.notebook, height=240)
        self.tab_theory_area = ScrollableArea(self.notebook, height=240)
        self.tab_theory = TheoryTab(self.tab_theory_area.body,
                                     on_model_saved=self._theory_model_saved)
        self.tab_theory.pack(fill="both", expand=True)
        self.notebook.add(self.tab_result, text="  Отчёт  ")
        self.notebook.add(self.tab_settings, text="  Настройки  ")
        self.notebook.add(self.tab_theory_area, text="  Расчёт по составу  ")

        self._build_process_tab()
        self._build_files_tab()
        self._build_settings_tab()
        self._build_result_tab()
        self._build_statusbar()
        self._fill_toolbar()
        self.root.after(80, self._set_initial_sashes)

    def _build_toolbar(self) -> None:
        """Панель инструментов: каркас (кнопки добавляются после сборки тела)."""
        self._toolbar = ttk.Frame(self.root, padding=(6, 4))
        self._toolbar.pack(fill="x")

    def _fill_toolbar(self) -> None:
        """Кнопки панели инструментов: действия с файлами и управление видом."""
        bar = self._toolbar

        ttk.Button(bar, text="Добавить файлы…",
                   command=self._add_files).pack(side="left")
        ttk.Button(bar, text="Демо-данные",
                   command=self._add_demo).pack(side="left", padx=4)
        self.toolbar_run_button = ttk.Button(bar, text="Обработать",
                                             command=self._start,
                                             style="Accent.TButton")
        self.toolbar_run_button.pack(side="left")
        ttk.Separator(bar, orient="vertical").pack(side="left", fill="y", padx=8)

        ttk.Button(bar, text="Zoom +", width=8,
                   command=lambda: self.match_panel.zoom_in()).pack(side="left")
        ttk.Button(bar, text="Zoom −", width=8,
                   command=lambda: self.match_panel.zoom_out()).pack(side="left", padx=3)
        ttk.Button(bar, text="Вписать", width=8,
                   command=lambda: self.match_panel.zoom_fit()).pack(side="left")
        ttk.Separator(bar, orient="vertical").pack(side="left", fill="y", padx=8)

        ttk.Checkbutton(bar, text="Сетка", variable=self.match_panel.grid_var,
                        command=lambda: self.match_panel.toggle_grid()).pack(side="left")
        ttk.Checkbutton(bar, text="Подписи", variable=self.match_panel.labels_var,
                        command=lambda: self.match_panel.toggle_labels()).pack(side="left", padx=4)
        ttk.Checkbutton(bar, text="Расчёт", variable=self.match_panel.calc_var,
                        command=lambda: self.match_panel.toggle_calculated()).pack(side="left")
        ttk.Separator(bar, orient="vertical").pack(side="left", fill="y", padx=8)

        ttk.Button(bar, text="Сохранить рисунок…",
                   command=lambda: self.match_panel.export_png_dialog()).pack(side="left")
        ttk.Button(bar, text="Папка результатов",
                   command=self._open_result_folder).pack(side="left", padx=4)

    def _build_statusbar(self) -> None:
        """Строка состояния: отсчёт 2θ/d слева, образец и режим справа."""
        bar = ttk.Frame(self.root, padding=(8, 2))
        bar.pack(fill="x")
        self._cursor_var = tk.StringVar(value="2θ: —   d: —   I: —")
        ttk.Label(bar, textvariable=self._cursor_var).pack(side="left")
        self.match_panel.on_cursor_text = self._set_cursor_text
        self._sample_var = tk.StringVar(value="Образец не выбран")
        ttk.Label(bar, textvariable=self._sample_var,
                  style="Hint.TLabel").pack(side="right", padx=(10, 0))
        ttk.Label(bar, textvariable=self.match_panel.hint_var,
                  style="Hint.TLabel").pack(side="right", padx=(10, 0))
        ttk.Label(bar, textvariable=self._status_var,
                  style="Status.TLabel").pack(side="right")

    def _set_cursor_text(self, text: str) -> None:
        """Отсчёт перекрестия в строке состояния."""
        self._cursor_var.set(text)

    def _set_initial_sashes(self, attempt: int = 0) -> None:
        """Начальные размеры панелей: графу — больше места, отчёту — треть.

        Размеры панелей известны только после размещения окна, поэтому
        положение перемычки уточняется в несколько попыток.
        """
        try:
            height = self._vertical_paned.winfo_height()
            width = self._main_paned.winfo_width()
            settled = True
            if height > 300:
                self._vertical_paned.sashpos(0, int(height * 0.64))
            else:
                settled = False
            if width > 600:
                self._main_paned.sashpos(0, 285)
            else:
                settled = False
            if not settled and attempt < 40:
                self.root.after(50, lambda: self._set_initial_sashes(attempt + 1))
        except tk.TclError:  # pragma: no cover - окно уже закрыто
            pass

    # -- вкладка «Задание» ---------------------------------------------------

    def _build_process_tab(self) -> None:
        """Левая панель: что сделать и с какими параметрами."""
        tab = self.tab_process

        mode_frame = ttk.LabelFrame(tab, text="Что сделать", padding=6)
        mode_frame.pack(fill="x")
        self.mode_var = tk.StringVar(value=MODE_IDENTIFY)
        self.mode_buttons: list[ttk.Radiobutton] = []
        for row, (mode, label) in enumerate(MODE_LABELS.items()):
            button = ttk.Radiobutton(
                mode_frame, text=label, value=mode, variable=self.mode_var,
                command=self._on_mode_change)
            button.grid(row=row, column=0, sticky="w")
            self.mode_buttons.append(button)
        self.mode_hint = ttk.Label(mode_frame, text="", style="Hint.TLabel",
                                   wraplength=240, justify="left")
        self.mode_hint.grid(row=len(MODE_LABELS), column=0, sticky="w", pady=(6, 0))
        self._on_mode_change()

        # --- параметры ---
        params = ttk.LabelFrame(tab, text="Параметры", padding=6)
        params.pack(fill="x", pady=(8, 0))
        params.columnconfigure(0, weight=1, uniform="param")
        params.columnconfigure(1, weight=1, uniform="param")

        ttk.Label(params, text="2θ от, °").grid(row=0, column=0, sticky="w")
        self.two_min = tk.StringVar(value="10")
        ttk.Entry(params, textvariable=self.two_min, width=9).grid(row=1, column=0, sticky="w")

        ttk.Label(params, text="2θ до, °").grid(row=0, column=1, sticky="w", padx=(6, 0))
        self.two_max = tk.StringVar(value="80")
        ttk.Entry(params, textvariable=self.two_max, width=9).grid(row=1, column=1, sticky="w",
                                                                   padx=(6, 0))

        ttk.Label(params, text="Фон").grid(row=2, column=0, sticky="w",
                                           pady=(8, 0))
        self.background_method = tk.StringVar(value="polynomial")
        ttk.Combobox(params, textvariable=self.background_method, values=BACKGROUND_METHODS,
                     state="readonly", width=13).grid(row=3, column=0, sticky="w",
                                                     pady=(2, 0))

        ttk.Label(params, text="Порог пиков").grid(row=4, column=0, sticky="w", pady=(8, 0))
        thresh_frame = ttk.Frame(params)
        thresh_frame.grid(row=5, column=0, columnspan=2, sticky="w", pady=(2, 0))
        self.threshold_mode = tk.StringVar(value="fraction")
        ttk.Combobox(thresh_frame, textvariable=self.threshold_mode,
                     values=("fraction", "absolute"), state="readonly",
                     width=9).pack(side="left")
        self.threshold_value = tk.StringVar(value="0.02")
        ttk.Entry(thresh_frame, textvariable=self.threshold_value, width=7).pack(side="left",
                                                                                  padx=(4, 0))
        ttk.Label(params, text="доля макс. / counts", style="Hint.TLabel").grid(
            row=6, column=0, columnspan=2, sticky="w")

        self._build_spectrum_tab(tab)

        # --- запуск ---
        run_frame = ttk.Frame(tab)
        run_frame.pack(fill="x", pady=(10, 0))
        self.run_button = ttk.Button(run_frame, text="Обработать 0 файлов",
                                     command=self._start, style="Accent.TButton")
        self.run_button.pack(fill="x")
        ttk.Button(run_frame, text="Повторить файлы с ошибкой",
                   command=self._retry_failed).pack(fill="x", pady=(4, 0))
        ttk.Button(run_frame, text="Открыть папку с результатами",
                   command=self._open_result_folder).pack(fill="x", pady=(4, 0))
        ttk.Label(run_frame, textvariable=self._progress_var,
                  style="Hint.TLabel").pack(fill="x", pady=(6, 0))

    def _build_spectrum_tab(self, parent) -> None:
        """Блок выбора излучения: одночастотное, дублет или свой набор."""
        frame = ttk.LabelFrame(parent, text="Излучение", padding=6)
        frame.pack(fill="x", pady=(8, 0))
        frame.columnconfigure(1, weight=1)

        ttk.Label(frame, text="Режим").grid(row=0, column=0, sticky="w")
        self.spectrum_mode = tk.StringVar(value=spectrum.MODE_SINGLE)
        self.cmb_spectrum_mode = ttk.Combobox(
            frame, textvariable=self.spectrum_mode,
            values=tuple(spectrum.MODE_LABELS.values()), state="readonly", width=18)
        self.cmb_spectrum_mode.grid(row=0, column=1, sticky="w", padx=(6, 0))
        self.cmb_spectrum_mode.bind("<<ComboboxSelected>>", self._on_spectrum_mode_change)

        ttk.Label(frame, text="λ₁, Å").grid(row=1, column=0, sticky="w", pady=(6, 0))
        wave_frame = ttk.Frame(frame)
        wave_frame.grid(row=1, column=1, sticky="w", padx=(6, 0), pady=(6, 0))
        self.wavelength = tk.StringVar(value="1.5406")
        self.entry_wavelength = ttk.Entry(wave_frame, textvariable=self.wavelength, width=9)
        self.entry_wavelength.pack(side="left")
        self.wave_unit = tk.StringVar(value="Å")
        self.cmb_wave_unit = ttk.Combobox(wave_frame, textvariable=self.wave_unit,
                                          values=("Å", "нм"), width=4, state="readonly")
        self.cmb_wave_unit.pack(side="left", padx=(4, 0))

        ttk.Label(frame, text="λ₂, Å").grid(row=2, column=0, sticky="w")
        self.wavelength2 = tk.StringVar(value=f"{spectrum.CU_KA2_A:.4f}")
        self.entry_wavelength2 = ttk.Entry(frame, textvariable=self.wavelength2, width=9)
        self.entry_wavelength2.grid(row=2, column=1, sticky="w", padx=(6, 0))

        ttk.Label(frame, text="I(Kα2)/I(Kα1)").grid(row=3, column=0, sticky="w", pady=(6, 0))
        self.spectrum_ratio = tk.StringVar(value=f"{spectrum.KA2_RATIO:.2f}")
        self.entry_spectrum_ratio = ttk.Entry(frame, textvariable=self.spectrum_ratio, width=9)
        self.entry_spectrum_ratio.grid(row=3, column=1, sticky="w", padx=(6, 0), pady=(6, 0))

        ttk.Label(frame, text="Источник λ₁").grid(row=4, column=0, sticky="w")
        self.spectrum_source = tk.StringVar(value=spectrum.SOURCE_USER)
        self.cmb_spectrum_source = ttk.Combobox(
            frame, textvariable=self.spectrum_source,
            values=(spectrum.SOURCE_USER, spectrum.SOURCE_HEADER),
            state="readonly", width=18)
        self.cmb_spectrum_source.grid(row=4, column=1, sticky="w", padx=(6, 0))
        ttk.Button(frame, text="Взять λ из файла",
                   command=self._take_wavelength_from_file).grid(row=4, column=2,
                                                                 sticky="w", padx=(6, 0))

        ttk.Label(frame, text="Источник длины волны").grid(row=5, column=0, columnspan=2,
                                                           sticky="w", pady=(8, 0))
        self.wave_source = tk.StringVar(value="по умолчанию: Cu Kα1 = 1.5406 Å")
        ttk.Entry(frame, textvariable=self.wave_source, width=30).grid(
            row=6, column=0, columnspan=2, sticky="we")

        self.spectrum_hint = tk.StringVar(value="")
        ttk.Label(frame, textvariable=self.spectrum_hint, style="Hint.TLabel",
                  wraplength=250, justify="left").grid(row=7, column=0, columnspan=2,
                                                       sticky="w", pady=(6, 0))
        self._on_spectrum_mode_change()

    def _on_spectrum_mode_change(self, _event=None) -> None:
        """Включает и выключает поля второй линии в зависимости от режима."""
        labels = {value: key for key, value in spectrum.MODE_LABELS.items()}
        mode = labels.get(self.spectrum_mode.get(), spectrum.MODE_SINGLE)
        single = mode == spectrum.MODE_SINGLE
        state = "disabled" if single else "normal"
        for widget in (self.entry_wavelength2, self.entry_spectrum_ratio):
            widget.configure(state=state)
        self.cmb_spectrum_source.configure(state="readonly" if single else "disabled")
        if single:
            self.spectrum_hint.set(
                "Одна линия излучения. " + spectrum.MONOCHROMATOR_HINT)
        elif mode == spectrum.MODE_DOUBLET:
            self.spectrum_hint.set(
                "Пресет Cu Kα1/Kα2: 1,5406 Å и 1,5444 Å, отношение 0,5 — "
                "обе величины редактируются. " + spectrum.MONOCHROMATOR_HINT)
        else:
            self.spectrum_hint.set(
                "Свой набор компонент: две линии с заданным отношением "
                "интенсивностей. " + spectrum.MONOCHROMATOR_HINT)

    def _selected_queue_item(self) -> dict | None:
        """Строка очереди, выбранная пользователем (или None)."""
        selection = self.queue_tree.selection()
        if not selection:
            return None
        for item in self.session.state()["items"]:
            if item["id"] == selection[0]:
                return item
        return None

    def _take_wavelength_from_file(self) -> None:
        """Берёт длину волны из заголовка файла измерений (.mdi)."""
        from ..io_profiles import read_mdi_header

        item = self._selected_queue_item()
        if item is None:
            messagebox.showinfo("Файл не выбран",
                                "Сначала выберите файл в очереди «Файлы».")
            return
        path = item.get("source_path")
        if not path or Path(path).suffix.lower() != ".mdi":
            messagebox.showinfo(
                "Нет заголовка",
                "Длина волны из заголовка читается только для файлов .mdi. "
                "Для остальных форматов укажите её вручную.")
            return
        try:
            header = read_mdi_header(Path(path))
        except Exception as error:
            messagebox.showerror("Заголовок не прочитан", str(error))
            return
        wavelength = header.get("wavelength_A")
        if not wavelength:
            messagebox.showwarning(
                "В заголовке нет длины волны",
                "В заголовке файла нет значения длины волны — укажите её вручную.")
            return
        self.spectrum_mode.set(spectrum.MODE_LABELS[spectrum.MODE_SINGLE])
        self.wavelength.set(f"{float(wavelength):.5f}")
        self.spectrum_source.set(spectrum.SOURCE_HEADER)
        self._on_spectrum_mode_change()
        mono = header.get("monochromator")
        note = "включён" if mono else ("выключен" if mono is not None else "не указан")
        self.spectrum_hint.set(
            f"λ = {float(wavelength):.5f} Å взята из заголовка файла "
            f"(монохроматор: {note}). " + spectrum.MONOCHROMATOR_HINT)

    # -- вкладка «Файлы» ----------------------------------------------------

    def _build_files_tab(self) -> None:
        """Очередь файлов на обработку (левая панель)."""
        tab = self.tab_files

        buttons = ttk.Frame(tab)
        buttons.pack(fill="x")
        top_row = ttk.Frame(buttons)
        top_row.pack(fill="x")
        ttk.Button(top_row, text="Добавить", width=8,
                   command=self._add_files).pack(side="left")
        ttk.Button(top_row, text="Папка", width=6,
                   command=self._add_folder).pack(side="left", padx=3)
        ttk.Button(top_row, text="Демо", width=5,
                   command=self._add_demo).pack(side="left")
        bottom_row = ttk.Frame(buttons)
        bottom_row.pack(fill="x", pady=(3, 0))
        ttk.Button(bottom_row, text="Удалить", width=8,
                   command=self._remove_selected).pack(side="left")
        ttk.Button(bottom_row, text="Очистить", width=8,
                   command=self._clear_queue).pack(side="left", padx=3)

        columns = ("name", "status", "message")
        self.queue_tree = ttk.Treeview(tab, columns=columns, show="headings",
                                       height=12, style="Match.Treeview")
        headings = {"name": "Файл", "status": "Состояние", "message": "Сообщение"}
        widths = {"name": 108, "status": 58, "message": 88}
        for column in columns:
            self.queue_tree.heading(column, text=headings[column])
            self.queue_tree.column(column, width=widths[column],
                                   stretch=(column == "message"))
        self.queue_tree.pack(fill="both", expand=True, pady=(8, 0))
        self.queue_tree.bind("<Double-1>", lambda _e: self._open_result())

        ttk.Label(tab, text="Двойной щелчок — показать результат в виде сопоставления.",
                  style="Hint.TLabel", wraplength=250).pack(anchor="w", pady=(6, 0))

    # -- вкладка «Настройки» ------------------------------------------------

    def _build_settings_tab(self) -> None:
        tab = ttk.Frame(self.tab_settings.body, padding=6)
        tab.pack(fill="both", expand=True)

        frame = ttk.LabelFrame(tab, text="Уточнение и анализ", padding=8)
        frame.pack(fill="x")
        for col in range(6):
            frame.columnconfigure(col, weight=1)

        ttk.Label(frame, text="Метод уточнения").grid(row=0, column=0, sticky="w")
        self.refine_method = tk.StringVar(value="le_bail")
        ttk.Combobox(frame, textvariable=self.refine_method, values=REFINE_METHODS,
                     state="readonly", width=12).grid(row=1, column=0, sticky="w")

        ttk.Label(frame, text="Вход уточнения").grid(row=0, column=1, sticky="w", padx=(10, 0))
        self.refine_input = tk.StringVar(value="smoothed")
        ttk.Combobox(frame, textvariable=self.refine_input, values=REFINE_INPUTS,
                     state="readonly", width=12).grid(row=1, column=1, sticky="w", padx=(10, 0))

        ttk.Label(frame, text="Модель ширины").grid(row=0, column=2, sticky="w", padx=(10, 0))
        self.width_model = tk.StringVar(value="williamson_hall")
        ttk.Combobox(frame, textvariable=self.width_model, values=WIDTH_MODELS,
                     state="readonly", width=16).grid(row=1, column=2, sticky="w", padx=(10, 0))

        ttk.Label(frame, text="Предел итераций").grid(row=0, column=3, sticky="w", padx=(10, 0))
        self.max_iterations = tk.StringVar(value="200")
        ttk.Entry(frame, textvariable=self.max_iterations, width=8).grid(row=1, column=3, sticky="w", padx=(10, 0))

        ttk.Label(frame, text="Порог score").grid(row=0, column=4, sticky="w", padx=(10, 0))
        self.min_score = tk.StringVar(value="60")
        ttk.Entry(frame, textvariable=self.min_score, width=8).grid(row=1, column=4, sticky="w", padx=(10, 0))

        ttk.Label(frame, text="Сглаживание разности").grid(row=0, column=5, sticky="w", padx=(10, 0))
        self.plot_smoothing = tk.StringVar(value="21")
        ttk.Entry(frame, textvariable=self.plot_smoothing, width=8).grid(row=1, column=5, sticky="w", padx=(10, 0))

        self.counts_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(
            frame, text="Данные — счётчики (пуассоновские веса 1/λ)",
            variable=self.counts_var).grid(row=2, column=0, columnspan=4, sticky="w", pady=(10, 0))
        ttk.Label(
            frame, text="Нужно, если в файлах нет столбца σ: включите, чтобы получить χ², GOF и Rexp",
            style="Hint.TLabel").grid(row=2, column=4, columnspan=2, sticky="w", pady=(10, 0))

        paths = ttk.LabelFrame(tab, text="Файлы", padding=8)
        paths.pack(fill="x", pady=(10, 0))
        paths.columnconfigure(1, weight=1)

        ttk.Label(paths, text="База эталонов (CSV)").grid(row=0, column=0, sticky="w")
        self.database_path = tk.StringVar()
        ttk.Entry(paths, textvariable=self.database_path).grid(row=0, column=1, sticky="we")
        ttk.Button(paths, text="Обзор…", command=self._pick_database).grid(row=0, column=2, padx=(6, 0))

        ttk.Label(paths, text="Модель фаз (JSON)").grid(row=1, column=0, sticky="w", pady=(6, 0))
        self.phase_model_path = tk.StringVar()
        ttk.Entry(paths, textvariable=self.phase_model_path).grid(row=1, column=1, sticky="we", pady=(6, 0))
        ttk.Button(paths, text="Обзор…", command=self._pick_phase_model).grid(row=1, column=2, padx=(6, 0))

        advanced = ttk.LabelFrame(tab, text="Произвольный JSON конфигурации", padding=8)
        advanced.pack(fill="both", expand=True, pady=(10, 0))
        advanced.columnconfigure(0, weight=1)
        advanced.rowconfigure(1, weight=1)
        ttk.Label(advanced, textvariable=self._advanced_hint, style="Hint.TLabel").grid(
            row=0, column=0, sticky="w")
        text = tk.Text(advanced, height=8, wrap="none")
        text.grid(row=1, column=0, sticky="nsew", pady=(4, 0))
        self._advanced_text = text

        configs = ttk.Frame(tab)
        configs.pack(fill="x", pady=(8, 0))
        ttk.Label(configs, text="Конфигурация").pack(side="left")
        ttk.Entry(configs, textvariable=self._config_name, width=24).pack(side="left", padx=6)
        ttk.Button(configs, text="Сохранить", command=self._save_config).pack(side="left")
        ttk.Button(configs, text="Загрузить…", command=self._load_config).pack(side="left", padx=6)

    # -- вкладка «Результат» ------------------------------------------------

    def _build_result_tab(self) -> None:
        """Отчёт: показатели, сходимость, состав фаз, графики."""
        tab = ttk.Frame(self.tab_result.body, padding=6)
        tab.pack(fill="both", expand=True)
        self.result_hint = tk.StringVar(value="Выберите файл в очереди и нажмите «Обработать».")
        ttk.Label(tab, textvariable=self.result_hint, style="Hint.TLabel").pack(anchor="w")

        top = ttk.Frame(tab)
        top.pack(fill="x", pady=(4, 0))
        ttk.Label(top, text="Показатели качества").pack(side="left")
        ttk.Button(top, text="Экспорт отчёта…",
                   command=self._export_report).pack(side="right", padx=(0, 6))
        ttk.Button(top, text="Обновить", command=self._open_result).pack(side="right")

        metrics_frame = ttk.LabelFrame(tab, text="Показатели", padding=4)
        metrics_frame.pack(fill="both", expand=True, pady=(4, 0))
        self.metrics_tree = ttk.Treeview(metrics_frame, columns=("title", "value", "note"),
                                          show="headings", height=6)
        self.metrics_tree.heading("title", text="Величина")
        self.metrics_tree.heading("value", text="Значение")
        self.metrics_tree.heading("note", text="Пояснение / причина")
        self.metrics_tree.column("title", width=250, stretch=False)
        self.metrics_tree.column("value", width=100, stretch=False, anchor="e")
        self.metrics_tree.column("note", width=420, stretch=True)
        metrics_scroll = ttk.Scrollbar(metrics_frame, orient="vertical",
                                        command=self.metrics_tree.yview)
        self.metrics_tree.configure(yscrollcommand=metrics_scroll.set)
        self.metrics_tree.grid(row=0, column=0, sticky="nsew")
        metrics_scroll.grid(row=0, column=1, sticky="ns")
        metrics_frame.columnconfigure(0, weight=1)
        metrics_frame.rowconfigure(0, weight=1)
        self.metrics_tree.bind("<Double-1>", self._show_metric_hint)

        conv_frame = ttk.LabelFrame(tab, text="Сходимость уточнения", padding=4)
        conv_frame.pack(fill="x", pady=(6, 0))
        self.convergence_text = tk.Text(conv_frame, height=6, width=80, wrap="word")
        conv_scroll = ttk.Scrollbar(conv_frame, orient="vertical",
                                     command=self.convergence_text.yview)
        self.convergence_text.configure(yscrollcommand=conv_scroll.set)
        self.convergence_text.grid(row=0, column=0, sticky="nsew")
        conv_scroll.grid(row=0, column=1, sticky="ns")
        conv_frame.columnconfigure(0, weight=1)
        self.convergence_text.configure(state="disabled")

        phases_frame = ttk.LabelFrame(tab, text="Состав фаз", padding=4)
        phases_frame.pack(fill="x", pady=(6, 0))
        self.phases_tree = ttk.Treeview(phases_frame, show="headings", height=4)
        phases_scroll = ttk.Scrollbar(phases_frame, orient="vertical",
                                       command=self.phases_tree.yview)
        self.phases_tree.configure(yscrollcommand=phases_scroll.set)
        self.phases_tree.grid(row=0, column=0, sticky="nsew")
        phases_scroll.grid(row=0, column=1, sticky="ns")
        phases_frame.columnconfigure(0, weight=1)

        plots_frame = ttk.LabelFrame(tab, text="Графики", padding=4)
        plots_frame.pack(fill="both", expand=True, pady=(6, 0))
        self.plots_canvas = tk.Canvas(plots_frame, height=170, background="white")
        self.plots_canvas.pack(fill="both", expand=True)

    # -- параметры ----------------------------------------------------------

    def _load_params(self) -> None:
        params = self.session.params
        self.mode_var.set(params.get("mode", MODE_IDENTIFY))
        self.two_min.set(str(params.get("two_theta_min", 10)))
        self.two_max.set(str(params.get("two_theta_max", 80)))
        self.wavelength.set(str(params.get("wavelength", 1.5406)))
        self.wave_unit.set(params.get("wavelength_unit", "Å"))
        self.wave_source.set(params.get("wavelength_source", ""))
        mode = str(params.get("spectrum_mode") or spectrum.MODE_SINGLE)
        self.spectrum_mode.set(spectrum.MODE_LABELS.get(mode, spectrum.MODE_LABELS[
            spectrum.MODE_SINGLE]))
        self.wavelength2.set(str(params.get("wavelength2", spectrum.CU_KA2_A)))
        self.spectrum_ratio.set(str(params.get("spectrum_ratio", spectrum.KA2_RATIO)))
        self.spectrum_source.set(str(params.get("spectrum_source")
                                    or spectrum.SOURCE_USER))
        self._on_spectrum_mode_change()
        self.background_method.set(params.get("background_method", "polynomial"))
        self.threshold_mode.set(params.get("peak_threshold_mode", "fraction"))
        self.threshold_value.set(str(params.get("peak_threshold_value", 0.02)))
        self.database_path.set(str(params.get("database_path", "")))
        self.phase_model_path.set(str(params.get("phase_model_path", "")))

    def _collect_params(self) -> dict:
        """Собирает параметры из полей окна в формат сессии."""
        advanced = {}
        text = self._advanced_text.get("1.0", "end").strip()
        if text:
            import json

            try:
                parsed = json.loads(text)
                if isinstance(parsed, dict):
                    advanced = parsed
                else:
                    self._advanced_hint.set("JSON должен быть объектом {…} — показанные ниже настройки применены без изменений")
            except ValueError as error:
                self._advanced_hint.set(f"JSON не разобран ({error}) — применены остальные настройки")

        advanced.update({
            "refine": {
                "method": self.refine_method.get(),
                "input": self.refine_input.get(),
                "width": {"model": self.width_model.get()},
                "max_iterations": self._int(self.max_iterations, 200),
                "counts": bool(self.counts_var.get()),
                "plot_smoothing_points": self._int(self.plot_smoothing, 21),
            },
            "analyze": {"min_score": self._float(self.min_score, 60.0)},
        })

        labels = {value: key for key, value in spectrum.MODE_LABELS.items()}
        return {
            "mode": self.mode_var.get(),
            "two_theta_min": self._float(self.two_min, 10.0),
            "two_theta_max": self._float(self.two_max, 80.0),
            "wavelength": self._float(self.wavelength, 1.5406),
            "wavelength_unit": self.wave_unit.get(),
            "wavelength_source": self.wave_source.get(),
            "spectrum_mode": labels.get(self.spectrum_mode.get(), spectrum.MODE_SINGLE),
            "wavelength2": self._float(self.wavelength2, spectrum.CU_KA2_A),
            "spectrum_ratio": self._float(self.spectrum_ratio, spectrum.KA2_RATIO),
            "spectrum_source": self.spectrum_source.get() or spectrum.SOURCE_USER,
            "background_method": self.background_method.get(),
            "peak_threshold_mode": self.threshold_mode.get(),
            "peak_threshold_value": self._float(self.threshold_value, 0.02),
            "phase_model_path": self.phase_model_path.get().strip(),
            "database_path": self.database_path.get().strip(),
            "source_folder": "",
            "advanced": advanced,
        }

    @staticmethod
    def _text(value) -> str:
        """Текст из поля окна: и строка, и переменная Tk (StringVar)."""
        getter = getattr(value, "get", None)
        if callable(getter):
            try:
                return str(getter())
            except Exception:  # pragma: no cover
                return ""
        return "" if value is None else str(value)

    @staticmethod
    def _float(value, fallback: float) -> float:
        try:
            return float(DesktopApp._text(value).strip().replace(",", "."))
        except (TypeError, ValueError):
            return fallback

    @staticmethod
    def _int(value, fallback: int) -> int:
        try:
            return int(float(DesktopApp._text(value).strip().replace(",", ".")))
        except (TypeError, ValueError):
            return fallback

    def _push_params(self) -> None:
        self.session.set_params(self._collect_params())

    def _on_mode_change(self) -> None:
        mode = self.mode_var.get()
        hints = {
            MODE_PEAKS: "Подготовка профиля: фон, сглаживание, поиск пиков, d по Брэггу, SNR.",
            MODE_IDENTIFY: "Поиск фаз по базе эталонов, затем уточчение найденных кандидатов "
                          "и итоговый отчёт.",
            MODE_REFINE: "Уточнение по заданной модели фаз (файл JSON) и итоговый отчёт.",
        }
        self.mode_hint.configure(text=hints.get(mode, ""))
        self.phase_model_path_entry_state = self.mode_var.get() == MODE_REFINE

    # -- очередь ------------------------------------------------------------

    def _add_files(self) -> None:
        paths = filedialog.askopenfilenames(
            title="Выберите дифрактограммы",
            filetypes=[("Данные XRD", "*.xy *.dat *.txt *.csv *.mdi *.xrdml"),
                       ("Все файлы", "*.*")],
        )
        if not paths:
            return
        entries = [{"name": Path(p).name, "path": p} for p in paths]
        self.session.add_items(entries)
        self._refresh_queue()

    def _add_folder(self) -> None:
        folder = filedialog.askdirectory(title="Выберите папку с дифрактограммами")
        if not folder:
            return
        folder_path = Path(folder)
        files = sorted(p for p in folder_path.iterdir()
                       if p.is_file() and p.suffix.lower() in SUPPORTED)
        if not files:
            messagebox.showwarning(
                "Нет файлов",
                f"В папке {folder} нет поддерживаемых файлов "
                f"(ожидаются {', '.join(sorted(SUPPORTED))}).")
            return
        self.session.add_items([{"name": p.name, "path": str(p)} for p in files])
        self._refresh_queue()

    def _add_demo(self) -> None:
        self.session.add_demo_files()
        self._refresh_queue()

    def _remove_selected(self) -> None:
        for item_id in self.queue_tree.selection():
            self.session.remove_item(item_id)
        self._refresh_queue()

    def _clear_queue(self) -> None:
        self.session.clear()
        self._refresh_queue()

    def _refresh_queue(self) -> None:
        state = self.session.state()
        self.queue_tree.delete(*self.queue_tree.get_children())
        for item in state["items"]:
            self.queue_tree.insert(
                "", "end", iid=item["id"],
                values=(item["name"],
                        STATUS_LABELS.get(item["status"], item["status"]),
                        item.get("message") or ""))
        total = state["total"]
        self.run_button.configure(text=f"Обработать {total} файл(ов)")
        self.toolbar_run_button.configure(text=f"Обработать {total}")
        self._progress_var.set(state["progress_text"])

    # -- запуск -------------------------------------------------------------

    def _start(self) -> None:
        if self.session.state()["busy"] or self._batch_active:
            messagebox.showinfo("Уже выполняется", "Обработка уже идёт — дождитесь окончания.")
            return
        self._push_params()
        mode = self.mode_var.get()
        phase_model = self.phase_model_path.get().strip() or None
        if mode == MODE_REFINE and not phase_model:
            messagebox.showwarning(
                "Нужна модель фаз",
                "Для режима «Уточнить заданные фазы» укажите файл JSON с моделями фаз "
                "(вкладка «Настройки»).")
            return
        self._batch_active = True
        self._batch_mode = mode
        self._batch_phase_model = phase_model
        self._batch_queue = self._pending_ids()
        self._status_var.set("Обработка…")
        self._step_batch()

    def _pending_ids(self) -> list[str]:
        """Файлы очереди, которые ещё нужно обработать (в порядке очереди)."""
        return [item["id"] for item in self.session.state()["items"]
                if item["status"] in ("ready", "failed", "error")]

    def _step_batch(self) -> None:
        """Обрабатывает один файл за шаг — в главном потоке окна.

        Расчёты идут в главном потоке намеренно: в рабочем потоке сборщик
        мусора освобождает объекты Tk не в том потоке, и интерпретатор
        аварийно завершается. Шаг за шагом окно остаётся отзывчивым между
        файлами, а прогресс виден после каждого.
        """
        if not self._batch_queue:
            self._batch_active = False
            state = self.session.state()
            self._status_var.set(f"Готово {state['done']} из {state['total']}"
                                 + (f", ошибок: {state['failed']}" if state["failed"] else ""))
            self._progress_var.set(state["progress_text"])
            return
        item_id = self._batch_queue.pop(0)
        try:
            result = self.session.process_next(self._batch_mode, self._batch_phase_model,
                                               item_id=item_id)
        except Exception as error:  # pragma: no cover - защита интерфейса
            self._batch_active = False
            messagebox.showerror("Ошибка обработки", str(error))
            return
        self._refresh_queue()
        if result.get("ok"):
            state = self.session.state()
            self._status_var.set(f"Готово {state['done']} из {state['total']}")
            self._show_sample(item_id)
            self.root.after(10, self._step_batch)
            return
        self._batch_active = False
        state = self.session.state()
        if result.get("finished"):
            self._status_var.set(f"Готово {state['done']} из {state['total']}")
        else:
            self._status_var.set("Обработка не запущена")
            messagebox.showwarning("Не удалось обработать", result.get("error", ""))

    def _retry_failed(self) -> None:
        failed = [item for item in self.session.state()["items"]
                  if item["status"] in (STATUS_FAILED, STATUS_ERROR)]
        if not failed:
            messagebox.showinfo("Нечего повторять", "Ошибок в очереди нет.")
            return
        self._push_params()
        self._batch_active = True
        self._batch_mode = self.mode_var.get()
        self._batch_phase_model = self.phase_model_path.get().strip() or None
        self._status_var.set("Обработка…")
        self._step_batch()

    # -- опрос состояния ----------------------------------------------------

    def _start_polling(self) -> None:
        """Обновление очереди по таймеру (пока окно ждёт результата)."""
        if self._poll_id is None:
            self._poll_id = self.root.after(POLL_MS, self._poll)

    def _poll(self) -> None:
        self._poll_id = None
        try:
            state = self.session.state()
        except Exception:  # pragma: no cover
            state = {"items": [], "busy": False, "progress_text": ""}
        self.queue_tree.delete(*self.queue_tree.get_children())
        for item in state["items"]:
            self.queue_tree.insert(
                "", "end", iid=item["id"],
                values=(item["name"],
                        STATUS_LABELS.get(item["status"], item["status"]),
                        item.get("message") or ""))
        self._progress_var.set(state["progress_text"])
        self._cursor_var.set(self.match_panel.cursor_text)
        if not self._batch_active:
            done = state.get("done", 0)
            failed = state.get("failed", 0)
            self._status_var.set(f"Готово {done} из {state.get('total', 0)}"
                                 + (f", ошибок: {failed}" if failed else ""))
        self._poll_id = self.root.after(POLL_MS, self._poll)

    # -- кандидаты: оценка и добавление фаз ---------------------------------

    def _current_item_id(self) -> str | None:
        """Образец, к которому относятся действия панели сопоставления."""
        selection = self.queue_tree.selection()
        if selection:
            return selection[0]
        for item in self.session.state()["items"]:
            if item["status"] == "done":
                return item["id"]
        return None

    def _evaluate_candidates(self, phase_ids: list[str] | None) -> None:
        """Оценка кандидатов по пробной подгонке (контракт §6)."""
        item_id = self._current_item_id()
        if item_id is None:
            self._status_var.set("Сначала обработайте образец")
            return
        self._status_var.set("Оценка кандидатов по пробной подгонке…")
        self.root.update_idletasks()
        payload = self.session.rank_sample_candidates(item_id, phase_ids)
        if not payload.get("ok"):
            messagebox.showwarning("Оценка не выполнена",
                                   payload.get("error", "не удалось оценить кандидатов"))
            self._status_var.set("Оценка кандидатов не выполнена")
            return
        self.match_panel.set_evaluation(payload)
        self._status_var.set(f"Оценка кандидатов: {payload.get('engine', '')}")

    def _add_candidate_as_phase(self, phase_id: str, decision: dict | None) -> None:
        """Добавляет кандидата в активные фазы образца и пересчитывает уточнение."""
        item_id = self._current_item_id()
        if item_id is None:
            self._status_var.set("Сначала обработайте образец")
            return
        if decision is None:
            # решение не получено — оцениваем кандидата перед добавлением
            payload = self.session.rank_sample_candidates(item_id, [phase_id])
            if not payload.get("ok"):
                messagebox.showwarning("Оценка не выполнена",
                                       payload.get("error", "не удалось оценить кандидата"))
                return
            self.match_panel.set_evaluation(payload)
            for item in payload.get("candidates") or []:
                if str(item.get("phase_id")) == str(phase_id):
                    decision = item
                    break
        verdict = str((decision or {}).get("decision") or "")
        reason = str((decision or {}).get("decision_reason") or "")
        if verdict == "rejected":
            messagebox.showwarning(
                "Кандидат отклонён",
                f"Фаза {phase_id} не подтверждается совместной подгонкой.\n\n{reason}")
            return
        if verdict == "ambiguous":
            if not messagebox.askyesno(
                    "Неоднозначно",
                    f"Решение по фазе {phase_id}: неоднозначно.\n\n{reason}\n\n"
                    "Добавить фазу в модель образца всё равно?"):
                self._status_var.set("Добавление фазы отменено")
                return
        if verdict == "active":
            messagebox.showinfo(
                "Фаза уже активна",
                f"Фаза {phase_id} уже входит в активный набор образца.")
            return
        self._status_var.set(f"Добавление фазы {phase_id} и пересчёт уточнения…")
        self.root.update_idletasks()
        result = self.session.refit_with_phases(item_id, [phase_id])
        if not result.get("ok"):
            self.match_panel.mark_refinement_stale()
            messagebox.showerror("Не удалось добавить фазу",
                                 result.get("error", "уточнение не выполнено"))
            self._status_var.set("Добавление фазы не выполнено")
            return
        self._show_sample(item_id)
        rwp = result.get("rwp")
        shown = "—" if rwp is None else f"{float(rwp) * 100:.2f} %"
        self._status_var.set(
            f"Фаза {phase_id} добавлена; уточнение пересчитано, Rwp = {shown}")

    # -- результат ----------------------------------------------------------

    def _open_result(self) -> None:
        """Открыть результат выбранного файла: отчёт и сопоставление."""
        selection = self.queue_tree.selection()
        if not selection:
            return
        item_id = selection[0]
        self.notebook.select(self.tab_result)
        self._show_sample(item_id)

    def _show_sample(self, item_id: str) -> None:
        """Показать образец: заполнить отчёт и вид сопоставления."""
        detail = self.session.sample_detail(item_id)
        if not detail:
            return
        report = detail.get("report") or {}
        self.result_hint.set(f"Образец: {detail.get('name', '')}"
                             + (f" ({detail.get('sample_id')})" if detail.get("sample_id") else ""))

        self.metrics_tree.delete(*self.metrics_tree.get_children())
        self._metric_notes = []
        for metric in report.get("metrics", []):
            value = metric.get("value")
            if value is None:
                shown = "—"
            elif metric.get("percent"):
                shown = f"{float(value) * 100:.2f}".replace(".", ",") + " %"
            else:
                shown = format_number(value)
            note = metric.get("reason") or metric.get("hint") or ""
            self._metric_notes.append(note)
            self.metrics_tree.insert("", "end", values=(metric.get("title", metric["key"]),
                                                        shown, _shorten(note)))

        convergence = report.get("convergence") or {}
        self.convergence_text.configure(state="normal")
        self.convergence_text.delete("1.0", "end")
        input_block = convergence.get("input") or {}
        lines = [
            f"Метод: {convergence.get('method', '—')}",
            f"Вход уточнения: {input_block.get('kind', '—')} "
            f"({input_block.get('column', '')})",
            f"Итераций: {convergence.get('n_iterations', '—')}",
            f"Причина остановки: {convergence.get('stop_reason', '—')}",
            f"Целевая функция χ²: {format_number(convergence.get('objective_chi2'))}",
            f"Сходимость: {convergence.get('status', '—')}",
            f"Схема весов: {convergence.get('weights_scheme', '—')}",
            f"N точек / P параметров: {convergence.get('n_observations', '—')} / "
            f"{convergence.get('n_independent_parameters', '—')}",
            f"Подавление шума сглаживанием: "
            f"×{format_number(input_block.get('noise_gain', 1.0))}",
        ]
        if input_block.get("note"):
            lines.append(f"Пояснение: {input_block['note']}")
        self.convergence_text.insert("1.0", "\n".join(lines))
        self.convergence_text.configure(state="disabled")

        self.phases_tree.delete(*self.phases_tree.get_children())
        phase_rows = report.get("phases") or []
        if phase_rows:
            keys = [k for k in ("phase_id", "name", "w_percent", "score", "a",
                                "volume_A3", "size_nm", "strain") if k in phase_rows[0]]
            titles = {"phase_id": "Фаза", "name": "Название", "w_percent": "Доля, %",
                      "score": "score", "a": "a, Å", "volume_A3": "V, Å³",
                      "size_nm": "Размер, нм", "strain": "ε, Δd/d"}
            self.phases_tree.configure(columns=keys)
            for key in keys:
                self.phases_tree.heading(key, text=titles.get(key, key))
                self.phases_tree.column(key, width=125 if key != "name" else 210,
                                        stretch=(key == "name"))
            for row in phase_rows:
                self.phases_tree.insert("", "end", values=[_format_cell(k, row.get(k))
                                                          for k in keys])

        self._show_plots(report.get("plots", []))
        self._load_match(item_id)

    def _load_match(self, item_id: str | None = None) -> None:
        """Показывает образец в виде сопоставления (слоёный график)."""
        if item_id is None:
            selection = self.queue_tree.selection()
            if not selection:
                return
            item_id = selection[0]
        detail = self.session.sample_detail(item_id)
        if not detail:
            return
        result_dir = detail.get("result_dir")
        if not result_dir:
            self.match_panel.clear()
            self._sample_var.set("Образец не выбран")
            return
        self._apply_match_config()
        self.match_panel.load_result(result_dir)
        name = detail.get("name", "")
        sample_id = detail.get("sample_id")
        self._sample_var.set(f"Образец: {name}"
                             + (f" ({sample_id})" if sample_id else ""))

    def _apply_match_config(self) -> None:
        """Передаёт панели сопоставления настройки фона и пиков."""
        try:
            preprocess = self.session.build_config().get("preprocess", {}) or {}
        except Exception:  # pragma: no cover - конфигурация не собралась
            return
        background = preprocess.get("background", {}) or {}
        panel = self.match_panel
        panel.background_method = str(background.get("method") or "polynomial")
        panel.background_params = background
        panel.peaks_config = preprocess.get("peaks", {}) or {}
        panel.smoothing_config = preprocess.get("smoothing", {}) or {}

    def _export_report(self) -> None:
        """Выгружает отчёт по образцу: JSON и сводный CSV."""
        item_id = self._current_item_id()
        if item_id is None:
            messagebox.showinfo("Нет образца",
                                "Сначала обработайте файл — отчёт выгружается по образцу.")
            return
        detail = self.session.sample_detail(item_id)
        result_dir = (detail or {}).get("result_dir")
        if not result_dir:
            messagebox.showinfo("Нет результатов",
                                "У образца ещё нет результатов — обработайте файл.")
            return
        folder = filedialog.askdirectory(title="Куда сохранить отчёт по образцу")
        if not folder:
            return
        try:
            cfg = self.session.build_config()
            saved = report.export_sample_report(result_dir, folder, config=cfg)
        except Exception as error:
            messagebox.showerror("Отчёт не сохранён", str(error))
            return
        self._status_var.set(f"Отчёт сохранён: {Path(saved['json']).name}")

    def _show_metric_hint(self, _event=None) -> None:
        selection = self.metrics_tree.selection()
        if not selection:
            return
        values = self.metrics_tree.item(selection[0], "values")
        note = values[2] if len(values) > 2 else ""
        try:
            index = int(self.metrics_tree.index(selection[0]))
        except (ValueError, tk.TclError):  # pragma: no cover
            index = -1
        if 0 <= index < len(self._metric_notes):
            note = self._metric_notes[index]
        if note:
            messagebox.showinfo("Пояснение", note)

    def _show_plots(self, plots: list[dict]) -> None:
        self._photos.clear()
        canvas = self.plots_canvas
        canvas.delete("all")
        if not plots:
            canvas.create_text(10, 10, anchor="nw",
                               text="Графики появятся после уточнения.", fill="#555555")
            return
        for index, plot in enumerate(plots[:4]):
            path = Path(plot.get("path", ""))
            if not path.exists():
                continue
            try:
                image = tk.PhotoImage(file=str(path))
            except Exception:  # pragma: no cover - формат может быть не PNG
                continue
            width = image.width()
            height = image.height()
            if width > 900:
                image = image.subsample(max(1, width // 900))
                width, height = image.width(), image.height()
            self._photos.append(image)
            x = 10 + (index % 2) * (width + 20)
            y = 10 + (index // 2) * (height + 30)
            canvas.create_text(x, y, anchor="nw", text=plot.get("title", ""), fill="#333333")
            canvas.create_image(x, y + 18, anchor="nw", image=image)

    # -- конфигурации -------------------------------------------------------

    def _theory_model_saved(self, path: Path) -> None:
        """Модель фазы сохранена — подставляем её в настройки уточнения."""
        self.phase_model_path.set(str(path))
        self._status_var.set(f"Модель фазы сохранена: {path.name}")

    def _save_config(self) -> None:
        name = self._config_name.get().strip()
        if not name:
            messagebox.showwarning("Нужно имя", "Введите имя конфигурации.")
            return
        self._push_params()
        try:
            self.session.save_config(name)
        except Exception as error:
            messagebox.showerror("Не сохранено", str(error))
            return
        self._status_var.set(f"Конфигурация «{name}» сохранена")

    def _load_config(self) -> None:
        configs = self.session.list_configs()
        if not configs:
            messagebox.showinfo("Нет конфигураций", "Сохранённых конфигураций пока нет.")
            return
        names = [c.get("name", "") for c in configs]
        choice = self._ask_choice("Загрузить конфигурацию", names)
        if not choice:
            return
        self.session.load_config(choice)
        self._load_params()
        advanced = self.session.params.get("advanced") or {}
        import json

        self._advanced_text.delete("1.0", "end")
        self._advanced_text.insert("1.0", json.dumps(advanced, ensure_ascii=False, indent=2))
        self._status_var.set(f"Конфигурация «{choice}» загружена")

    def _ask_choice(self, title: str, names: list[str]) -> str:
        dialog = tk.Toplevel(self.root)
        dialog.title(title)
        dialog.transient(self.root)
        listbox = tk.Listbox(dialog, height=min(12, len(names)), width=42)
        for name in names:
            listbox.insert("end", name)
        listbox.pack(fill="both", expand=True, padx=8, pady=8)
        chosen = {"value": ""}

        def accept() -> None:
            selection = listbox.curselection()
            chosen["value"] = names[selection[0]] if selection else ""
            dialog.destroy()

        buttons = ttk.Frame(dialog)
        buttons.pack(fill="x", padx=8, pady=(0, 8))
        ttk.Button(buttons, text="Загрузить", command=accept).pack(side="right")
        ttk.Button(buttons, text="Отмена", command=dialog.destroy).pack(side="right", padx=6)
        listbox.bind("<Double-1>", lambda _e: accept())
        dialog.grab_set()
        self.root.wait_window(dialog)
        return chosen["value"]

    # -- файлы --------------------------------------------------------------

    def _pick_database(self) -> None:
        path = filedialog.askopenfilename(
            title="База эталонов",
            filetypes=[("Таблица эталонов", "*.csv"), ("Все файлы", "*.*")])
        if path:
            self.database_path.set(path)

    def _pick_phase_model(self) -> None:
        path = filedialog.askopenfilename(
            title="Модель фаз",
            filetypes=[("JSON", "*.json"), ("Все файлы", "*.*")])
        if path:
            self.phase_model_path.set(path)

    # -- папки --------------------------------------------------------------

    def _open_result_folder(self) -> None:
        selection = self.queue_tree.selection()
        if not selection:
            self._open_work_dir()
            return
        try:
            self.session.open_result_folder(selection[0])
        except Exception as error:
            messagebox.showerror("Не удалось открыть", str(error))

    def _open_work_dir(self) -> None:
        self._reveal(Path(self.session.work_dir))

    @staticmethod
    def _reveal(path: Path) -> None:
        try:
            if sys.platform.startswith("win"):
                os.startfile(str(path))  # noqa: S606
            elif sys.platform == "darwin":
                subprocess.Popen(["open", str(path)])  # noqa: S607,S603
            else:
                subprocess.Popen(["xdg-open", str(path)])  # noqa: S607,S603
        except Exception:  # pragma: no cover - зависит от системы
            messagebox.showinfo("Каталог", str(path))

    def _about(self) -> None:
        from .. import __version__

        messagebox.showinfo(
            "О программе",
            f"xrdtoolkit {__version__}\n\n"
            "Нативное окно для пакетной обработки порошковых дифрактограмм.\n"
            "Расчёты выполняет то же ядро, что и три программы командной строки, "
            "поэтому результаты совпадают.")

    # -- завершение ---------------------------------------------------------

    def _on_close(self) -> None:
        if self._poll_id is not None:
            try:
                self.root.after_cancel(self._poll_id)
            except Exception:  # pragma: no cover
                pass
            self._poll_id = None
        try:
            self.session.shutdown()
        except Exception:  # pragma: no cover
            pass
        self.root.destroy()

    def run(self) -> None:
        self.root.mainloop()


# Расширения файлов, которые окно принимает при добавлении каталога.
# Список совпадает с набором, который умеет читать конвейер
# (xrdtoolkit/io_profiles.py): данные XRD, разметка XRDML и .mdi.
SUPPORTED = {".xy", ".dat", ".txt", ".csv", ".xrdml", ".mdi"}
