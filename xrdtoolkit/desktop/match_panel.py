"""Рабочая область сопоставления в стиле Match!.

Слева — список найденных фаз с цветными метками (цвет совпадает с цветом
полосы на графике), в центре — слоёный вид, справа — кандидаты из базы
эталонов и свойства выбранной фазы.

Над видом — панель инструментов редакторов:

* «Определить фон» — фон считается автоматически и показывается поверх
  измерения;
* «Править опорные точки» — режим правки опор фона (мышь по графику);
* «Вычесть фон» — фон вычитается из исходного сигнала, профиль
  обновляется, пики пересчитываются;
* «Редактировать пики» — режим правки пиков (2θ, высота, площадь, FWHM).

Ручные правки (опорные точки, настройки сплайна, пики) сохраняются в файле
проекта образца (project.json в каталоге результата) и восстанавливаются при
повторном открытии.
"""

from __future__ import annotations

import json
import tkinter as tk
from datetime import datetime, timezone
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import numpy as np

from ..background import compute_background
from ..signal import detect_peaks, peak_area_from_profile, smooth_signal
from ..utils import read_csv_rows
from .editors import BackgroundEditor, PeakEditor
from .match_data import (
    MatchData,
    MatchPhase,
    load_match_data,
    to_float,
)
from .match_view import MatchView

SWATCH_SIZE = 12

#: Подписи решений по кандидатам (контракт §6).
DECISION_LABELS = {
    "recommended": "рекомендована",
    "active": "активна",
    "rejected": "отклонена",
    "ambiguous": "неоднозначно",
}

#: Сколько точек профиля попадает в кривую фона (прореживание).
CURVE_POINTS = 600

#: Имя файла проекта образца (в каталоге результата).
PROJECT_FILE = "project.json"


def _merge_peaks(manual: list[dict], detected: list[dict]) -> list[dict]:
    """Объединяет ручные и найденные пики.

    Ручной пик имеет приоритет: близкий найденный пик (в пределах половины
    ширины ручного) в список не попадает.
    """
    out = [dict(peak) for peak in manual]
    for peak in detected:
        if any(abs(peak["two_theta_deg"] - item["two_theta_deg"])
               < max(0.05, 0.5 * float(item.get("fwhm_deg") or 0.0))
               for item in out):
            continue
        out.append(dict(peak))
    out.sort(key=lambda item: item["two_theta_deg"])
    for index, peak in enumerate(out):
        peak["index"] = index
    return out


class MatchPanel(ttk.Frame):
    """Сопоставление: список фаз, слоёный вид, кандидаты, свойства."""

    def __init__(self, master, **kwargs) -> None:
        super().__init__(master, **kwargs)
        self._data: MatchData | None = None
        self.cursor_text = "2θ: —   d: —   I: —"
        self.grid_var = tk.BooleanVar(value=True)
        self.labels_var = tk.BooleanVar(value=True)
        self.calc_var = tk.BooleanVar(value=True)
        self.hint_var = tk.StringVar(value="")
        #: Вызывается при изменении отсчёта перекрестия (строка состояния окна).
        self.on_cursor_text = None
        #: Оценка кандидатов по пробной подгонке: список phase_id (None — все).
        self.on_evaluate = None
        #: Добавление кандидата в активные фазы: phase_id, решение.
        self.on_add_phase = None
        #: Решения по кандидатам: phase_id → решение (контракт §6).
        self._decisions: dict[str, dict] = {}
        #: Какой движок выполнил оценку (для показа пользователю).
        self._engine_note = ""
        self._swatches: dict[str, tk.PhotoImage] = {}
        self._swatch_gray = tk.PhotoImage(width=SWATCH_SIZE, height=SWATCH_SIZE)
        self._swatch_gray.put("#d0d0d0", to=(0, 0, SWATCH_SIZE, SWATCH_SIZE))
        self._photos: list[tk.PhotoImage] = [self._swatch_gray]

        # --- редакторы и слои профиля --------------------------------------
        #: Редактор фона (опорные точки и сплайн).
        self.background_editor: BackgroundEditor
        #: Редактор пиков (2θ, высота, площадь, FWHM).
        self.peak_editor: PeakEditor
        #: Метод автоматического расчёта фона.
        self.background_method = "polynomial"
        #: Параметры автоматического расчёта фона (из конфигурации).
        self.background_params: dict = {}
        #: Параметры поиска пиков (из конфигурации).
        self.peaks_config: dict = {}
        #: Параметры сглаживания сигнала детекции (из конфигурации).
        self.smoothing_config: dict = {}
        self._anchor_mode_var = tk.BooleanVar(value=False)
        self._peak_mode_var = tk.BooleanVar(value=False)
        self._status_var = tk.StringVar(value="")
        self._layers: dict[str, list[float]] = {"raw": [], "background": [],
                                                "corrected": []}
        self._display = "corrected"
        self._result_dir: Path | None = None
        self._refinement_stale = False
        self._show_background = False
        self._loading = False

        self._build_body()

        self.background_editor = BackgroundEditor(self.view,
                                                 on_change=self._on_background_changed)
        self.peak_editor = PeakEditor(self.view, on_change=self._on_peaks_changed)
        self.view.set_overlay_callback(self._redraw_overlays)

        self._update_cursor(None)

    # -- построение ---------------------------------------------------------

    def _build_body(self) -> None:
        self._build_tools()

        paned = ttk.PanedWindow(self, orient="horizontal")
        paned.pack(fill="both", expand=True)

        # --- список фаз ---
        phases_frame = ttk.Frame(paned, padding=(4, 4))
        paned.add(phases_frame, weight=0)
        ttk.Label(phases_frame, text="Фазы").pack(anchor="w")
        self.phases_tree = ttk.Treeview(phases_frame, columns=("w", "score", "status"),
                                        show="tree headings", style="Match.Treeview",
                                        height=12, selectmode="browse")
        self.phases_tree.heading("#0", text="Фаза")
        self.phases_tree.heading("w", text="Доля")
        self.phases_tree.heading("score", text="score")
        self.phases_tree.heading("status", text="Статус")
        self.phases_tree.column("#0", width=100, minwidth=84, stretch=False)
        self.phases_tree.column("w", width=48, minwidth=42, stretch=False, anchor="e")
        self.phases_tree.column("score", width=48, minwidth=42, stretch=False, anchor="e")
        self.phases_tree.column("status", width=58, minwidth=50, stretch=False)
        self.phases_tree.pack(fill="both", expand=True)
        self.phases_tree.bind("<Double-1>", lambda _e: self._toggle_phase())
        self.phases_tree.bind("<<TreeviewSelect>>", lambda _e: self._show_phase_info())

        buttons = ttk.Frame(phases_frame)
        buttons.pack(fill="x", pady=(4, 0))
        ttk.Button(buttons, text="Скрыть/показать",
                   command=self._toggle_phase).pack(side="left")
        ttk.Button(buttons, text="Показать все",
                   command=self._show_all_phases).pack(side="left", padx=4)

        # --- график ---
        graph_frame = ttk.Frame(paned)
        paned.add(graph_frame, weight=1)
        self.view = MatchView(graph_frame)
        self.view.pack(fill="both", expand=True)
        self.view.on_cursor = self._update_cursor

        # --- кандидаты ---
        side = ttk.Frame(paned, padding=(4, 4))
        paned.add(side, weight=0)
        ttk.Label(side, text="Кандидаты базы").pack(anchor="w")
        self.candidates_tree = ttk.Treeview(side, columns=("score", "state"),
                                            show="tree headings", style="Match.Treeview",
                                            height=9, selectmode="browse")
        self.candidates_tree.heading("#0", text="Кандидат")
        self.candidates_tree.heading("score", text="score")
        self.candidates_tree.heading("state", text="Статус")
        self.candidates_tree.column("#0", width=104, minwidth=86, stretch=False)
        self.candidates_tree.column("score", width=48, minwidth=42, stretch=False,
                                    anchor="e")
        self.candidates_tree.column("state", width=76, minwidth=64, stretch=False)
        self.candidates_tree.pack(fill="both", expand=True)
        self.candidates_tree.bind("<<TreeviewSelect>>",
                                  lambda _e: self._show_candidate_info())

        candidate_buttons = ttk.Frame(side)
        candidate_buttons.pack(fill="x", pady=(4, 0))
        ttk.Button(candidate_buttons, text="Оценить",
                   command=self.evaluate_selected).pack(side="left")
        ttk.Button(candidate_buttons, text="Оценить все",
                   command=self.evaluate_all).pack(side="left", padx=3)
        ttk.Button(candidate_buttons, text="Добавить как активную фазу",
                   command=self.add_selected_as_phase).pack(side="left")
        self.candidate_engine = tk.StringVar(value="")
        ttk.Label(side, textvariable=self.candidate_engine,
                  style="Hint.TLabel", wraplength=250).pack(anchor="w", pady=(3, 0))

        ttk.Label(side, text="Свойства").pack(anchor="w", pady=(6, 0))
        self.info_text = tk.Text(side, width=28, height=12, wrap="word",
                                 relief="solid", borderwidth=1)
        self.info_text.pack(fill="both", expand=True)
        self.info_text.configure(state="disabled")

    def _build_tools(self) -> None:
        """Панель инструментов: фон и пики."""
        bar = ttk.Frame(self, padding=(0, 2))
        bar.pack(fill="x")
        ttk.Label(bar, text="Фон:").pack(side="left")
        self.btn_background = ttk.Button(bar, text="Определить фон", width=13,
                                        command=self.detect_background)
        self.btn_background.pack(side="left", padx=2)
        self.btn_anchors = ttk.Checkbutton(bar, text="Править опорные точки",
                                            style="Toolbutton", width=19,
                                            variable=self._anchor_mode_var,
                                            command=self.toggle_anchor_mode)
        self.btn_anchors.pack(side="left", padx=2)
        self.btn_subtract = ttk.Button(bar, text="Вычесть фон", width=11,
                                       command=self.subtract_background)
        self.btn_subtract.pack(side="left", padx=2)
        ttk.Label(bar, text="Сплайн:").pack(side="left", padx=(8, 0))
        self._spline_kind_var = tk.StringVar(value="linear")
        self.cmb_spline_kind = ttk.Combobox(bar, textvariable=self._spline_kind_var,
                                          values=("linear", "pchip", "cubic"),
                                          state="readonly", width=6)
        self.cmb_spline_kind.pack(side="left", padx=2)
        self.cmb_spline_kind.bind("<<ComboboxSelected>>", self._on_spline_changed)
        ttk.Label(bar, text="Границы:").pack(side="left", padx=(6, 0))
        self._spline_boundary_var = tk.StringVar(value="clamp")
        self.cmb_spline_boundary = ttk.Combobox(
            bar, textvariable=self._spline_boundary_var,
            values=("clamp", "extrapolate"), state="readonly", width=11)
        self.cmb_spline_boundary.pack(side="left", padx=2)
        self.cmb_spline_boundary.bind("<<ComboboxSelected>>", self._on_spline_changed)
        ttk.Separator(bar, orient="vertical").pack(side="left", fill="y", padx=6)
        ttk.Label(bar, text="Пики:").pack(side="left")
        self.btn_peaks = ttk.Checkbutton(bar, text="Редактировать пики",
                                         style="Toolbutton", width=17,
                                         variable=self._peak_mode_var,
                                         command=self.toggle_peak_mode)
        self.btn_peaks.pack(side="left", padx=2)
        ttk.Button(bar, text="Отменить", width=8,
                   command=self.undo_edit).pack(side="left", padx=(6, 0))
        ttk.Button(bar, text="Повторить", width=8,
                   command=self.redo_edit).pack(side="left", padx=2)
        ttk.Label(bar, textvariable=self._status_var).pack(side="left", padx=(8, 0))

    # -- данные -------------------------------------------------------------

    def load_result(self, result_dir: str | Path) -> MatchData:
        """Загружает каталог результатов образца и обновляет вид."""
        data = load_match_data(result_dir)
        self._result_dir = Path(result_dir) if result_dir else None
        self.set_data(data)
        return data

    def set_data(self, data: MatchData | None) -> None:
        self._data = data
        self._load_decisions()
        self.view.set_data(data)
        self._reset_layers(data)
        self._fill_phases()
        self._fill_candidates()
        self._show_phase_info()
        self._loading = True
        try:
            saved = self._read_project()
            self._init_editors(saved)
        finally:
            self._loading = False
        self.view.refresh()
        if data is None:
            self.hint_var.set("")
        else:
            self.hint_var.set(self._summary_text(data))
        self._update_status()

    def clear(self) -> None:
        """Очищает вид (новый образец ещё не обработан)."""
        self._result_dir = None
        self.set_data(None)

    @property
    def data(self) -> MatchData | None:
        return self._data

    @staticmethod
    def _summary_text(data: MatchData) -> str:
        if not data.x:
            return "Профиль не найден"
        parts = [f"2θ {data.x_min:.1f}–{data.x_max:.1f}°",
                 f"λ = {data.wavelength:.4f} Å",
                 f"фаз: {len(data.phases)}"]
        if data.has_refinement:
            parts.append("уточнение")
        return "  ·  ".join(parts)

    def _swatch(self, color: str) -> tk.PhotoImage:
        """Квадратная цветная метка фазы (кэшируется)."""
        image = self._swatches.get(color)
        if image is None:
            image = tk.PhotoImage(width=SWATCH_SIZE, height=SWATCH_SIZE)
            image.put(color, to=(0, 0, SWATCH_SIZE, SWATCH_SIZE))
            self._swatches[color] = image
            self._photos.append(image)
        return image

    def _fill_phases(self) -> None:
        self.phases_tree.delete(*self.phases_tree.get_children())
        if self._data is None:
            return
        for phase in self._data.phases:
            weight = "—" if phase.weight is None else f"{phase.weight:.2f}"
            score = "—" if phase.score is None else f"{phase.score:.1f}"
            status = phase.quant_status or ("—" if phase.weight is None else "ok")
            image = self._swatch(phase.color) if phase.visible else self._swatch_gray
            label = phase.phase_id if phase.visible else f"{phase.phase_id} (скрыта)"
            self.phases_tree.insert(
                "", "end", iid=phase.phase_id, image=image, text=label,
                values=(weight, score, status),
            )

    def _load_decisions(self) -> None:
        """Читает сохранённые решения по кандидатам (candidates_ranked.json)."""
        self._decisions = {}
        self._engine_note = ""
        if self._result_dir is None:
            return
        path = Path(self._result_dir) / "candidates_ranked.json"
        if not path.exists():
            return
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):  # pragma: no cover - битый JSON
            return
        for item in payload.get("candidates") or []:
            phase_id = str(item.get("phase_id") or "")
            if phase_id:
                self._decisions[phase_id] = item
        engine = payload.get("engine") or ""
        note = payload.get("engine_note") or ""
        self._engine_note = f"{engine}: {note}" if engine and note else (engine or note)
        self.candidate_engine.set(self._engine_note)

    def _fill_candidates(self) -> None:
        self.candidates_tree.delete(*self.candidates_tree.get_children())
        if self._data is None:
            return
        for index, candidate in enumerate(self._data.candidates):
            score = "—" if candidate.score is None else f"{candidate.score:.1f}"
            state = "принята" if candidate.accepted else "отклонена"
            decision = self._decisions.get(candidate.phase_id)
            if decision:
                state = DECISION_LABELS.get(str(decision.get("decision")),
                                           str(decision.get("decision")))
            self.candidates_tree.insert(
                "", "end", iid=f"c{index}", text=candidate.phase_id,
                values=(score, state),
            )

    # -- оценка кандидатов по пробной подгонке ----------------------------

    def set_evaluation(self, payload: dict) -> None:
        """Применяет результат оценки кандидатов (решения и движок)."""
        self._decisions = {}
        for item in payload.get("candidates") or []:
            phase_id = str(item.get("phase_id") or "")
            if phase_id:
                self._decisions[phase_id] = item
        note = payload.get("engine_note") or ""
        engine = payload.get("engine") or ""
        self._engine_note = f"{engine}: {note}" if engine and note else (engine or note)
        self.candidate_engine.set(self._engine_note or "оценка не выполнялась")
        self._fill_candidates()
        self._show_candidate_info()

    def selected_candidate(self):
        """Выбранный кандидат (или None)."""
        selection = self.candidates_tree.selection()
        if not selection or self._data is None:
            return None
        index = int(selection[0][1:])
        if index >= len(self._data.candidates):
            return None
        return self._data.candidates[index]

    def evaluate_selected(self) -> None:
        """Оценивает выбранного кандидата по пробной подгонке."""
        candidate = self.selected_candidate()
        if candidate is None:
            self.hint_var.set("Сначала выберите кандидата в списке")
            return
        if self.on_evaluate is not None:
            self.on_evaluate([candidate.phase_id])

    def evaluate_all(self) -> None:
        """Оценивает всех кандидатов по пробной подгонке."""
        if self._data is None or not self._data.candidates:
            self.hint_var.set("Нет кандидатов для оценки")
            return
        if self.on_evaluate is not None:
            self.on_evaluate(None)

    def add_selected_as_phase(self) -> None:
        """Добавляет выбранного кандидата в активные фазы образца."""
        candidate = self.selected_candidate()
        if candidate is None:
            self.hint_var.set("Сначала выберите кандидата в списке")
            return
        decision = self._decisions.get(candidate.phase_id)
        if self.on_add_phase is not None:
            self.on_add_phase(candidate.phase_id, decision)

    # -- слои профиля -------------------------------------------------------

    @property
    def layers(self) -> dict[str, list[float]]:
        """Слои профиля: исходный сигнал, фон, скорректированный профиль."""
        return {name: list(values) for name, values in self._layers.items()}

    def raw_profile(self) -> list[float]:
        """Исходный сигнал (до вычитания фона)."""
        return list(self._layers["raw"])

    def background_profile(self) -> list[float]:
        """Фон, посчитанный для текущего профиля."""
        return list(self._layers["background"])

    def corrected_profile(self) -> list[float]:
        """Профиль после вычитания фона."""
        return list(self._layers["corrected"])

    def _reset_layers(self, data: MatchData | None) -> None:
        """Готовит слои профиля под новый образец."""
        self._refinement_stale = False
        self._show_background = False
        if data is None:
            self._layers = {"raw": [], "background": [], "corrected": []}
            self._display = "corrected"
            return
        raw = list(data.raw) if data.raw else list(data.y)
        self._layers = {"raw": raw, "background": [], "corrected": list(data.y)}
        self._display = "corrected"

    def _set_display(self, name: str) -> None:
        """Показывает слой профиля: исходный сигнал или скорректированный."""
        if self._data is None:
            return
        values = self._layers.get(name) or []
        if not values:
            return
        self._display = name
        self._data.y = list(values)
        self.view.refresh()

    # -- фон ----------------------------------------------------------------

    def detect_background(self) -> None:
        """Считает фон автоматически и показывает его поверх измерения."""
        raw = self._layers.get("raw") or []
        if self._data is None or not raw:
            self.hint_var.set("Нет профиля — фон определить нельзя")
            return
        background, _warnings = compute_background(
            np.asarray(self._data.x, dtype=float),
            np.asarray(raw, dtype=float),
            self.background_method, self.background_params,
        )
        self._layers["background"] = [float(value) for value in background]
        self._show_background = True
        self._set_display("raw")
        self.view.refresh()
        self.hint_var.set(f"Фон определён (метод {self.background_method}) — "
                          "показан исходный сигнал")

    def subtract_background(self) -> None:
        """Вычитает фон из исходного сигнала и пересчитывает пики."""
        raw = self._layers.get("raw") or []
        if self._data is None or not raw:
            self.hint_var.set("Нет профиля — фон вычесть нельзя")
            return
        background = self._effective_background()
        corrected = [float(value) - float(bg)
                     for value, bg in zip(raw, background)]
        self._layers["background"] = list(background)
        self._layers["corrected"] = corrected
        self._show_background = False
        self._set_display("corrected")
        self._recompute_peaks()
        self._mark_refinement_stale()
        self.view.refresh()
        self.hint_var.set("Фон вычтен — профиль обновлён, пики пересчитаны")

    def _effective_background(self) -> list[float]:
        """Фон для вычитания: ручной сплайн по опорам, иначе автоматический."""
        raw = self._layers.get("raw") or []
        manual = self.background_editor.compute()
        # сплайн по опорам становится фоном, когда опор не меньше двух
        if len(self.background_editor.anchors()) >= 2 and len(manual) == len(raw):
            return manual
        current = self._layers.get("background") or []
        if current and len(current) == len(raw):
            return list(current)
        background, _warnings = compute_background(
            np.asarray(self._data.x, dtype=float),
            np.asarray(raw, dtype=float),
            self.background_method, self.background_params,
        )
        self._layers["background"] = [float(value) for value in background]
        return list(self._layers["background"])

    def _on_background_changed(self) -> None:
        """Опорные точки или сплайн изменились: обновляем слой фона."""
        raw = self._layers.get("raw") or []
        manual = self.background_editor.compute()
        if len(self.background_editor.anchors()) >= 2 and len(manual) == len(raw):
            self._layers["background"] = manual
        self._draw_background_curve()
        if not self._loading:
            self._mark_refinement_stale()
            self.save_project()

    # -- пики ----------------------------------------------------------------

    def _on_peaks_changed(self) -> None:
        """Пики изменились: сохраняем правки в файле проекта."""
        if not self._loading:
            self.save_project()

    def _detection_profile(self) -> list[float]:
        """Сигнал детекции: скорректированный профиль после сглаживания."""
        corrected = self._layers.get("corrected") or []
        if not corrected or self._data is None:
            return list(corrected)
        detection, _warnings = smooth_signal(
            np.asarray(self._data.x, dtype=float),
            np.asarray(corrected, dtype=float), self.smoothing_config,
        )
        return [float(value) for value in detection]

    def _recompute_peaks(self) -> None:
        """Пересчитывает пики по текущему профилю, сохраняя ручные правки."""
        data = self._data
        if data is None or not data.x:
            return
        detection = self._detection_profile()
        detected = self._detect_peaks(detection)
        manual = [peak for peak in self.peak_editor.peaks()
                  if peak.get("source") == "manual"]
        self.peak_editor.set_profile(data.x, detection,
                                     _merge_peaks(manual, detected))

    def _detect_peaks(self, detection: list[float]) -> list[dict]:
        """Ищет пики в сигнале детекции (автоматические пики)."""
        data = self._data
        if data is None or not data.x or not detection:
            return []
        x = np.asarray(data.x, dtype=float)
        raw = np.asarray(self._layers.get("raw") or [0.0] * x.size, dtype=float)
        background = np.asarray(self._layers.get("background") or [0.0] * x.size,
                                dtype=float)
        detection_array = np.asarray(detection, dtype=float)
        rows = detect_peaks(x, detection_array, raw, background,
                            self.peaks_config, wavelength_A=data.wavelength)
        out: list[dict] = []
        for row in rows:
            two_theta = float(row.get("two_theta_deg") or 0.0)
            fwhm = float(row.get("fwhm_deg") or 0.0)
            area = 0.0
            if fwhm > 0:
                area = float(peak_area_from_profile(x, detection_array,
                                                    two_theta, fwhm) or 0.0)
            out.append({
                "index": len(out),
                "two_theta_deg": two_theta,
                "intensity": float(row.get("intensity") or 0.0),
                "area": area,
                "fwhm_deg": fwhm,
                "d_A": row.get("d_A"),
                "snr": row.get("snr_after"),
                "source": "detected",
                "fwhm_source": "detected",
            })
        return out

    def _read_peaks_csv(self) -> list[dict]:
        """Пики из файла конвейера (pre/peaks.csv)."""
        if self._result_dir is None:
            return []
        path = Path(self._result_dir) / "pre" / "peaks.csv"
        if not path.exists():
            return []
        out: list[dict] = []
        for row in read_csv_rows(path):
            two_theta = to_float(row.get("two_theta_deg"))
            if two_theta is None:
                continue
            out.append({
                "index": len(out),
                "two_theta_deg": two_theta,
                "intensity": to_float(row.get("intensity"), 0.0) or 0.0,
                "area": 0.0,
                "fwhm_deg": to_float(row.get("fwhm_deg"), 0.0) or 0.0,
                "d_A": to_float(row.get("d_A")),
                "snr": to_float(row.get("snr_after")),
                "source": "detected",
                "fwhm_source": "detected",
            })
        return out

    # -- режимы правки ------------------------------------------------------

    def toggle_anchor_mode(self) -> bool:
        """Включает/выключает режим правки опорных точек фона."""
        state = not self._anchor_mode_var.get()
        self._anchor_mode_var.set(state)
        if state:
            self._peak_mode_var.set(False)
            self.peak_editor.unbind()
            self.background_editor.bind()
            self._set_display("raw")
        else:
            self.background_editor.unbind()
            self._set_display("corrected")
        self._update_status()
        self.view.refresh()
        return state

    def toggle_peak_mode(self) -> bool:
        """Включает/выключает режим правки пиков."""
        state = not self._peak_mode_var.get()
        self._peak_mode_var.set(state)
        if state:
            self._anchor_mode_var.set(False)
            self.background_editor.unbind()
            self.peak_editor.bind()
            self._set_display("corrected")
        else:
            self.peak_editor.unbind()
        self._update_status()
        self.view.refresh()
        return state

    def _sync_spline_widgets(self) -> None:
        """Приводит списки сплайна к настройкам редактора."""
        kind, boundary = self.background_editor.spline()
        if self._spline_kind_var.get() != kind:
            self._spline_kind_var.set(kind)
        if self._spline_boundary_var.get() != boundary:
            self._spline_boundary_var.set(boundary)

    def _on_spline_changed(self, _event=None) -> None:
        """Способ интерполяции фона или поведение на границах изменились."""
        kind = self._spline_kind_var.get()
        boundary = self._spline_boundary_var.get()
        current_kind, current_boundary = self.background_editor.spline()
        if (kind, boundary) == (current_kind, current_boundary):
            return
        self.background_editor.set_spline(kind, boundary)
        self.hint_var.set(f"Сплайн фона: {kind}, границы: {boundary}")

    def undo_edit(self) -> None:
        """Отменяет последнее действие активного редактора."""
        editor = self._active_editor()
        if editor is not None:
            editor.undo()

    def redo_edit(self) -> None:
        """Повторяет отменённое действие активного редактора."""
        editor = self._active_editor()
        if editor is not None:
            editor.redo()

    def _active_editor(self):
        """Редактор, который сейчас в режиме правки (или None)."""
        if self._anchor_mode_var.get():
            return self.background_editor
        if self._peak_mode_var.get():
            return self.peak_editor
        return None

    def mark_refinement_stale(self) -> None:
        """Помечает прежнее уточнение как устаревшее (публичный доступ)."""
        self._mark_refinement_stale()

    def _mark_refinement_stale(self) -> None:
        """Помечает прежнее уточнение как устаревшее."""
        data = self._data
        if data is None or not data.has_refinement:
            return
        self._refinement_stale = True
        self._update_status()

    def _update_status(self) -> None:
        """Текст состояния панели: режимы правки и предупреждения."""
        parts: list[str] = []
        if self._anchor_mode_var.get():
            parts.append("правка опор: щелчок — опорная точка, "
                         "перетаскивание — перемещение, "
                         "правая кнопка или Delete — удаление")
        if self._peak_mode_var.get():
            parts.append("правка пиков: щелчок — пик, метки ширины — FWHM, "
                         "правая кнопка или Delete — удаление")
        if self._refinement_stale:
            parts.append("уточнение устарело — пересчитайте")
        self._status_var.set("   |   ".join(parts))

    # -- слой поверх рисунка -------------------------------------------------

    def _redraw_overlays(self) -> None:
        """Слой «поверх»: маркеры редакторов и кривая фона."""
        self.background_editor.redraw_overlay()
        self.peak_editor.redraw_overlay()
        self._draw_background_curve()

    def _draw_background_curve(self) -> None:
        """Рисует автоматический фон поверх измерения."""
        view = self.view
        try:
            view.delete("bg_curve")
        except Exception:  # pragma: no cover
            return
        data = self._data
        background = self._layers.get("background") or []
        if not self._show_background:
            return
        if len(self.background_editor.anchors()) >= 2:
            # фон задан опорными точками — его рисует сам редактор
            return
        if data is None or not data.x or len(background) != len(data.x):
            return
        step = max(1, len(data.x) // CURVE_POINTS)
        coords: list[float] = []
        for index in range(0, len(data.x), step):
            coords.extend((view.data_to_canvas_x(data.x[index]),
                           view.data_to_canvas_y(background[index])))
        if len(coords) < 4:
            return
        view.overlay_item("line", *coords, fill="#2ca02c", width=1, dash=(4, 2),
                          tags="bg_curve")

    # -- файл проекта -------------------------------------------------------

    def project_path(self) -> Path | None:
        """Путь файла проекта образца (в каталоге результата)."""
        if self._result_dir is None:
            return None
        return Path(self._result_dir) / PROJECT_FILE

    def save_project(self) -> Path | None:
        """Сохраняет ручные правки в файл проекта образца.

        Файл создаётся при первом сохранении; в нём хранятся опорные точки
        фона, настройки сплайна и ручные пики (см. docs/CONTRACTS_RU.md).
        """
        path = self.project_path()
        if path is None or self._loading:
            return None
        anchors = self.background_editor.anchors()
        kind, boundary = self.background_editor.spline()
        created = datetime.now(timezone.utc).isoformat()
        if path.exists():
            try:
                previous = json.loads(path.read_text(encoding="utf-8"))
                created = str(previous.get("created_utc") or created)
            except (OSError, ValueError):  # pragma: no cover - битый JSON
                pass
        payload = {
            "schema": "xrdtoolkit/2",
            "kind": "project",
            "sample_id": self._data.sample_id if self._data else "",
            "created_utc": created,
            "updated_utc": datetime.now(timezone.utc).isoformat(),
            "background": {
                "method": "manual" if anchors else "",
                "source": "manual" if anchors else "calculated",
                "anchors": anchors,
                "spline": {"kind": kind, "boundary": boundary},
                "applied": bool(self._layers.get("background")),
            },
            "peaks": [peak for peak in self.peak_editor.peaks()
                      if peak.get("source") == "manual"],
        }
        try:
            path.write_text(json.dumps(payload, ensure_ascii=False, indent=2),
                            encoding="utf-8")
        except OSError:  # pragma: no cover - каталог недоступен
            return None
        return path

    def _read_project(self) -> dict | None:
        """Читает файл проекта образца (ручные правки)."""
        path = self.project_path()
        if path is None or not path.exists():
            return None
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):  # pragma: no cover - битый JSON
            return None
        background = payload.get("background") or {}
        spline = background.get("spline") or {}
        return {
            "anchors": background.get("anchors") or [],
            "spline": (str(spline.get("kind") or "linear"),
                       str(spline.get("boundary") or "clamp")),
            "peaks": payload.get("peaks") or [],
            "background_applied": bool(background.get("applied")),
        }

    def _init_editors(self, saved: dict | None) -> None:
        """Восстанавливает редакторы: опоры, сплайн и пики."""
        data = self._data
        anchors = saved["anchors"] if saved else []
        kind, boundary = saved["spline"] if saved else ("linear", "clamp")
        self.background_editor.set_profile(data.x if data else [],
                                           self._layers.get("raw") or [])
        self.background_editor.set_spline(kind, boundary)
        self.background_editor.set_anchors(anchors)
        self._sync_spline_widgets()

        detection = self._detection_profile()
        detected = self._read_peaks_csv() or self._detect_peaks(detection)
        manual = list(saved["peaks"]) if saved else []
        if data is not None and data.x:
            self.peak_editor.set_profile(data.x, detection,
                                         _merge_peaks(manual, detected))
        else:
            self.peak_editor.set_profile([], [], [])
        if saved and saved["anchors"] and data is not None and data.has_refinement:
            self._refinement_stale = True

    # -- действия -----------------------------------------------------------

    def _toggle_phase(self) -> None:
        selection = self.phases_tree.selection()
        if not selection or self._data is None:
            return
        phase_id = selection[0]
        phase = self._phase_by_id(phase_id)
        if phase is None:
            return
        phase.visible = not phase.visible
        self.view.set_phase_visible(phase_id, phase.visible)
        self._fill_phases()
        self.phases_tree.selection_set(phase_id)
        self._show_phase_info()

    def _show_all_phases(self) -> None:
        if self._data is None:
            return
        for phase in self._data.phases:
            phase.visible = True
        self.view.set_data(self._data)
        self._fill_phases()
        self._show_phase_info()

    def _phase_by_id(self, phase_id: str) -> MatchPhase | None:
        if self._data is None:
            return None
        for phase in self._data.phases:
            if phase.phase_id == phase_id:
                return phase
        return None

    def _show_phase_info(self) -> None:
        phase = None
        selection = self.phases_tree.selection()
        if selection:
            phase = self._phase_by_id(selection[0])
        if phase is None:
            self._set_info(self._data_notes())
            return
        lines = [
            f"Фаза: {phase.phase_id}",
            f"Название: {phase.name or '—'}",
            f"Доля: {'—' if phase.weight is None else f'{phase.weight:.2f} %'}",
            f"score: {'—' if phase.score is None else f'{phase.score:.2f}'}",
            f"I/Ic: {'—' if phase.rir is None else f'{phase.rir:.1f}'}",
            f"Источник: {phase.source or '—'}",
        ]
        cell = phase.cell or {}
        if cell:
            params = []
            for key in ("a", "b", "c", "alpha", "beta", "gamma"):
                if key in cell:
                    params.append(f"{key} = {cell[key]:.4g}")
            if params:
                lines.append("Ячейка: " + ", ".join(params))
        lines.append(f"Линий в виде: {len(phase.lines)}")
        if phase.quant_status:
            lines.append(f"Количественный статус: {phase.quant_status}")
        if phase.quant_reason:
            lines.append(f"Причина: {phase.quant_reason}")
        if phase.notes:
            lines.append(f"Примечание: {phase.notes}")
        self._set_info("\n".join(lines))

    def _show_candidate_info(self) -> None:
        selection = self.candidates_tree.selection()
        if not selection or self._data is None:
            return
        index = int(selection[0][1:])
        if index >= len(self._data.candidates):
            return
        candidate = self._data.candidates[index]
        lines = [
            f"Кандидат: {candidate.phase_id}",
            f"Название: {candidate.name or '—'}",
            f"score: {'—' if candidate.score is None else f'{candidate.score:.2f}'}",
            f"Совпавших линий: {candidate.n_matched}",
            f"Статус: {'принят' if candidate.accepted else 'отклонён'}",
        ]
        if candidate.rir is not None:
            lines.append(f"I/Ic: {candidate.rir:.1f}")
        if candidate.source:
            lines.append(f"Источник: {candidate.source}")
        cell = candidate.cell or {}
        if cell:
            params = []
            for key in ("a", "b", "c", "alpha", "beta", "gamma"):
                if key in cell:
                    params.append(f"{key} = {cell[key]:.4g}")
            if params:
                lines.append("Ячейка: " + ", ".join(params))
        decision = self._decisions.get(candidate.phase_id)
        if decision:
            trial = decision.get("trial") or {}
            lines.append("")
            lines.append("Оценка по пробной подгонке:")
            lines.append("Решение: " + DECISION_LABELS.get(
                str(decision.get("decision")), str(decision.get("decision"))))
            if trial.get("rwp_before") is not None:
                lines.append(f"Rwp до: {float(trial['rwp_before']) * 100:.2f} %")
            if trial.get("rwp_after") is not None:
                lines.append(f"Rwp после: {float(trial['rwp_after']) * 100:.2f} %")
            if trial.get("delta_rwp_percent_points") is not None:
                lines.append("ΔRwp: " + f"{float(trial['delta_rwp_percent_points']):.2f}"
                             + " п.п.")
            lines.append(f"Совпавших линий: {trial.get('n_matched', 0)}")
            lines.append(f"Уникальных совпадений: {trial.get('n_exclusive', 0)}")
            lines.append(f"Вновь объяснённых пиков: {trial.get('n_newly_explained', 0)}")
            if decision.get("decision_reason"):
                lines.append("Причина: " + str(decision["decision_reason"]))
        self._set_info("\n".join(lines))

    def _data_notes(self) -> str:
        if self._data is None:
            return "Образец не выбран."
        if not self._data.notes:
            return "Выберите фазу в списке, чтобы увидеть её свойства."
        return "\n".join(self._data.notes)

    def _set_info(self, text: str) -> None:
        self.info_text.configure(state="normal")
        self.info_text.delete("1.0", "end")
        self.info_text.insert("1.0", text)
        self.info_text.configure(state="disabled")

    # -- перекрестие --------------------------------------------------------

    def _update_cursor(self, info: dict | None) -> None:
        """Обновляет строку отсчёта под графиком."""
        if not info:
            self._set_cursor_text("2θ: —   d: —   I: —")
            return
        two_theta = info.get("two_theta")
        d = info.get("d")
        intensity = info.get("intensity")
        phase = info.get("phase")
        line = info.get("line")
        parts = [
            f"2θ = {two_theta:.3f}°" if two_theta is not None else "2θ: —",
            f"d = {d:.4f} Å" if d is not None else "d: —",
            f"I = {intensity:.0f} counts" if intensity is not None else "I: —",
        ]
        if line is not None and phase is not None:
            mark = line.hkl_label or "—"
            parts.append(f"{phase.phase_id} {mark} "
                         f"({line.two_theta:.3f}°)")
        self._set_cursor_text("   ".join(parts))

    def _set_cursor_text(self, text: str) -> None:
        """Запоминает отсчёт и сообщает о нём окну."""
        self.cursor_text = text
        if self.on_cursor_text is not None:
            self.on_cursor_text(text)

    # -- экспорт ------------------------------------------------------------

    def _export_png(self) -> None:
        if self._data is None or not self._data.x:
            messagebox.showinfo("Нечего сохранять", "Сначала загрузите образец.")
            return
        path = filedialog.asksaveasfilename(
            title="Сохранить рисунок",
            defaultextension=".png",
            filetypes=[("PNG", "*.png"), ("Все файлы", "*.*")],
        )
        if not path:
            return
        try:
            saved = self.view.export_png(path)
        except Exception as error:  # pragma: no cover - защита интерфейса
            messagebox.showerror("Не сохранено", str(error))
            return
        self.hint_var.set(f"Рисунок сохранён: {Path(saved).name}")

    # -- переключатели ------------------------------------------------------

    def zoom_in(self) -> None:
        self.view.zoom_in()

    def zoom_out(self) -> None:
        self.view.zoom_out()

    def zoom_fit(self) -> None:
        self.view.zoom_fit()

    def toggle_grid(self) -> bool:
        """Включает/выключает сетку; возвращает новое состояние."""
        state = self.view.toggle_grid()
        self.grid_var.set(state)
        return state

    def toggle_labels(self) -> bool:
        state = self.view.toggle_labels()
        self.labels_var.set(state)
        return state

    def toggle_calculated(self) -> bool:
        state = self.view.toggle_calculated()
        self.calc_var.set(state)
        return state

    def export_png_dialog(self) -> None:
        """Диалог сохранения рисунка в PNG."""
        self._export_png()
