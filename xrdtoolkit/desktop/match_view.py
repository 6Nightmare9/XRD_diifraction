"""Слоёный вид дифрактограммы в стиле Match!.

Виджет рисует на ``tk.Canvas``:

* сверху — измеренный профиль (после вычитания фона), при наличии —
  накладка расчётного сигнала уточнения;
* ниже — отдельная полоса на каждую фазу: её расчётные линии («палочки») в
  цвете фазы, подпись слева;
* общая ось 2θ и сетка;
* перекрестие с отсчётом 2θ и d под курсором.

Рисование идёт обычными элементами Canvas (не matplotlib): вид остаётся
резким при любом масштабе, перерисовка мгновенная, а перекрестие и подписи
не требуют пересчёта графика.
"""

from __future__ import annotations

import math
import tkinter as tk
from bisect import bisect_left
from pathlib import Path

import numpy as np

from .editors import CANVAS_COMMANDS
from .match_data import MatchData, MatchLine, MatchPhase

#: Размеры полей, px.
PAD_LEFT = 134
PAD_RIGHT = 16
PAD_TOP = 14
PAD_BOTTOM = 30

#: Доля высоты, которую занимает измеренный профиль (остальное — полосы фаз).
MEASURED_FRACTION = 0.46

#: Минимальная высота полосы фазы, px.
MIN_BAND_HEIGHT = 38

BACKGROUND = "#ffffff"
PLOT_BACKGROUND = "#fcfcfc"
GRID_COLOR = "#e4e4e4"
AXIS_COLOR = "#8a8a8a"
TEXT_COLOR = "#303030"
MEASURED_COLOR = "#111111"
CALCULATED_COLOR = "#d62728"
CROSSHAIR_COLOR = "#c62828"


def _nice_step(span: float) -> float:
    """Шаг сетки: округлённое «красивое» число, близкое к span/10."""
    if span <= 0:
        return 1.0
    target = span / 10.0
    for step in (0.05, 0.1, 0.2, 0.25, 0.5, 1, 2, 5, 10, 15, 20, 25, 30,
                 45, 60, 90, 120, 180, 360):
        if step >= target:
            return step
    return 360.0


#: Шаги сетки: подбираются так, чтобы подписи не налезали друг на друга.
TICK_STEPS = (0.05, 0.1, 0.2, 0.25, 0.5, 1, 2, 5, 10, 15, 20, 25, 30,
              45, 60, 90, 120, 180, 360)

#: Минимальное расстояние между подписями оси 2θ, px.
MIN_TICK_GAP = 58.0


def _format_deg(value: float) -> str:
    """Угол в русской записи (запятая как десятичный разделитель)."""
    if abs(value) >= 100:
        text = f"{value:.1f}"
    elif abs(value) >= 10:
        text = f"{value:.2f}"
    else:
        text = f"{value:.3f}"
    return text.replace(".", ",")


def _format_number(value) -> str:
    if value is None:
        return "—"
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if abs(number) >= 1000:
        return f"{number:,.1f}".replace(",", " ").replace(".", ",")
    if abs(number) >= 10:
        return f"{number:.1f}".replace(".", ",")
    return f"{number:.3f}".replace(".", ",")


class MatchView(tk.Canvas):
    """Слоёный вид «измеренный профиль + полосы фаз» с перекрестием."""

    def __init__(self, master, **kwargs) -> None:
        kwargs.setdefault("background", BACKGROUND)
        kwargs.setdefault("highlightthickness", 0)
        kwargs.setdefault("bd", 0)
        super().__init__(master, **kwargs)
        self._data: MatchData | None = None
        self._x_min = 0.0
        self._x_max = 1.0
        self._show_grid = True
        self._show_labels = True
        self._show_calculated = True
        self._cursor_x: float | None = None
        self._crosshair_id: int | None = None
        self._drag_anchor: tuple[float, float, float] | None = None
        #: Отклик на движение курсора: ``(двухтета, d, интенсивность, фаза, линия)``.
        self.on_cursor = None
        #: Функция, вызываемая после каждой перерисовки (слой редакторов).
        self._overlay_callback = None

        self.bind("<Configure>", lambda _e: self._redraw())
        self.bind("<Motion>", self._on_motion)
        self.bind("<Leave>", self._on_leave)
        self.bind("<Button-1>", self._on_press)
        self.bind("<B1-Motion>", self._on_drag)
        self.bind("<ButtonRelease-1>", self._on_release)
        self.bind("<Double-1>", lambda _e: self.zoom_fit())
        self.bind("<MouseWheel>", self._on_wheel)
        self.bind("<Button-4>", lambda e: self._zoom_at(e, 1.0 / 1.25))
        self.bind("<Button-5>", lambda e: self._zoom_at(e, 1.25))
        self.bind("<Key>", self._on_key)
        self.focus_set()

    # -- данные -------------------------------------------------------------

    def set_data(self, data: MatchData | None) -> None:
        """Загружает образец и показывает его целиком."""
        self._data = data
        self.zoom_fit()

    @property
    def data(self) -> MatchData | None:
        return self._data

    # -- масштаб ------------------------------------------------------------

    def zoom_fit(self) -> None:
        """Показывает весь диапазон 2θ образца."""
        data = self._data
        if data is None or not data.x:
            self._x_min, self._x_max = 0.0, 1.0
        else:
            self._x_min, self._x_max = data.x_min, data.x_max
        self._redraw()

    def reset_view(self) -> None:
        """Возвращает исходный вид (полный диапазон, сетка и подписи включены)."""
        self._show_grid = True
        self._show_labels = True
        self._show_calculated = True
        self.zoom_fit()

    def zoom_in(self) -> None:
        self._zoom_at_center(1.0 / 1.4)

    def zoom_out(self) -> None:
        self._zoom_at_center(1.4)

    def _zoom_at_center(self, factor: float) -> None:
        center = 0.5 * (self._x_min + self._x_max)
        self._zoom_at_x(center, factor)

    def _zoom_at_x(self, center: float, factor: float) -> None:
        data = self._data
        if data is None or not data.x:
            return
        span = (self._x_max - self._x_min) * factor
        full = data.x_max - data.x_min
        span = max(min(span, full), min(0.02, full))
        center = min(max(center, data.x_min), data.x_max)
        self._x_min = center - span / 2.0
        self._x_max = center + span / 2.0
        self._clamp_range()
        self._redraw()

    def _clamp_range(self) -> None:
        data = self._data
        if data is None or not data.x:
            return
        full_min, full_max = data.x_min, data.x_max
        span = self._x_max - self._x_min
        if span > (full_max - full_min):
            span = full_max - full_min
        if self._x_min < full_min:
            self._x_min = full_min
            self._x_max = full_min + span
        if self._x_max > full_max:
            self._x_max = full_max
            self._x_min = full_max - span

    # -- переключатели -----------------------------------------------------

    @property
    def show_grid(self) -> bool:
        return self._show_grid

    @property
    def show_labels(self) -> bool:
        return self._show_labels

    @property
    def show_calculated(self) -> bool:
        return self._show_calculated

    def toggle_grid(self) -> bool:
        self._show_grid = not self._show_grid
        self._redraw()
        return self._show_grid

    def toggle_labels(self) -> bool:
        self._show_labels = not self._show_labels
        self._redraw()
        return self._show_labels

    def toggle_calculated(self) -> bool:
        self._show_calculated = not self._show_calculated
        self._redraw()
        return self._show_calculated

    def set_phase_visible(self, phase_id: str, visible: bool) -> None:
        """Показывает или скрывает полосу фазы."""
        if self._data is None:
            return
        for phase in self._data.phases:
            if phase.phase_id == phase_id:
                phase.visible = visible
                break
        self._redraw()

    # -- события мыши -------------------------------------------------------

    def _on_motion(self, event) -> None:
        if self._drag_anchor is not None:
            self._on_drag(event)
            return
        x = self._canvas_to_data(event.x)
        if x is None:
            return
        self._cursor_x = x
        # только перекрестие: полная перерисовка не нужна
        self._update_crosshair()
        self._report_cursor()

    def _on_leave(self, _event) -> None:
        self._cursor_x = None
        self._update_crosshair()
        self._report_cursor()

    def _on_press(self, event) -> None:
        self.focus_set()
        self._drag_anchor = (event.x, self._x_min, self._x_max)

    def _on_drag(self, event) -> None:
        if self._drag_anchor is None:
            return
        start_px, x_min, x_max = self._drag_anchor
        plot_width = max(self._plot_width(), 1)
        delta = (event.x - start_px) * (x_max - x_min) / plot_width
        self._x_min = x_min - delta
        self._x_max = x_max - delta
        self._clamp_range()
        self._redraw()

    def _on_release(self, _event) -> None:
        self._drag_anchor = None

    def _on_wheel(self, event) -> None:
        delta = getattr(event, "delta", 0)
        factor = 1.0 / 1.25 if delta > 0 else 1.25
        self._zoom_at(event, factor)

    def _zoom_at(self, event, factor: float) -> None:
        x = self._canvas_to_data(event.x)
        if x is None:
            return
        self._zoom_at_x(x, factor)

    def _on_key(self, event) -> None:
        key = event.keysym.lower()
        if key in ("plus", "equal", "kp_add"):
            self.zoom_in()
        elif key in ("minus", "kp_subtract"):
            self.zoom_out()
        elif key == "f":
            self.zoom_fit()
        elif key == "g":
            self.toggle_grid()

    # -- геометрия ----------------------------------------------------------

    def _plot_width(self) -> float:
        width = self.winfo_width()
        if width <= 1:  # окно ещё не размещено — берём запрошенный размер
            width = self.winfo_reqwidth()
        return max(width - PAD_LEFT - PAD_RIGHT, 10)

    def _plot_height(self) -> float:
        height = self.winfo_height()
        if height <= 1:
            height = self.winfo_reqheight()
        return max(height - PAD_TOP - PAD_BOTTOM, 10)

    def _data_to_canvas_x(self, x: float) -> float:
        span = self._x_max - self._x_min
        if span <= 0:
            return PAD_LEFT
        return PAD_LEFT + (x - self._x_min) / span * self._plot_width()

    def _canvas_to_data(self, px: float) -> float | None:
        if px < PAD_LEFT or px > PAD_LEFT + self._plot_width():
            return None
        span = self._x_max - self._x_min
        if span <= 0:
            return None
        return self._x_min + (px - PAD_LEFT) / self._plot_width() * span

    def _band_rects(self) -> list[tuple[str, MatchPhase | None, float, float]]:
        """Прямоугольники полос: измеренный профиль и полосы видимых фаз."""
        top = PAD_TOP
        bottom = PAD_TOP + self._plot_height()
        visible = self._data.visible_phases() if self._data else []
        if not visible:
            return [("measured", None, top, bottom)]
        measured_height = (bottom - top) * MEASURED_FRACTION
        rest = bottom - top - measured_height
        band_height = max(rest / len(visible), MIN_BAND_HEIGHT)
        rects = [("measured", None, top, top + measured_height)]
        cursor = top + measured_height
        for phase in visible:
            rects.append(("phase", phase, cursor, cursor + band_height))
            cursor += band_height
        return rects

    # -- слой редакторов ----------------------------------------------------

    def measured_band(self) -> tuple[float, float, float]:
        """(верх, низ, максимум шкалы) полосы измеренного профиля в пикселях.

        Третье число — максимум шкалы интенсивности в текущем окне: именно по
        нему профиль приводится к высоте полосы.
        """
        top, bottom = PAD_TOP, PAD_TOP + self._plot_height()
        for kind, _phase, band_top, band_bottom in self._band_rects():
            if kind == "measured":
                top, bottom = band_top, band_bottom
                break
        return top, bottom, self._measured_scale()

    def _measured_scale(self) -> float:
        """Максимум шкалы интенсивности полосы (как при рисовании профиля)."""
        data = self._data
        if data is None or not data.x:
            return 1.0
        xs = np.asarray(data.x, dtype=float)
        ys = np.asarray(data.y, dtype=float)
        i0 = int(np.searchsorted(xs, self._x_min, side="left"))
        i1 = int(np.searchsorted(xs, self._x_max, side="right"))
        window = ys[i0:i1] if i1 > i0 else ys
        top_value = float(np.max(window)) if window.size else 0.0
        return top_value if top_value > 0 else 1.0

    def data_to_canvas_x(self, x: float) -> float:
        """X в пикселях холста для точки данных 2θ."""
        return self._data_to_canvas_x(float(x))

    def canvas_to_data_x(self, px: float) -> float:
        """Обратное преобразование: пиксели холста → 2θ.

        За пределами графика берётся ближайший край диапазона.
        """
        value = self._canvas_to_data(float(px))
        if value is None:
            return self._x_min if px < PAD_LEFT else self._x_max
        return value

    def data_to_canvas_y(self, y: float) -> float:
        """Y в пикселях холста для полосы измеренного профиля (0 → низ полосы)."""
        top, bottom, scale = self.measured_band()
        height = bottom - top
        base = bottom - 1
        if scale <= 0:
            return base
        return base - (float(y) / scale) * (height - 2)

    def canvas_to_data_y(self, py: float) -> float:
        """Обратное преобразование: пиксели → интенсивность."""
        top, bottom, scale = self.measured_band()
        height = bottom - top
        base = bottom - 1
        span = height - 2
        if span <= 0 or scale <= 0:
            return 0.0
        return (base - float(py)) / span * scale

    def overlay_item(self, *args, **kwargs) -> int:
        """Создаёт элемент холста в слое «поверх» (тег overlay).

        Первым аргументом можно указать команду Canvas (line, oval, text и
        т. п.); остальные аргументы — как у соответствующего метода
        create_*. Элементы с тегом overlay удаляются при каждой перерисовке
        вида, поэтому редакторы рисуют свои маркеры заново.
        """
        kind = kwargs.pop("kind", "")
        if not kind:
            if args and isinstance(args[0], str) and args[0] in CANVAS_COMMANDS:
                kind, args = args[0], args[1:]
            else:
                kind = "line"
        tags = kwargs.pop("tags", "")
        if isinstance(tags, str):
            tags = (tags,)
        tags = tuple(tags) + ("overlay",)
        command = getattr(self, f"create_{kind}")
        return command(*args, tags=tags, **kwargs)

    def set_overlay_callback(self, callback) -> None:
        """Задаёт функцию, вызываемую после каждой перерисовки вида.

        Через неё редакторы восстанавливают слой «поверх» (маркеры опорных
        точек фона и пиков).
        """
        self._overlay_callback = callback
        self._notify_overlay()

    def _notify_overlay(self) -> None:
        """Вызывает обработчик слоя редакторов (если он задан)."""
        callback = self._overlay_callback
        if callback is None:
            return
        try:
            callback()
        except Exception:  # pragma: no cover - слой не должен ломать вид
            pass

    def refresh(self) -> None:
        """Перерисовывает вид, не сбрасывая масштаб."""
        self._redraw()

    # -- рисование ----------------------------------------------------------

    def _redraw(self) -> None:
        self.delete("overlay")  # маркеры редакторов живут отдельным слоем
        self.delete("all")
        self._crosshair_id = None
        data = self._data
        if data is None:
            self.create_text(PAD_LEFT, PAD_TOP, anchor="nw",
                             text="Нет загруженного образца.\n"
                                  "Обработайте файл из очереди — здесь появятся\n"
                                  "измеренный профиль и полосы найденных фаз.",
                             fill="#666666", justify="left",
                             font=("TkDefaultFont", 10))
            self._notify_overlay()
            return
        rects = self._band_rects()
        self._draw_background(rects)
        self._draw_grid()
        for kind, phase, top, bottom in rects:
            if kind == "measured":
                self._draw_measured(top, bottom)
            else:
                self._draw_phase(phase, top, bottom)
        self._draw_axis()
        self._update_crosshair()
        self._notify_overlay()

    def _draw_background(self, rects) -> None:
        width = PAD_LEFT + self._plot_width()
        height = PAD_TOP + self._plot_height()
        self.create_rectangle(PAD_LEFT, PAD_TOP, width, height,
                              fill=PLOT_BACKGROUND, outline="")
        for _kind, _phase, top, bottom in rects[1:]:
            self.create_line(PAD_LEFT, bottom, width, bottom,
                             fill="#dcdcdc", width=1)

    def _tick_step(self) -> float:
        """Шаг подписей оси: не меньше MIN_TICK_GAP пикселей между ними."""
        span = self._x_max - self._x_min
        if span <= 0:
            return 1.0
        plot_width = max(self._plot_width(), 1)
        min_step = span * MIN_TICK_GAP / plot_width
        for step in TICK_STEPS:
            if step >= min_step:
                return step
        return TICK_STEPS[-1]

    def _draw_grid(self) -> None:
        if not self._show_grid:
            return
        step = _nice_step(self._x_max - self._x_min)
        first = math.ceil(self._x_min / step) * step
        value = first
        while value <= self._x_max + 1e-9:
            px = self._data_to_canvas_x(value)
            self.create_line(px, PAD_TOP, px, PAD_TOP + self._plot_height(),
                             fill=GRID_COLOR, width=1)
            value += step

    def _draw_measured(self, top: float, bottom: float) -> None:
        data = self._data
        assert data is not None
        xs = np.asarray(data.x, dtype=float)
        ys = np.asarray(data.y, dtype=float)
        if xs.size == 0:
            return
        i0 = int(np.searchsorted(xs, self._x_min, side="left"))
        i1 = int(np.searchsorted(xs, self._x_max, side="right"))
        if i1 <= i0:
            return
        window_x = xs[i0:i1]
        window_y = ys[i0:i1]
        top_value = float(np.max(window_y)) if window_y.size else 0.0
        if top_value <= 0:
            top_value = 1.0
        height = bottom - top
        base = bottom - 1

        if self._show_calculated and data.calculated:
            calc = np.asarray(data.calculated, dtype=float)
            if calc.size == xs.size:
                calc_window = calc[i0:i1]
                points = self._decimate(window_x, calc_window, top_value)
                coords = self._points_to_coords(points, base, height, top_value)
                if coords:
                    self.create_line(*coords, fill=CALCULATED_COLOR, width=1)

        points = self._decimate(window_x, window_y, top_value)
        coords = self._points_to_coords(points, base, height, top_value)
        if coords:
            self.create_line(*coords, fill=MEASURED_COLOR, width=1)

        # подпись полосы: образец и шкала интенсивности
        self.create_text(PAD_LEFT - 6, top + 2, anchor="ne", text="измеренный",
                         fill=TEXT_COLOR, font=("TkDefaultFont", 8, "bold"))
        self.create_text(PAD_LEFT - 6, top + 14, anchor="ne",
                         text=f"до {_format_number(top_value)}",
                         fill="#707070", font=("TkDefaultFont", 7))
        sample = self._data.title
        if sample:
            self.create_text(PAD_LEFT + 4, top + 2, anchor="nw", text=sample,
                             fill="#404040", font=("TkDefaultFont", 8, "bold"))

    def _decimate(self, xs: np.ndarray, ys: np.ndarray, top_value: float):
        """Прореживает профиль до двух точек на столбец (пики не теряются)."""
        count = xs.size
        target = max(int(self._plot_width()), 200)
        if count <= target * 2:
            return list(zip(xs.tolist(), ys.tolist()))
        bucket = max(1, count // target)
        blocks = count // bucket
        block = ys[:blocks * bucket].reshape(-1, bucket)
        offsets = np.arange(blocks) * bucket
        low = offsets + block.argmin(axis=1)
        high = offsets + block.argmax(axis=1)
        first = np.minimum(low, high)
        second = np.maximum(low, high)
        out_x = np.empty(2 * blocks, dtype=float)
        out_y = np.empty(2 * blocks, dtype=float)
        out_x[0::2] = xs[first]
        out_y[0::2] = ys[first]
        out_x[1::2] = xs[second]
        out_y[1::2] = ys[second]
        return list(zip(out_x.tolist(), out_y.tolist()))

    def _points_to_coords(self, points, base: float, height: float, top_value: float):
        """Переводит точки данных в координаты Canvas."""
        coords: list[float] = []
        for x, y in points:
            px = self._data_to_canvas_x(x)
            py = base - (y / top_value) * (height - 2) if top_value else base
            coords.extend((px, py))
        return coords

    def _draw_phase(self, phase: MatchPhase, top: float, bottom: float) -> None:
        if phase is None:
            return
        base = bottom - 1
        height = bottom - top
        maximum = phase.max_intensity
        if maximum <= 0:
            maximum = 1.0
        for line in phase.lines:
            if line.two_theta < self._x_min or line.two_theta > self._x_max:
                continue
            px = self._data_to_canvas_x(line.two_theta)
            intensity = abs(line.intensity) / maximum
            if intensity <= 0:
                intensity = 0.004
            py = base - intensity * (height - 6)
            self.create_line(px, base, px, py, fill=phase.color, width=1)
        if self._show_labels:
            label = phase.phase_id
            if phase.weight is not None:
                label += f"  {_format_number(phase.weight)} %"
            self.create_text(PAD_LEFT - 6, top + 2, anchor="ne", text=label,
                             fill=phase.color, font=("TkDefaultFont", 8, "bold"))
            if phase.name:
                self.create_text(PAD_LEFT - 6, top + 14, anchor="ne",
                                 text=_ellipsis(phase.name, 17),
                                 fill="#707070", font=("TkDefaultFont", 7))

    def _draw_axis(self) -> None:
        bottom = PAD_TOP + self._plot_height()
        width = PAD_LEFT + self._plot_width()
        self.create_line(PAD_LEFT, bottom, width, bottom, fill=AXIS_COLOR, width=1)
        step = self._tick_step()
        first = math.ceil(self._x_min / step) * step
        value = first
        while value <= self._x_max + 1e-9:
            px = self._data_to_canvas_x(value)
            self.create_line(px, bottom, px, bottom + 4, fill=AXIS_COLOR, width=1)
            self.create_text(px, bottom + 6, anchor="n", text=_format_deg(value),
                             fill=TEXT_COLOR, font=("TkDefaultFont", 8))
            value += step
        self.create_text(PAD_LEFT + self._plot_width() / 2.0, bottom + 18,
                         anchor="n", text="2θ, °", fill=TEXT_COLOR,
                         font=("TkDefaultFont", 8))

    def _update_crosshair(self) -> None:
        """Двигает перекрестие (или убирает его) без перерисовки графика."""
        top = PAD_TOP
        bottom = PAD_TOP + self._plot_height()
        if self._cursor_x is None:
            if self._crosshair_id is not None:
                self.delete(self._crosshair_id)
                self._crosshair_id = None
            return
        px = self._data_to_canvas_x(self._cursor_x)
        if self._crosshair_id is None:
            self._crosshair_id = self.create_line(
                px, top, px, bottom, fill=CROSSHAIR_COLOR, width=1, dash=(3, 2))
        else:
            self.coords(self._crosshair_id, px, top, px, bottom)

    # -- отсчёт -------------------------------------------------------------

    def _report_cursor(self) -> None:
        if self.on_cursor is None:
            return
        if self._cursor_x is None or self._data is None:
            self.on_cursor(None)
            return
        two_theta = self._cursor_x
        d = self.d_at(two_theta)
        intensity = self.intensity_at(two_theta)
        phase, line = self.nearest_line(two_theta)
        self.on_cursor({
            "two_theta": two_theta,
            "d": d,
            "intensity": intensity,
            "phase": phase,
            "line": line,
        })

    def d_at(self, two_theta: float) -> float | None:
        """Межплоскостное расстояние d для угла 2θ (по длине волны образца)."""
        data = self._data
        if data is None:
            return None
        theta = math.radians(two_theta / 2.0)
        sin_theta = math.sin(theta)
        if sin_theta <= 1e-9:
            return None
        return data.wavelength / (2.0 * sin_theta)

    def intensity_at(self, two_theta: float) -> float | None:
        """Интенсивность измеренного профиля в точке 2θ (линейная интерполяция)."""
        data = self._data
        if data is None or not data.x:
            return None
        xs = data.x
        ys = data.y
        if two_theta < xs[0] or two_theta > xs[-1]:
            return None
        index = bisect_left(xs, two_theta)
        if index <= 0:
            return ys[0]
        if index >= len(xs):
            return ys[-1]
        x0, x1 = xs[index - 1], xs[index]
        y0, y1 = ys[index - 1], ys[index]
        if x1 == x0:
            return y0
        return y0 + (y1 - y0) * (two_theta - x0) / (x1 - x0)

    def nearest_line(self, two_theta: float) -> tuple[MatchPhase | None, MatchLine | None]:
        """Ближайшая расчётная линия видимых фаз к указанному углу."""
        if self._data is None:
            return None, None
        best: tuple[float, MatchPhase, MatchLine] | None = None
        for phase in self._data.visible_phases():
            for line in phase.lines:
                distance = abs(line.two_theta - two_theta)
                if best is None or distance < best[0]:
                    best = (distance, phase, line)
        if best is None:
            return None, None
        return best[1], best[2]

    # -- экспорт ------------------------------------------------------------

    def export_png(self, path: str | Path) -> Path:
        """Сохраняет вид в PNG (рисование через matplotlib)."""
        from ..plots import plot_match_layers

        data = self._data
        if data is None:
            raise ValueError("нет загруженного образца")
        phases = [
            {
                "phase_id": phase.phase_id,
                "name": phase.name,
                "color": phase.color,
                "weight": phase.weight,
                "lines": [(line.two_theta, line.intensity) for line in phase.lines],
            }
            for phase in data.visible_phases()
        ]
        title = f"{data.title}  ·  λ = {data.wavelength:.4f} Å"
        return plot_match_layers(
            Path(path), data.x, data.y, phases=phases,
            calculated=data.calculated if self._show_calculated else [],
            title=title,
            show_grid=self._show_grid,
            show_labels=self._show_labels,
            show_calculated=self._show_calculated,
        )


def _ellipsis(text: str, limit: int) -> str:
    """Обрезает длинную подпись."""
    value = str(text or "")
    if len(value) <= limit:
        return value
    return value[:limit - 1] + "…"
