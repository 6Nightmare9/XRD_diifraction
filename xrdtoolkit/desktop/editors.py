# -*- coding: utf-8 -*-
"""Редакторы фона и пиков для нативного окна xrdtoolkit.

Два независимых редактора работают поверх слоёного вида
(:class:`xrdtoolkit.desktop.match_view.MatchView`):

* :class:`BackgroundEditor` — ручные опорные точки фона. Щелчок по графику
  добавляет точку, маркер перетаскивается, правая кнопка мыши или клавиша
  Delete удаляет наведённый маркер. Между опорами фон восстанавливается
  сплайном (linear / pchip / cubic) с выбранным поведением на границах
  (clamp / extrapolate). Интерполяция реализована в этом модуле: внешние
  библиотеки для неё не нужны.

* :class:`PeakEditor` — ручная правка пиков: положение (2θ), высота,
  площадь и ширина FWHM (в градусах 2θ). У каждого пика рисуется маркер
  высоты и две метки ширины; метки перетаскиваются, ширина меняется
  симметрично относительно центра пика и не может стать неположительной.

Оба редактора:

* работают в координатах данных (2θ, интенсивность) и ведут стек
  отмены/повтора;
* рисуют маркеры в слое «overlay» холста — слой очищается при каждой
  перерисовке вида, поэтому редакторы сами перерисовывают маркеры;
* помечают правки пользователя: source = "manual" и fwhm_source = "manual"
  (автоматически найденные остаются "detected").
"""

from __future__ import annotations

import time
from bisect import bisect_left

import numpy as np

from ..utils import trapezoid

#: Способы интерполяции между опорными точками фона.
SPLINE_KINDS = ("linear", "pchip", "cubic")

#: Поведение фона за пределами крайних опорных точек.
BOUNDARY_MODES = ("clamp", "extrapolate")

#: Команды Canvas, которыми рисует редактор.
CANVAS_COMMANDS = ("line", "oval", "rectangle", "text", "polygon", "arc", "image")

#: Минимальная ширина пика (градусы 2θ): FWHM не может стать неположительным.
MIN_FWHM_DEG = 1e-4

#: Сколько точек профиля попадает в кривую фона (прореживание).
CURVE_POINTS = 600


# ---------------------------------------------------------------------------
# Интерполяция (своя реализация, без scipy)
# ---------------------------------------------------------------------------

def _pchip_end_slope(h0: float, h1: float, d0: float, d1: float) -> float:
    """Наклон на краю отрезка по алгоритму Фрича–Карлсона."""
    slope = ((2.0 * h0 + h1) * d0 - h0 * d1) / (h0 + h1)
    if slope * d0 <= 0:
        return 0.0
    if d0 * d1 < 0 and abs(slope) > abs(3.0 * d0):
        return 3.0 * d0
    return slope


def _pchip_slopes(h: np.ndarray, delta: np.ndarray) -> np.ndarray:
    """Производные в опорных точках для монотонного сплайна (PCHIP)."""
    n = h.size + 1
    slopes = np.zeros(n, dtype=float)
    if n == 2:
        slopes[:] = delta[0]
        return slopes
    for k in range(1, n - 1):
        if delta[k - 1] * delta[k] > 0:
            w1 = 2.0 * h[k] + h[k - 1]
            w2 = h[k] + 2.0 * h[k - 1]
            slopes[k] = (w1 + w2) / (w1 / delta[k - 1] + w2 / delta[k])
        else:
            slopes[k] = 0.0
    slopes[0] = _pchip_end_slope(h[0], h[1], delta[0], delta[1])
    slopes[-1] = _pchip_end_slope(h[-1], h[-2], delta[-1], delta[-2])
    return slopes


def _natural_second_derivatives(ax: np.ndarray, ay: np.ndarray,
                                 h: np.ndarray) -> np.ndarray:
    """Вторые производные натурального кубического сплайна."""
    n = ax.size
    m = np.zeros(n, dtype=float)
    if n < 3:
        return m
    delta = np.diff(ay) / h
    alpha = np.zeros(n, dtype=float)
    alpha[1:-1] = 3.0 * (delta[1:] - delta[:-1])
    lower = np.ones(n, dtype=float)
    mu = np.zeros(n, dtype=float)
    z = np.zeros(n, dtype=float)
    for i in range(1, n - 1):
        lower[i] = 2.0 * (ax[i + 1] - ax[i - 1]) - h[i - 1] * mu[i - 1]
        mu[i] = h[i] / lower[i]
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / lower[i]
    for j in range(n - 2, -1, -1):
        m[j] = z[j] - mu[j] * m[j + 1]
    return m


def _spline_coefficients(ax: np.ndarray, ay: np.ndarray, kind: str) -> np.ndarray:
    """Коэффициенты полиномов по интервалам.

    Возвращает массив (n-1, 4): на интервале значение считается как
    a + b·dx + c·dx² + d·dx³, где dx = x - x_начало.
    """
    n = ax.size
    h = np.diff(ax)
    delta = np.diff(ay) / h
    if kind == "linear":
        return np.column_stack([ay[:-1], delta,
                                np.zeros(n - 1), np.zeros(n - 1)])
    if kind == "pchip":
        slopes = _pchip_slopes(h, delta)
        a = ay[:-1]
        b = slopes[:-1] * h
        # эрмитов кубический многочлен в степенной форме:
        # y = y0 + d0·dx + c·dx² + d·dx³
        c = (3.0 * delta - (2.0 * slopes[:-1] + slopes[1:])) / h
        d = (slopes[:-1] + slopes[1:] - 2.0 * delta) / (h ** 2)
        return np.column_stack([a, b, c, d])
    # cubic — натуральный сплайн (вторые производные на краях нулевые)
    m = _natural_second_derivatives(ax, ay, h)
    a = ay[:-1]
    b = delta - h * (2.0 * m[:-1] + m[1:]) / 6.0
    c = m[:-1] / 2.0
    d = (m[1:] - m[:-1]) / (6.0 * h)
    return np.column_stack([a, b, c, d])


def _evaluate_spline(xs: np.ndarray, ax: np.ndarray, ay: np.ndarray,
                     coeffs: np.ndarray, boundary: str) -> np.ndarray:
    """Значения сплайна в точках xs с учётом поведения на границах."""
    n = ax.size
    index = np.clip(np.searchsorted(ax, xs, side="right") - 1, 0, n - 2)
    dx = xs - ax[index]
    values = (coeffs[index, 0] + coeffs[index, 1] * dx
              + coeffs[index, 2] * dx ** 2 + coeffs[index, 3] * dx ** 3)
    left = xs < ax[0]
    right = xs > ax[-1]
    if boundary == "clamp":
        values = np.where(left, ay[0], values)
        values = np.where(right, ay[-1], values)
    else:
        # extrapolate — полином крайнего интервала продолжается наружу
        dl = xs - ax[0]
        values = np.where(left, coeffs[0, 0] + coeffs[0, 1] * dl
                          + coeffs[0, 2] * dl ** 2 + coeffs[0, 3] * dl ** 3,
                          values)
        dr = xs - ax[-2]
        values = np.where(right, coeffs[-1, 0] + coeffs[-1, 1] * dr
                          + coeffs[-1, 2] * dr ** 2 + coeffs[-1, 3] * dr ** 3,
                          values)
    return values


def background_curve(x: list[float], anchors: list[dict], kind: str = "linear",
                     boundary: str = "clamp") -> list[float]:
    """Фон по опорным точкам на всей сетке x.

    Пустые опорные точки дают нулевой фон, одна точка — постоянный фон.
    """
    xs = np.asarray(list(x), dtype=float)
    if xs.size == 0:
        return []
    if not anchors:
        return [0.0] * int(xs.size)
    ax = np.asarray([float(a["two_theta_deg"]) for a in anchors], dtype=float)
    ay = np.asarray([float(a["intensity"]) for a in anchors], dtype=float)
    order = np.argsort(ax)
    ax, ay = ax[order], ay[order]
    if ax.size == 1:
        return [float(ay[0])] * int(xs.size)
    coeffs = _spline_coefficients(ax, ay, kind)
    values = _evaluate_spline(xs, ax, ay, coeffs, boundary)
    return [float(v) for v in values]


# ---------------------------------------------------------------------------
# Общая часть редакторов
# ---------------------------------------------------------------------------

class _CanvasEditor:
    """События холста, стек отмены и слой маркеров — общее для редакторов."""

    #: Тег, который занимает редактор на холсте (входит в слой «overlay»).
    overlay_tag = "overlay"

    def __init__(self, view, on_change=None) -> None:
        self._view = view
        self._on_change = on_change
        self._undo: list = []
        self._redo: list = []
        self._saved: dict[str, str] = {}
        self._active = False

    # -- стек отмены --------------------------------------------------------

    def _state(self):
        """Текущее состояние редактора (для отмены)."""
        raise NotImplementedError

    def _restore(self, state) -> None:
        """Восстанавливает состояние редактора (для отмены/повтора)."""
        raise NotImplementedError

    def _recompute(self) -> None:
        """Пересчёт внутренних величин после изменения."""

    def _push_undo(self, state) -> None:
        self._undo.append(state)
        if len(self._undo) > 200:
            self._undo.pop(0)
        self._redo.clear()

    def undo(self) -> None:
        """Отменяет последнее действие."""
        if not self._undo:
            return
        state = self._undo.pop()
        self._redo.append(self._state())
        self._restore(state)
        self._after_change()

    def redo(self) -> None:
        """Повторяет отменённое действие."""
        if not self._redo:
            return
        state = self._redo.pop()
        self._undo.append(self._state())
        self._restore(state)
        self._after_change()

    def can_undo(self) -> bool:
        """Есть ли что отменять."""
        return bool(self._undo)

    def can_redo(self) -> bool:
        """Есть ли что повторить."""
        return bool(self._redo)

    def clear_history(self) -> None:
        """Очищает стек отмены (например, после загрузки из файла)."""
        self._undo.clear()
        self._redo.clear()

    def _after_change(self) -> None:
        """Пересчёт, перерисовка маркеров и уведомление слушателя."""
        self._recompute()
        self.redraw_overlay()
        if self._on_change is not None:
            self._on_change()

    # -- события холста -----------------------------------------------------

    def _bind(self, sequence: str, func, add: bool = False) -> None:
        """Подписывает обработчик, сохраняя прежнюю подписку холста."""
        if sequence not in self._saved:
            try:
                self._saved[sequence] = self._view.bind(sequence) or ""
            except Exception:  # pragma: no cover - холст без подписки
                self._saved[sequence] = ""
        if add:
            self._view.bind(sequence, func, add="+")
        else:
            self._view.bind(sequence, func)

    def _unbind_all(self) -> None:
        """Возвращает холсту прежние подписки."""
        for sequence, script in self._saved.items():
            try:
                self._view.bind(sequence, script)
            except Exception:  # pragma: no cover
                pass
        self._saved.clear()

    def bind(self) -> None:
        """Подписывает события мыши на холсте."""
        raise NotImplementedError

    def unbind(self) -> None:
        """Снимает подписки событий мыши с холста."""
        if not self._active:
            return
        self._unbind_all()
        self._active = False
        self.redraw_overlay()

    # -- рисование ----------------------------------------------------------

    def redraw_overlay(self) -> None:
        """Рисует маркеры редактора поверх рисунка."""
        raise NotImplementedError

    # -- вспомогательное ----------------------------------------------------

    def _profile_value(self, x: float) -> float:
        """Значение профиля в точке 2θ (линейная интерполяция)."""
        raise NotImplementedError

    @staticmethod
    def _format_deg(value: float) -> str:
        """Угол в русской записи (запятая как десятичный разделитель)."""
        return f"{float(value):.3f}".replace(".", ",")


# ---------------------------------------------------------------------------
# Редактор фона
# ---------------------------------------------------------------------------

class BackgroundEditor(_CanvasEditor):
    """Редактор фона: опорные точки на графике, сплайн, отмена/повтор.

    Работает в координатах данных (2θ, интенсивность). Профиль задаётся
    методом set_profile, фон по опорным точкам считается методом compute.
    """

    #: Тег слоя маркеров редактора на холсте.
    overlay_tag = "bg_editor"

    #: Цвет маркера опорной точки.
    anchor_color = "#1f77b4"
    #: Цвет кривой фона.
    curve_color = "#2ca02c"
    #: Радиус маркера опорной точки, px.
    anchor_radius = 5
    #: Радиус зоны захвата маркера, px.
    grab_radius = 9

    def __init__(self, view, on_change=None) -> None:
        super().__init__(view, on_change)
        self._x: list[float] = []
        self._y: list[float] = []
        self._anchors: list[dict] = []
        self._kind = "linear"
        self._boundary = "clamp"
        self._background: list[float] = []
        self._drag_index = -1
        self._drag_state = None
        self._hover = -1
        self._last_click = (0.0, 0.0, 0.0)

    # -- данные -------------------------------------------------------------

    def set_profile(self, x: list[float], y: list[float]) -> None:
        """Задаёт профиль, по которому считается фон."""
        self._x = [float(v) for v in x]
        self._y = [float(v) for v in y]
        self._recompute()

    def set_anchors(self, anchors: list[dict]) -> None:
        """Задаёт опорные точки фона (списком словарей)."""
        self._anchors = self._normalize(anchors)
        self.clear_history()
        self._recompute()

    def anchors(self) -> list[dict]:
        """Копия списка опорных точек."""
        return [dict(anchor) for anchor in self._anchors]

    def set_spline(self, kind: str, boundary: str) -> None:
        """Задаёт способ интерполяции и поведение на границах."""
        kind = str(kind or "linear").strip().lower()
        boundary = str(boundary or "clamp").strip().lower()
        if kind not in SPLINE_KINDS:
            raise ValueError(f"неизвестный вид сплайна '{kind}'; "
                             f"доступны: {', '.join(SPLINE_KINDS)}")
        if boundary not in BOUNDARY_MODES:
            raise ValueError(f"неизвестное поведение на границах '{boundary}'; "
                             f"доступны: {', '.join(BOUNDARY_MODES)}")
        if (kind, boundary) == (self._kind, self._boundary):
            return
        state = self._state()
        self._kind, self._boundary = kind, boundary
        self._push_undo(state)
        self._after_change()

    def spline(self) -> tuple[str, str]:
        """Текущие настройки сплайна: (вид, поведение на границах)."""
        return self._kind, self._boundary

    def compute(self) -> list[float]:
        """Фон по опорным точкам на всей сетке профиля."""
        return list(self._background)

    # -- опорные точки ------------------------------------------------------

    def add_anchor(self, two_theta: float, intensity: float) -> None:
        """Добавляет опорную точку (2θ, интенсивность)."""
        self._insert_anchor(two_theta, intensity)

    def _insert_anchor(self, two_theta: float, intensity: float) -> int:
        """Добавляет опорную точку и возвращает её номер."""
        state = self._state()
        anchor = {"two_theta_deg": float(two_theta),
                  "intensity": float(intensity)}
        self._anchors.append(anchor)
        self._anchors.sort(key=lambda item: item["two_theta_deg"])
        self._push_undo(state)
        self._after_change()
        for index, item in enumerate(self._anchors):
            if item is anchor:
                return index
        return len(self._anchors) - 1

    def move_anchor(self, index: int, two_theta: float, intensity: float) -> None:
        """Переносит опорную точку на новое место."""
        if not 0 <= index < len(self._anchors):
            raise IndexError(f"нет опорной точки с номером {index}")
        state = self._state()
        self._anchors[index]["two_theta_deg"] = float(two_theta)
        self._anchors[index]["intensity"] = float(intensity)
        self._anchors.sort(key=lambda item: item["two_theta_deg"])
        self._push_undo(state)
        self._after_change()

    def remove_anchor(self, index: int) -> None:
        """Удаляет опорную точку."""
        if not 0 <= index < len(self._anchors):
            raise IndexError(f"нет опорной точки с номером {index}")
        state = self._state()
        self._anchors.pop(index)
        self._push_undo(state)
        self._after_change()

    def clear(self) -> None:
        """Удаляет все опорные точки."""
        state = self._state()
        self._anchors = []
        self._push_undo(state)
        self._after_change()

    # -- стек отмены --------------------------------------------------------

    def _state(self):
        return ([dict(anchor) for anchor in self._anchors],
                self._kind, self._boundary)

    def _restore(self, state) -> None:
        anchors, kind, boundary = state
        self._anchors = [dict(anchor) for anchor in anchors]
        self._kind, self._boundary = kind, boundary

    def _recompute(self) -> None:
        self._background = background_curve(self._x, self._anchors,
                                            self._kind, self._boundary)

    @staticmethod
    def _normalize(anchors) -> list[dict]:
        """Приводит список опорных точек к виду {two_theta_deg, intensity}."""
        out: list[dict] = []
        for item in anchors or []:
            try:
                two_theta = float(item["two_theta_deg"])
                intensity = float(item["intensity"])
            except (KeyError, TypeError, ValueError):
                continue
            out.append({"two_theta_deg": two_theta, "intensity": intensity})
        out.sort(key=lambda item: item["two_theta_deg"])
        return out

    # -- события мыши -------------------------------------------------------

    def bind(self) -> None:
        """Подписывает события мыши на холсте."""
        if self._active:
            return
        self._bind("<Button-1>", self._on_press)
        self._bind("<B1-Motion>", self._on_drag)
        self._bind("<ButtonRelease-1>", self._on_release)
        self._bind("<Double-1>", lambda _e: None)
        self._bind("<Button-3>", self._on_right_click)
        self._bind("<Motion>", self._on_motion, add=True)
        self._bind("<Delete>", self._on_key)
        self._bind("<BackSpace>", self._on_key)
        self._active = True

    def _on_press(self, event) -> None:
        try:
            self._view.focus_set()
        except Exception:  # pragma: no cover - холст без фокуса
            pass
        now = time.monotonic()
        last_time, last_x, last_y = self._last_click
        self._last_click = (now, event.x, event.y)
        # двойной щелчок не должен добавлять вторую точку
        if (now - last_time < 0.4 and abs(event.x - last_x) < 4
                and abs(event.y - last_y) < 4):
            return
        index = self._anchor_at(event.x, event.y)
        if index >= 0:
            self._drag_index = index
            self._drag_state = self._state()
            return
        if not self._in_band(event.y):
            return
        two_theta = self._view.canvas_to_data_x(event.x)
        # новая точка сразу же перетаскивается: продолжаем движение мыши
        index = self._insert_anchor(two_theta, self._profile_value(two_theta))
        self._drag_index = index
        self._drag_state = None

    def _on_drag(self, event) -> None:
        if self._drag_index < 0:
            return
        two_theta = self._view.canvas_to_data_x(event.x)
        intensity = self._view.canvas_to_data_y(event.y)
        anchor = self._anchors[self._drag_index]
        anchor["two_theta_deg"] = float(two_theta)
        anchor["intensity"] = float(intensity)
        self._recompute()
        self.redraw_overlay()

    def _on_release(self, _event) -> None:
        if self._drag_index < 0:
            return
        state, self._drag_state = self._drag_state, None
        self._drag_index = -1
        self._anchors.sort(key=lambda item: item["two_theta_deg"])
        if state is not None:
            self._push_undo(state)
        self._after_change()

    def _on_motion(self, event) -> None:
        self._hover = self._anchor_at(event.x, event.y)

    def _on_right_click(self, event) -> None:
        index = self._anchor_at(event.x, event.y)
        if index >= 0:
            self.remove_anchor(index)

    def _on_key(self, event) -> None:
        if str(event.keysym).lower() not in ("delete", "backspace"):
            return
        if self._hover >= 0:
            self.remove_anchor(self._hover)

    # -- рисование ----------------------------------------------------------

    def redraw_overlay(self) -> None:
        """Рисует кривую фона и маркеры опорных точек."""
        view = self._view
        try:
            view.delete(self.overlay_tag)
        except Exception:  # pragma: no cover
            return
        if not self._active or not self._x:
            return
        if len(self._anchors) >= 2 and self._background:
            self._draw_curve()
        for anchor in self._anchors:
            px = view.data_to_canvas_x(anchor["two_theta_deg"])
            py = view.data_to_canvas_y(anchor["intensity"])
            radius = self.anchor_radius
            view.overlay_item("oval", px - radius, py - radius,
                              px + radius, py + radius,
                              fill=self.anchor_color, outline="#ffffff",
                              width=1, tags=self.overlay_tag)

    def _draw_curve(self) -> None:
        """Кривая фона поверх рисунка (точки прорежены)."""
        view = self._view
        step = max(1, len(self._x) // CURVE_POINTS)
        coords: list[float] = []
        for index in range(0, len(self._x), step):
            px = view.data_to_canvas_x(self._x[index])
            py = view.data_to_canvas_y(self._background[index])
            coords.extend((px, py))
        if len(coords) < 4:
            return
        view.overlay_item("line", *coords, fill=self.curve_color, width=1,
                          dash=(4, 2), tags=self.overlay_tag)

    # -- вспомогательное ----------------------------------------------------

    def _anchor_at(self, px: float, py: float) -> int:
        """Номер опорной точки под курсором (или -1)."""
        for index, anchor in enumerate(self._anchors):
            ax = self._view.data_to_canvas_x(anchor["two_theta_deg"])
            ay = self._view.data_to_canvas_y(anchor["intensity"])
            if (abs(px - ax) <= self.grab_radius
                    and abs(py - ay) <= self.grab_radius):
                return index
        return -1

    def _in_band(self, py: float) -> bool:
        """Находится ли точка холста в полосе измеренного профиля."""
        top, bottom, _scale = self._view.measured_band()
        return top <= py <= bottom

    def _profile_value(self, x: float) -> float:
        """Значение профиля в точке 2θ (линейная интерполяция)."""
        if not self._x:
            return 0.0
        if x <= self._x[0]:
            return self._y[0]
        if x >= self._x[-1]:
            return self._y[-1]
        index = bisect_left(self._x, x)
        if index <= 0:
            return self._y[0]
        if index >= len(self._x):
            return self._y[-1]
        x0, x1 = self._x[index - 1], self._x[index]
        y0, y1 = self._y[index - 1], self._y[index]
        if x1 == x0:
            return y0
        return y0 + (y1 - y0) * (x - x0) / (x1 - x0)


# ---------------------------------------------------------------------------
# Редактор пиков
# ---------------------------------------------------------------------------

class PeakEditor(_CanvasEditor):
    """Редактор пиков: добавление, удаление, изменение 2θ, высоты, площади и FWHM.

    У каждого пика рисуется маркер высоты и две метки ширины (FWHM в
    градусах 2θ). Метки ширины перетаскиваются: ширина меняется симметрично
    относительно центра пика и не может стать неположительной. Правки
    пользователя помечаются source = "manual" и fwhm_source = "manual",
    автоматически найденные пики остаются source = "detected".
    """

    #: Тег слоя маркеров редактора на холсте.
    overlay_tag = "pk_editor"

    #: Цвет маркеров пиков.
    peak_color = "#d62728"
    #: Радиус зоны захвата маркера высоты, px.
    grab_radius = 8

    def __init__(self, view, on_change=None) -> None:
        super().__init__(view, on_change)
        self._x: list[float] = []
        self._y: list[float] = []
        self._peaks: list[dict] = []
        self._drag = None
        self._hover = -1

    # -- данные -------------------------------------------------------------

    def set_profile(self, x: list[float], y: list[float],
                    peaks: list[dict]) -> None:
        """Задаёт профиль детекции и список пиков."""
        self._x = [float(v) for v in x]
        self._y = [float(v) for v in y]
        self._peaks = self._normalize(peaks)
        self.clear_history()

    def peaks(self) -> list[dict]:
        """Копия списка пиков с обновлёнными значениями."""
        return [dict(peak) for peak in self._peaks]

    # -- правки -------------------------------------------------------------

    def add_peak(self, two_theta: float) -> dict:
        """Добавляет пик в указанной точке 2θ и возвращает его."""
        state = self._state()
        center = float(two_theta)
        intensity = self._profile_value(center)
        fwhm = self._estimate_fwhm(center)
        peak = {
            "index": len(self._peaks),
            "two_theta_deg": center,
            "intensity": intensity,
            "area": self._area(center, fwhm),
            "fwhm_deg": fwhm,
            "d_A": None,
            "snr": None,
            "source": "manual",
            "fwhm_source": "manual",
        }
        self._peaks.append(peak)
        self._peaks.sort(key=lambda item: item["two_theta_deg"])
        self._renumber()
        self._push_undo(state)
        self._after_change()
        return dict(peak)

    def remove_peak(self, index: int) -> None:
        """Удаляет пик."""
        if not 0 <= index < len(self._peaks):
            raise IndexError(f"нет пика с номером {index}")
        state = self._state()
        self._peaks.pop(index)
        self._renumber()
        self._push_undo(state)
        self._after_change()

    def update_peak(self, index: int, *, two_theta=None, intensity=None,
                    area=None, fwhm_deg=None) -> None:
        """Изменяет положение, высоту, площадь или ширину пика."""
        if not 0 <= index < len(self._peaks):
            raise IndexError(f"нет пика с номером {index}")
        state = self._state()
        peak = self._peaks[index]
        if two_theta is not None:
            peak["two_theta_deg"] = float(two_theta)
        if intensity is not None:
            peak["intensity"] = float(intensity)
        if fwhm_deg is not None:
            peak["fwhm_deg"] = max(float(fwhm_deg), MIN_FWHM_DEG)
            peak["fwhm_source"] = "manual"
        if area is not None:
            peak["area"] = float(area)
        elif fwhm_deg is not None or two_theta is not None:
            # площадь зависит от положения и ширины — пересчитываем
            peak["area"] = self._area(peak["two_theta_deg"], peak["fwhm_deg"])
        peak["source"] = "manual"
        self._peaks.sort(key=lambda item: item["two_theta_deg"])
        self._renumber()
        self._push_undo(state)
        self._after_change()

    def set_fwhm(self, index: int, fwhm_deg: float) -> None:
        """Задаёт ширину пика FWHM (в градусах 2θ)."""
        self.update_peak(index, fwhm_deg=fwhm_deg)

    # -- стек отмены --------------------------------------------------------

    def _state(self):
        return [dict(peak) for peak in self._peaks]

    def _restore(self, state) -> None:
        self._peaks = [dict(peak) for peak in state]

    def _renumber(self) -> None:
        for index, peak in enumerate(self._peaks):
            peak["index"] = index

    @staticmethod
    def _normalize(peaks) -> list[dict]:
        """Приводит список пиков к единому виду."""
        out: list[dict] = []
        for item in peaks or []:
            try:
                two_theta = float(item["two_theta_deg"])
            except (KeyError, TypeError, ValueError):
                continue
            peak = {
                "index": len(out),
                "two_theta_deg": two_theta,
                "intensity": float(item.get("intensity", 0.0) or 0.0),
                "area": float(item.get("area", 0.0) or 0.0),
                "fwhm_deg": float(item.get("fwhm_deg", 0.0) or 0.0),
                "d_A": item.get("d_A"),
                "snr": item.get("snr"),
                "source": str(item.get("source") or "detected"),
                "fwhm_source": str(item.get("fwhm_source") or "detected"),
            }
            out.append(peak)
        out.sort(key=lambda item: item["two_theta_deg"])
        for index, peak in enumerate(out):
            peak["index"] = index
        return out

    # -- события мыши -------------------------------------------------------

    def bind(self) -> None:
        """Подписывает события мыши на холсте."""
        if self._active:
            return
        self._bind("<Button-1>", self._on_press)
        self._bind("<B1-Motion>", self._on_drag)
        self._bind("<ButtonRelease-1>", self._on_release)
        self._bind("<Double-1>", lambda _e: None)
        self._bind("<Button-3>", self._on_right_click)
        self._bind("<Motion>", self._on_motion, add=True)
        self._bind("<Delete>", self._on_key)
        self._bind("<BackSpace>", self._on_key)
        self._active = True

    def _on_press(self, event) -> None:
        try:
            self._view.focus_set()
        except Exception:  # pragma: no cover
            pass
        target = self._target_at(event.x, event.y)
        if target is not None:
            index, kind = target
            self._drag = (index, kind, self._state())
            return
        if not self._in_band(event.y):
            return
        self.add_peak(self._view.canvas_to_data_x(event.x))

    def _on_drag(self, event) -> None:
        if self._drag is None:
            return
        index, kind, _state = self._drag
        peak = self._peaks[index]
        if kind == "width":
            center = peak["two_theta_deg"]
            distance = abs(self._view.canvas_to_data_x(event.x) - center)
            fwhm = max(2.0 * distance, MIN_FWHM_DEG)
            peak["fwhm_deg"] = fwhm
            peak["fwhm_source"] = "manual"
            peak["source"] = "manual"
            peak["area"] = self._area(center, fwhm)
        else:
            peak["intensity"] = self._view.canvas_to_data_y(event.y)
            peak["source"] = "manual"
        self._recompute()
        self.redraw_overlay()

    def _on_release(self, _event) -> None:
        if self._drag is None:
            return
        _index, _kind, state = self._drag
        self._drag = None
        self._push_undo(state)
        self._after_change()

    def _on_motion(self, event) -> None:
        target = self._target_at(event.x, event.y)
        self._hover = -1 if target is None else target[0]

    def _on_right_click(self, event) -> None:
        target = self._target_at(event.x, event.y)
        if target is not None:
            self.remove_peak(target[0])

    def _on_key(self, event) -> None:
        if str(event.keysym).lower() not in ("delete", "backspace"):
            return
        if self._hover >= 0:
            self.remove_peak(self._hover)

    # -- рисование ----------------------------------------------------------

    def redraw_overlay(self) -> None:
        """Рисует маркеры высоты и метки ширины для каждого пика."""
        view = self._view
        try:
            view.delete(self.overlay_tag)
        except Exception:  # pragma: no cover
            return
        if not self._active:
            return
        for peak in self._peaks:
            self._draw_peak(peak)

    def _draw_peak(self, peak: dict) -> None:
        """Рисует один пик: маркер высоты, две метки ширины и подпись FWHM."""
        view = self._view
        center = peak["two_theta_deg"]
        intensity = peak["intensity"]
        fwhm = max(float(peak.get("fwhm_deg") or 0.0), 0.0)
        cx = view.data_to_canvas_x(center)
        cy = view.data_to_canvas_y(intensity)
        half = view.data_to_canvas_y(0.5 * intensity)
        left = view.data_to_canvas_x(center - 0.5 * fwhm)
        right = view.data_to_canvas_x(center + 0.5 * fwhm)
        # линия на половине высоты — границы FWHM
        view.overlay_item("line", left, half, right, half,
                          fill=self.peak_color, dash=(3, 2), tags=self.overlay_tag)
        # метки ширины (перетаскиваются)
        view.overlay_item("line", left, half - 6, left, half + 6,
                          fill=self.peak_color, width=2, tags=self.overlay_tag)
        view.overlay_item("line", right, half - 6, right, half + 6,
                          fill=self.peak_color, width=2, tags=self.overlay_tag)
        # маркер высоты
        view.overlay_item("line", cx - 6, cy, cx + 6, cy,
                          fill=self.peak_color, width=2, tags=self.overlay_tag)
        view.overlay_item("line", cx, cy - 4, cx, cy + 4,
                          fill=self.peak_color, width=2, tags=self.overlay_tag)
        label = f"FWHM {self._format_deg(fwhm)}°"
        view.overlay_item("text", cx, min(cy, half) - 9, text=label,
                          fill=self.peak_color, font=("TkDefaultFont", 7),
                          tags=self.overlay_tag)

    # -- вспомогательное ----------------------------------------------------

    def _target_at(self, px: float, py: float) -> tuple[int, str] | None:
        """Что под курсором: (номер пика, "width" | "height")."""
        for index, peak in enumerate(self._peaks):
            center = peak["two_theta_deg"]
            fwhm = max(float(peak.get("fwhm_deg") or 0.0), 0.0)
            half = self._view.data_to_canvas_y(0.5 * peak["intensity"])
            for sign in (-1.0, 1.0):
                marker = self._view.data_to_canvas_x(center + sign * 0.5 * fwhm)
                if (abs(px - marker) <= self.grab_radius
                        and abs(py - half) <= self.grab_radius):
                    return index, "width"
            cx = self._view.data_to_canvas_x(center)
            cy = self._view.data_to_canvas_y(peak["intensity"])
            if abs(px - cx) <= self.grab_radius and abs(py - cy) <= self.grab_radius:
                return index, "height"
        return None

    def _in_band(self, py: float) -> bool:
        """Находится ли точка холста в полосе измеренного профиля."""
        top, bottom, _scale = self._view.measured_band()
        return top <= py <= bottom

    def _profile_value(self, x: float) -> float:
        """Значение профиля детекции в точке 2θ."""
        if not self._x:
            return 0.0
        if x <= self._x[0]:
            return self._y[0]
        if x >= self._x[-1]:
            return self._y[-1]
        index = bisect_left(self._x, x)
        if index <= 0:
            return self._y[0]
        if index >= len(self._x):
            return self._y[-1]
        x0, x1 = self._x[index - 1], self._x[index]
        y0, y1 = self._y[index - 1], self._y[index]
        if x1 == x0:
            return y0
        return y0 + (y1 - y0) * (x - x0) / (x1 - x0)

    def _estimate_fwhm(self, center: float) -> float:
        """Оценка ширины пика по профилю (ширина на половине высоты)."""
        if not self._x:
            return 0.1
        step = abs(self._x[-1] - self._x[0]) / max(len(self._x) - 1, 1)
        window = max(3.0, min(abs(center - self._x[0]), abs(self._x[-1] - center)))
        left = max(center - window, self._x[0])
        right = min(center + window, self._x[-1])
        values = [(xx, yy) for xx, yy in zip(self._x, self._y)
                  if left <= xx <= right]
        if len(values) < 3:
            return max(4.0 * step, MIN_FWHM_DEG)
        peak_value = max(yy for _xx, yy in values)
        base = min(yy for _xx, yy in values)
        half = base + 0.5 * (peak_value - base)
        index = min(range(len(values)), key=lambda i: abs(values[i][0] - center))
        if values[index][1] < half:
            return max(4.0 * step, MIN_FWHM_DEG)
        x_low = values[index][0]
        for i in range(index, 0, -1):
            if values[i - 1][1] <= half <= values[i][1]:
                x_low = _cross(values[i - 1], values[i], half)
                break
        x_high = values[index][0]
        for i in range(index, len(values) - 1):
            if values[i][1] >= half >= values[i + 1][1]:
                x_high = _cross(values[i], values[i + 1], half)
                break
        width = x_high - x_low
        if width <= 0:
            return max(4.0 * step, MIN_FWHM_DEG)
        return max(width, MIN_FWHM_DEG)

    def _area(self, center: float, fwhm: float) -> float:
        """Площадь пика по профилю в окне ±4·FWHM."""
        if not self._x:
            return 0.0
        step = abs(self._x[-1] - self._x[0]) / max(len(self._x) - 1, 1)
        half = max(4.0 * max(fwhm, MIN_FWHM_DEG), 3.0 * step)
        points = [(xx, yy) for xx, yy in zip(self._x, self._y)
                  if center - half <= xx <= center + half]
        if len(points) < 3:
            return 0.0
        return float(trapezoid([p[1] for p in points], [p[0] for p in points]))


def _cross(first: tuple[float, float], second: tuple[float, float],
           level: float) -> float:
    """Абсцисса пересечения отрезка профиля с уровнем."""
    x0, y0 = first
    x1, y1 = second
    if y1 == y0:
        return x0
    return x0 + (level - y0) * (x1 - x0) / (y1 - y0)
