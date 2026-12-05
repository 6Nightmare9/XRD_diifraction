"""Редакторы фона и пиков: проверки логики без графики.

Редакторы работают через публичный интерфейс вида (координаты «данные ↔
пиксели», слой «overlay», подписки на события), поэтому проверяются
заглушкой холста: реальный Tk не нужен.
"""

from __future__ import annotations

import pytest

from xrdtoolkit.desktop.editors import (
    BackgroundEditor,
    PeakEditor,
    background_curve,
)


class FakeView:
    """Холст-заглушка с теми же методами, что у MatchView."""

    PAD_LEFT = 100.0
    PLOT_WIDTH = 800.0
    BAND_TOP = 0.0
    BAND_BOTTOM = 200.0

    def __init__(self, x=None, y=None) -> None:
        self.x = list(x or [])
        self.y = list(y or [])
        self.items: list[tuple] = []
        self.scripts: dict[str, str] = {}
        self.focused = False

    # -- геометрия ----------------------------------------------------------

    @property
    def _x_min(self) -> float:
        return min(self.x) if self.x else 0.0

    @property
    def _x_max(self) -> float:
        return max(self.x) if self.x else 1.0

    @property
    def _scale(self) -> float:
        return max(self.y) if self.y else 1.0

    def measured_band(self) -> tuple[float, float, float]:
        return self.BAND_TOP, self.BAND_BOTTOM, self._scale

    def data_to_canvas_x(self, x: float) -> float:
        span = self._x_max - self._x_min
        if span <= 0:
            return self.PAD_LEFT
        return self.PAD_LEFT + (x - self._x_min) / span * self.PLOT_WIDTH

    def canvas_to_data_x(self, px: float) -> float:
        span = self._x_max - self._x_min
        return self._x_min + (px - self.PAD_LEFT) / self.PLOT_WIDTH * span

    def data_to_canvas_y(self, y: float) -> float:
        height = self.BAND_BOTTOM - self.BAND_TOP
        return self.BAND_BOTTOM - 1 - (y / self._scale) * (height - 2)

    def canvas_to_data_y(self, py: float) -> float:
        height = self.BAND_BOTTOM - self.BAND_TOP
        return (self.BAND_BOTTOM - 1 - py) / (height - 2) * self._scale

    # -- холст --------------------------------------------------------------

    def overlay_item(self, *args, **kwargs) -> int:
        self.items.append((args, kwargs))
        return len(self.items)

    def delete(self, tag) -> None:
        self.items = [item for item in self.items
                      if tag not in (item[1].get("tags") or ())]

    def bind(self, sequence, func=None, add=None):
        if func is None:
            return self.scripts.get(sequence, "")
        self.scripts[sequence] = f"bind:{sequence}:{getattr(func, '__name__', func)}"
        return self.scripts[sequence]

    def unbind(self, sequence, func=None) -> None:
        self.scripts.pop(sequence, None)

    def focus_set(self) -> None:
        self.focused = True


class Event:
    """Событие мыши для проверок взаимодействия."""

    def __init__(self, x: float = 0.0, y: float = 0.0, keysym: str = "") -> None:
        self.x = x
        self.y = y
        self.keysym = keysym


@pytest.fixture()
def profile():
    """Простой профиль: три пика на гладком фоне (диапазон 2θ 10…50°)."""
    x = [10.0 + 0.02 * i for i in range(2001)]
    y = []
    for value in x:
        height = 100.0
        for center in (20.0, 30.0, 40.0):
            height += 500.0 * pow(2.718281828, -((value - center) ** 2) / 0.05)
        y.append(height)
    return x, y


# ---------------------------------------------------------------------------
# Фон: интерполяция
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("kind", ["linear", "pchip", "cubic"])
def test_interpolation_passes_through_anchors(profile, kind):
    """В опорной точке сплайн даёт ровно заданную интенсивность."""
    x, _y = profile
    anchors = [
        {"two_theta_deg": 12.0, "intensity": 40.0},
        {"two_theta_deg": 25.0, "intensity": 70.0},
        {"two_theta_deg": 38.0, "intensity": 55.0},
    ]
    curve = background_curve(x, anchors, kind, "clamp")
    assert len(curve) == len(x)
    for anchor in anchors:
        index = min(range(len(x)), key=lambda i: abs(x[i] - anchor["two_theta_deg"]))
        assert curve[index] == pytest.approx(anchor["intensity"], abs=1e-9)


def test_linear_interpolation_is_straight_between_anchors(profile):
    """Между опорами линейный сплайн — прямая."""
    x, _y = profile
    anchors = [
        {"two_theta_deg": 12.0, "intensity": 40.0},
        {"two_theta_deg": 22.0, "intensity": 60.0},
    ]
    curve = background_curve(x, anchors, "linear", "clamp")
    middle = min(range(len(x)), key=lambda i: abs(x[i] - 17.0))
    assert curve[middle] == pytest.approx(50.0, abs=1e-9)


def test_cubic_differs_from_linear_between_anchors(profile):
    """Кубический сплайн изгибается — отличие от линейного заметно."""
    x, _y = profile
    anchors = [
        {"two_theta_deg": 12.0, "intensity": 40.0},
        {"two_theta_deg": 22.0, "intensity": 60.0},
        {"two_theta_deg": 32.0, "intensity": 50.0},
    ]
    linear = background_curve(x, anchors, "linear", "clamp")
    cubic = background_curve(x, anchors, "cubic", "clamp")
    assert max(abs(a - b) for a, b in zip(linear, cubic)) > 1.0


def test_boundary_clamp_and_extrapolate(profile):
    """На границах: clamp держит крайнее значение, extrapolate продолжает."""
    x, _y = profile
    anchors = [
        {"two_theta_deg": 20.0, "intensity": 100.0},
        {"two_theta_deg": 30.0, "intensity": 200.0},
    ]
    clamped = background_curve(x, anchors, "linear", "clamp")
    extrapolated = background_curve(x, anchors, "linear", "extrapolate")
    first = min(range(len(x)), key=lambda i: abs(x[i] - x[0]))
    last = len(x) - 1
    assert clamped[first] == pytest.approx(100.0)
    assert clamped[last] == pytest.approx(200.0)
    # extrapolate продолжает наклон: значение уходит за крайнее
    assert extrapolated[first] < 100.0
    assert extrapolated[last] > 200.0


# ---------------------------------------------------------------------------
# Фон: редактор
# ---------------------------------------------------------------------------

def test_compute_gives_vector_of_profile_length(profile):
    """Фон считается на всей сетке профиля."""
    x, y = profile
    editor = BackgroundEditor(FakeView(x, y))
    editor.set_profile(x, y)
    editor.set_anchors([{"two_theta_deg": 12.0, "intensity": 40.0},
                         {"two_theta_deg": 35.0, "intensity": 60.0}])
    curve = editor.compute()
    assert len(curve) == len(x)
    assert all(isinstance(value, float) for value in curve)


def test_add_move_and_remove_anchor(profile):
    """Опорные точки добавляются, переносятся и удаляются."""
    x, y = profile
    editor = BackgroundEditor(FakeView(x, y))
    editor.set_profile(x, y)
    editor.add_anchor(20.0, 10.0)
    editor.add_anchor(30.0, 20.0)
    anchors = editor.anchors()
    assert len(anchors) == 2
    assert anchors[0]["two_theta_deg"] == 20.0
    editor.move_anchor(0, 22.0, 33.0)
    anchors = editor.anchors()
    assert anchors[0]["two_theta_deg"] == 22.0
    assert anchors[0]["intensity"] == 33.0
    editor.remove_anchor(0)
    assert len(editor.anchors()) == 1
    assert editor.anchors()[0]["two_theta_deg"] == 30.0


def test_undo_and_redo_restore_anchors_and_background(profile):
    """Отмена возвращает точки и пересчитанный фон, повтор — снова меняет."""
    x, y = profile
    editor = BackgroundEditor(FakeView(x, y))
    editor.set_profile(x, y)
    editor.add_anchor(20.0, 10.0)
    editor.add_anchor(30.0, 20.0)
    curve_before = editor.compute()
    assert editor.can_undo() is True
    editor.undo()
    assert len(editor.anchors()) == 1
    assert editor.compute() != curve_before
    assert editor.can_redo() is True
    editor.redo()
    assert len(editor.anchors()) == 2
    assert editor.compute() == pytest.approx(curve_before)


def test_undo_restores_background_after_move(profile):
    """Отмена переноса возвращает и точку, и форму фона."""
    x, y = profile
    editor = BackgroundEditor(FakeView(x, y))
    editor.set_profile(x, y)
    editor.add_anchor(20.0, 10.0)
    editor.add_anchor(30.0, 20.0)
    before = editor.compute()
    editor.move_anchor(0, 25.0, 90.0)
    assert editor.compute() != before
    editor.undo()
    assert editor.anchors()[0]["two_theta_deg"] == 20.0
    assert editor.compute() == pytest.approx(before)


def test_set_spline_changes_curve_and_is_undoable(profile):
    """Смена вида сплайна меняет фон и отменяется."""
    x, y = profile
    editor = BackgroundEditor(FakeView(x, y))
    editor.set_profile(x, y)
    editor.set_anchors([{"two_theta_deg": 12.0, "intensity": 40.0},
                         {"two_theta_deg": 25.0, "intensity": 70.0},
                         {"two_theta_deg": 38.0, "intensity": 55.0}])
    editor.set_spline("linear", "clamp")
    linear = editor.compute()
    assert editor.spline() == ("linear", "clamp")
    editor.set_spline("pchip", "extrapolate")
    assert editor.spline() == ("pchip", "extrapolate")
    assert editor.compute() != linear
    editor.undo()
    assert editor.spline() == ("linear", "clamp")


def test_clear_removes_all_anchors(profile):
    """Очистка убирает все опорные точки."""
    x, y = profile
    editor = BackgroundEditor(FakeView(x, y))
    editor.set_profile(x, y)
    editor.add_anchor(20.0, 10.0)
    editor.add_anchor(30.0, 20.0)
    editor.clear()
    assert editor.anchors() == []
    assert editor.compute() == [0.0] * len(x)


def test_unknown_spline_is_rejected(profile):
    """Неизвестный вид сплайна — понятная ошибка."""
    x, y = profile
    editor = BackgroundEditor(FakeView(x, y))
    with pytest.raises(ValueError):
        editor.set_spline("spline", "clamp")
    with pytest.raises(ValueError):
        editor.set_spline("linear", "periodic")


def test_click_adds_anchor_and_drag_moves_it(profile):
    """Щелчок добавляет опорную точку, перетаскивание её переносит."""
    x, y = profile
    view = FakeView(x, y)
    editor = BackgroundEditor(view)
    editor.set_profile(x, y)
    editor.bind()
    px = view.data_to_canvas_x(25.0)
    editor._on_press(Event(px, 120.0))
    assert len(editor.anchors()) == 1
    anchor = editor.anchors()[0]
    assert anchor["two_theta_deg"] == pytest.approx(25.0, abs=0.2)
    # тянем маркер вправо и вниз (по экрану вниз — интенсивность меньше)
    editor._on_drag(Event(view.data_to_canvas_x(30.0), 180.0))
    editor._on_release(Event(view.data_to_canvas_x(30.0), 180.0))
    moved = editor.anchors()[0]
    assert moved["two_theta_deg"] == pytest.approx(30.0, abs=0.2)
    assert moved["intensity"] < anchor["intensity"]
    assert moved["intensity"] == pytest.approx(view.canvas_to_data_y(180.0))


def test_right_click_removes_hovered_anchor(profile):
    """Правая кнопка удаляет опорную точку под курсором."""
    x, y = profile
    view = FakeView(x, y)
    editor = BackgroundEditor(view)
    editor.set_profile(x, y)
    editor.add_anchor(25.0, 100.0)
    editor.bind()
    px = view.data_to_canvas_x(25.0)
    py = view.data_to_canvas_y(100.0)
    editor._on_motion(Event(px, py))
    editor._on_right_click(Event(px, py))
    assert editor.anchors() == []


def test_delete_key_removes_hovered_anchor(profile):
    """Delete удаляет наведённую опорную точку."""
    x, y = profile
    view = FakeView(x, y)
    editor = BackgroundEditor(view)
    editor.set_profile(x, y)
    editor.add_anchor(25.0, 100.0)
    editor.bind()
    px = view.data_to_canvas_x(25.0)
    py = view.data_to_canvas_y(100.0)
    editor._on_motion(Event(px, py))
    editor._on_key(Event(px, py, keysym="Delete"))
    assert editor.anchors() == []


# ---------------------------------------------------------------------------
# Пики
# ---------------------------------------------------------------------------

def test_add_peak_creates_manual_peak(profile):
    """Новый пик помечается как ручной."""
    x, y = profile
    editor = PeakEditor(FakeView(x, y))
    editor.set_profile(x, y, [])
    peak = editor.add_peak(30.0)
    assert peak["two_theta_deg"] == pytest.approx(30.0)
    assert peak["source"] == "manual"
    assert peak["fwhm_source"] == "manual"
    assert peak["fwhm_deg"] > 0
    assert len(editor.peaks()) == 1


def test_detected_peaks_keep_their_source(profile):
    """Автоматически найденные пики остаются detected."""
    x, y = profile
    editor = PeakEditor(FakeView(x, y))
    detected = [{"two_theta_deg": 20.0, "intensity": 600.0, "fwhm_deg": 0.2,
                 "source": "detected", "fwhm_source": "detected"}]
    editor.set_profile(x, y, detected)
    assert editor.peaks()[0]["source"] == "detected"
    assert editor.peaks()[0]["fwhm_source"] == "detected"


def test_update_peak_marks_manual_source(profile):
    """Правка пика переводит его в ручные."""
    x, y = profile
    editor = PeakEditor(FakeView(x, y))
    editor.set_profile(x, y, [{"two_theta_deg": 20.0, "intensity": 600.0,
                                "fwhm_deg": 0.2, "source": "detected",
                                "fwhm_source": "detected"}])
    editor.update_peak(0, intensity=123.0)
    peak = editor.peaks()[0]
    assert peak["intensity"] == 123.0
    assert peak["source"] == "manual"


def test_set_fwhm_is_positive_and_symmetric(profile):
    """FWHM задаётся положительным и симметрично расширяет пик."""
    x, y = profile
    view = FakeView(x, y)
    editor = PeakEditor(view)
    editor.set_profile(x, y, [])
    peak = editor.add_peak(30.0)
    editor.set_fwhm(0, 0.4)
    assert editor.peaks()[0]["fwhm_deg"] == pytest.approx(0.4)
    # метки ширины симметричны относительно центра
    center = editor.peaks()[0]["two_theta_deg"]
    half = editor.peaks()[0]["fwhm_deg"] / 2.0
    left = view.data_to_canvas_x(center - half)
    right = view.data_to_canvas_x(center + half)
    center_px = view.data_to_canvas_x(center)
    assert center_px - left == pytest.approx(right - center_px, abs=1e-6)
    # отрицательная ширина не принимается
    editor.set_fwhm(0, -1.0)
    assert editor.peaks()[0]["fwhm_deg"] > 0


def test_width_marker_drag_changes_fwhm(profile):
    """Перетаскивание метки ширины меняет FWHM симметрично."""
    x, y = profile
    view = FakeView(x, y)
    editor = PeakEditor(view)
    editor.set_profile(x, y, [])
    editor.add_peak(30.0)
    editor.set_fwhm(0, 0.2)
    peak = editor.peaks()[0]
    marker_x = view.data_to_canvas_x(peak["two_theta_deg"] + 0.1)
    marker_y = view.data_to_canvas_y(0.5 * peak["intensity"])
    editor.bind()
    editor._on_press(Event(marker_x, marker_y))
    editor._on_drag(Event(view.data_to_canvas_x(30.0 + 0.3), marker_y))
    editor._on_release(Event(view.data_to_canvas_x(30.0 + 0.3), marker_y))
    assert editor.peaks()[0]["fwhm_deg"] == pytest.approx(0.6, rel=1e-3)
    assert editor.peaks()[0]["fwhm_deg"] > 0
    assert editor.peaks()[0]["fwhm_source"] == "manual"


def test_click_adds_peak_and_right_click_removes(profile):
    """Щелчок добавляет пик, правая кнопка удаляет его."""
    x, y = profile
    view = FakeView(x, y)
    editor = PeakEditor(view)
    editor.set_profile(x, y, [])
    editor.bind()
    editor._on_press(Event(view.data_to_canvas_x(35.0), 120.0))
    assert len(editor.peaks()) == 1
    peak = editor.peaks()[0]
    marker_x = view.data_to_canvas_x(peak["two_theta_deg"])
    marker_y = view.data_to_canvas_y(peak["intensity"])
    editor._on_motion(Event(marker_x, marker_y))
    editor._on_right_click(Event(marker_x, marker_y))
    assert editor.peaks() == []


def test_undo_and_redo_for_peaks(profile):
    """Отмена и повтор для пиков."""
    x, y = profile
    editor = PeakEditor(FakeView(x, y))
    editor.set_profile(x, y, [])
    editor.add_peak(20.0)
    editor.add_peak(30.0)
    assert len(editor.peaks()) == 2
    editor.undo()
    assert len(editor.peaks()) == 1
    assert editor.can_redo() is True
    editor.redo()
    assert len(editor.peaks()) == 2
    editor.update_peak(0, fwhm_deg=0.5)
    assert editor.peaks()[0]["fwhm_deg"] == pytest.approx(0.5)
    editor.undo()
    assert editor.peaks()[0]["fwhm_deg"] != pytest.approx(0.5)


def test_remove_peak(profile):
    """Пик удаляется по номеру."""
    x, y = profile
    editor = PeakEditor(FakeView(x, y))
    editor.set_profile(x, y, [])
    editor.add_peak(20.0)
    editor.add_peak(30.0)
    editor.remove_peak(0)
    assert len(editor.peaks()) == 1
    assert editor.peaks()[0]["two_theta_deg"] == pytest.approx(30.0)
    with pytest.raises(IndexError):
        editor.remove_peak(5)


def test_peaks_returns_copy(profile):
    """Список пиков — копия: правка выданного списка не меняет редактор."""
    x, y = profile
    editor = PeakEditor(FakeView(x, y))
    editor.set_profile(x, y, [])
    editor.add_peak(20.0)
    copy = editor.peaks()
    copy[0]["intensity"] = -1.0
    assert editor.peaks()[0]["intensity"] != -1.0
