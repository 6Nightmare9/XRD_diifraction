"""Тесты эталонного читателя .mdi (legacy_mdi/mdi_reference.py).

Тесты фиксируют поведение читателя: одновременно они служат спецификацией
для последующего порта на C++.

Запуск:
    .venv/bin/python -m pytest legacy_mdi/test_mdi.py -v
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from legacy_mdi.mdi_reference import (  # noqa: E402
    TAIL_MARKER_TEXT,
    WAVELENGTH_SOURCE_HEADER,
    MdiError,
    parse_mdi,
    read_mdi,
)
from legacy_mdi.make_mdi import (  # noqa: E402
    DEFAULT_SEED,
    build_sample,
    format_header,
    write_mdi,
)

EXAMPLES = HERE / "examples"
EXAMPLE_MDI = EXAMPLES / "SrW_N5_synthetic.mdi"
EXAMPLE_TRUTH = EXAMPLES / "SrW_N5_synthetic_truth.json"


def _header(n_points: int = 10, start: float = 5.0, step: float = 0.5,
            end: float | None = None, sample: str = "Test") -> list[str]:
    if end is None:
        end = start + (n_points - 1) * step
    return format_header(
        sample=sample,
        start_deg=start,
        end_deg=end,
        step_deg=step,
        n_points=n_points,
    )


def _text(header: list[str], body: list[str], tail: bool = True) -> str:
    lines = list(header) + list(body)
    if tail:
        lines.append(TAIL_MARKER_TEXT)
    return "\n".join(lines) + "\n"


def _valid_text(n_points: int = 10) -> str:
    body = [f"{100.0 + i:.1f}" for i in range(n_points)]
    return _text(_header(n_points=n_points), body)


# --- round-trip ----------------------------------------------------------------

def test_round_trip_axis_and_intensity(tmp_path):
    """Сгенерировали -> прочитали: ось совпадает до 1e-9, интенсивности до 1e-6."""
    two_theta, observed, header, _meta = build_sample(seed=DEFAULT_SEED)
    path = write_mdi(tmp_path / "synthetic.mdi", observed, header)

    profile = read_mdi(path)

    assert profile.n_points == 4501
    assert profile.declared_n_points == 4501
    assert profile.two_theta_deg.size == 4501
    assert float(np.max(np.abs(profile.two_theta_deg - two_theta))) <= 1e-9
    assert float(np.max(np.abs(profile.intensity - observed))) <= 1e-6


def test_axis_reconstructed_from_header():
    profile = parse_mdi(_valid_text())
    assert profile.two_theta_start_deg == pytest.approx(5.0)
    assert profile.two_theta_end_deg == pytest.approx(9.5)
    assert profile.step_deg == pytest.approx(0.5)
    assert profile.two_theta_deg[0] == pytest.approx(5.0)
    assert profile.two_theta_deg[-1] == pytest.approx(9.5)
    assert np.allclose(np.diff(profile.two_theta_deg), 0.5)


def test_read_and_parse_agree(tmp_path):
    path = tmp_path / "x.mdi"
    path.write_text(_valid_text(), encoding="utf-8")
    from_file = read_mdi(path)
    from_text = parse_mdi(path.read_text(encoding="utf-8"))
    assert np.array_equal(from_file.two_theta_deg, from_text.two_theta_deg)
    assert np.array_equal(from_file.intensity, from_text.intensity)
    assert from_file.tail == from_text.tail


# --- хвост файла ----------------------------------------------------------------

def test_tail_is_recognized_and_not_data():
    profile = parse_mdi(_valid_text(n_points=10))
    assert profile.tail == [TAIL_MARKER_TEXT]
    assert profile.n_points == 10
    assert profile.intensity.size == 10
    assert profile.intensity[-1] == pytest.approx(109.0)


def test_tail_without_marker_is_empty():
    profile = parse_mdi(_valid_text(n_points=10), )
    assert profile.tail == [TAIL_MARKER_TEXT]
    without = parse_mdi(_text(_header(n_points=10),
                               [f"{100.0 + i:.1f}" for i in range(10)], tail=False))
    assert without.tail == []
    assert without.n_points == 10


def test_tail_keeps_all_lines_after_marker():
    body = [f"{100.0 + i:.1f}" for i in range(10)] + ["-1 0 0", "0 0 0", "-1 0 0"]
    profile = parse_mdi(_text(_header(n_points=10), body, tail=False))
    assert len(profile.tail) == 3
    assert profile.tail[-1] == TAIL_MARKER_TEXT
    assert profile.n_points == 10


# --- длина волны и источник -----------------------------------------------------

def test_wavelength_parsed_from_header():
    """Строка "cu 1.54184" -> wavelength_A = 1.54184, источник "из заголовка"."""
    profile = parse_mdi(_valid_text())
    assert profile.wavelength_A == pytest.approx(1.54184)
    assert profile.wavelength_source == WAVELENGTH_SOURCE_HEADER
    assert profile.anode == "cu"


def test_wavelength_absent_stays_none():
    header = [line for line in _header() if not line.startswith("Anode")]
    profile = parse_mdi(_text(header, [f"{100.0 + i:.1f}" for i in range(10)]))
    assert profile.wavelength_A is None
    assert profile.wavelength_source is None
    assert any("длина волны" in warning for warning in profile.warnings)


def test_bare_anode_line_without_key():
    """Строка "cu 1.54184" без ключа тоже читается."""
    header = [line for line in _header() if not line.startswith("Anode")]
    header.append("cu 1.54184")
    profile = parse_mdi(_text(header, [f"{100.0 + i:.1f}" for i in range(10)]))
    assert profile.wavelength_A == pytest.approx(1.54184)
    assert profile.wavelength_source == WAVELENGTH_SOURCE_HEADER
    assert profile.anode == "cu"


# --- признак монохроматора --------------------------------------------------------

def test_monochromator_is_separate_flag():
    """Monochromator: ON — отдельный признак, он НЕ определяет состав спектра."""
    profile = parse_mdi(_valid_text())
    assert profile.monochromator is True
    assert any("НЕ означает" in warning for warning in profile.warnings)
    assert any("единственная линия" in warning for warning in profile.warnings)


def test_monochromator_off_and_absent():
    header = [line for line in _header() if not line.startswith("Monochromator")]
    profile = parse_mdi(_text(header, [f"{100.0 + i:.1f}" for i in range(10)]))
    assert profile.monochromator is None

    header_off = [line.replace("Monochromator: ON", "Monochromator: OFF")
                  for line in _header()]
    profile_off = parse_mdi(_text(header_off, [f"{100.0 + i:.1f}" for i in range(10)]))
    assert profile_off.monochromator is False


# --- sigma и веса -------------------------------------------------------------------

def test_sigma_and_weights_are_none():
    """В формате .mdi нет ни sigma, ни весов: это None, а не догадка."""
    profile = parse_mdi(_valid_text())
    assert profile.sigma is None
    assert profile.weights is None
    summary = profile.summary()
    assert summary["sigma"] is None
    assert summary["веса"] is None

# --- битые и несогласованные файлы ------------------------------------------------

def test_broken_body_line_raises_clear_error():
    header = _header(n_points=10)
    body = [f"{100.0 + i:.1f}" for i in range(10)]
    body[3] = "oops"
    with pytest.raises(MdiError) as excinfo:
        parse_mdi(_text(header, body), source_path="broken.mdi")
    message = str(excinfo.value)
    assert "строка" in message
    assert "oops" in message
    assert "интенсивность" in message


def test_broken_file_without_body_raises():
    text = "\n".join(_header(n_points=10)) + "\n"
    with pytest.raises(MdiError) as excinfo:
        parse_mdi(text, source_path="empty.mdi")
    assert "не найдено ни одной интенсивности" in str(excinfo.value)


def test_missing_file_raises():
    with pytest.raises(MdiError) as excinfo:
        read_mdi(HERE / "нет-такого-файла.mdi")
    assert "не удалось прочитать файл" in str(excinfo.value)


def test_fewer_points_than_declared_raises():
    header = _header(n_points=10)
    body = [f"{100.0 + i:.1f}" for i in range(6)]
    with pytest.raises(MdiError) as excinfo:
        parse_mdi(_text(header, body, tail=False), source_path="short.mdi")
    message = str(excinfo.value)
    assert "в теле 6 интенсивностей" in message
    assert "заявлено 10" in message


def test_tail_inside_body_raises():
    header = _header(n_points=10)
    body = ["100.0"] * 4 + [TAIL_MARKER_TEXT] + ["101.0"] * 6
    with pytest.raises(MdiError) as excinfo:
        parse_mdi(_text(header, body, tail=False), source_path="cut.mdi")
    message = str(excinfo.value)
    assert "маркер хвоста" in message
    assert "обрезан" in message


def test_more_points_than_declared_raises():
    header = _header(n_points=10)
    body = [f"{100.0 + i:.1f}" for i in range(12)]
    with pytest.raises(MdiError) as excinfo:
        parse_mdi(_text(header, body), source_path="extra.mdi")
    assert "лишние точки" in str(excinfo.value)


def test_missing_axis_header_raises():
    header = ["File format: STOE .mdi", "Sample: Test"]
    body = [f"{100.0 + i:.1f}" for i in range(10)]
    with pytest.raises(MdiError) as excinfo:
        parse_mdi(_text(header, body), source_path="noaxis.mdi")
    assert "диапазон" in str(excinfo.value)


def test_inconsistent_range_and_points_raises():
    header = _header(n_points=11, start=5.0, step=0.5, end=15.0)
    body = [f"{100.0 + i:.1f}" for i in range(11)]
    with pytest.raises(MdiError) as excinfo:
        parse_mdi(_text(header, body), source_path="bad.mdi")
    message = str(excinfo.value)
    assert "несогласован" in message
    assert "21" in message


# --- разбор заголовка ---------------------------------------------------------------

def test_canonical_header_fully_recognized():
    profile = parse_mdi(_valid_text())
    assert profile.unrecognized_header_lines == []
    assert profile.header_fields["two_theta_range"].startswith("Two theta range")
    assert profile.header_fields["two_theta_step"].startswith("Two theta step")
    assert profile.header_fields["n_points"].startswith("Number of points")
    assert profile.header_fields["anode"].startswith("Anode")
    assert profile.header_fields["monochromator"].startswith("Monochromator")
    assert profile.file_format == "STOE .mdi"
    assert profile.sample_name == "Test"


def test_unknown_header_line_is_kept_as_unrecognized():
    header = _header() + ["Operator: Иванов", "Comment: повторный замер"]
    profile = parse_mdi(_text(header, [f"{100.0 + i:.1f}" for i in range(10)]))
    assert "Operator: Иванов" in profile.unrecognized_header_lines
    assert "Comment: повторный замер" in profile.unrecognized_header_lines
    assert profile.n_points == 10


def test_header_lines_are_preserved():
    profile = parse_mdi(_valid_text())
    assert "File format: STOE .mdi" in profile.header
    assert len(profile.header) == 8


# --- эталонный пример ---------------------------------------------------------------

def test_example_matches_json_truth():
    truth = json.loads(EXAMPLE_TRUTH.read_text(encoding="utf-8"))
    meta = truth["meta"]
    profile = read_mdi(EXAMPLE_MDI)

    axis = np.asarray(truth["two_theta_deg"], dtype=float)
    data = np.asarray(truth["intensity"], dtype=float)

    assert profile.n_points == meta["declared_n_points"] == 4501
    assert float(np.max(np.abs(profile.two_theta_deg - axis))) <= 1e-9
    assert float(np.max(np.abs(profile.intensity - data))) <= 1e-6
    assert profile.tail == meta["tail"]
    assert profile.wavelength_A == pytest.approx(meta["wavelength_A"])
    assert profile.anode == meta["anode"]
    assert profile.monochromator is meta["monochromator"]
    assert profile.unrecognized_header_lines == []


def test_example_file_layout():
    lines = EXAMPLE_MDI.read_text(encoding="utf-8").splitlines()
    assert lines[0].startswith("File format:")
    assert lines[-1] == TAIL_MARKER_TEXT
    assert len(lines) == 8 + 4501 + 1


def test_generator_is_deterministic():
    first = build_sample(seed=1234)
    second = build_sample(seed=1234)
    assert np.array_equal(first[1], second[1])
    assert np.array_equal(first[0], second[0])
