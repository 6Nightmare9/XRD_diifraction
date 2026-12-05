"""Чтение и проверка входных данных."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from xrdtoolkit.io_profiles import (
    ProfileError,
    crop_profile,
    describe_grid,
    grid_is_uniform,
    read_profile,
    read_xrdml_profile,
    validate_profile,
    write_profile_csv,
)


def _write(tmp_path: Path, name: str, text: str) -> Path:
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def test_read_two_column_xy(tmp_path):
    rows = "".join(f"{10 + i * 0.1} {100 + i}\n" for i in range(20))
    path = _write(tmp_path, "a.xy", "# header\n" + rows)
    data = read_profile(path)
    assert data["x"][0] == 10.0
    assert data["y"][0] == 100.0
    assert data["sigma"] is None


def test_read_three_column_with_sigma(tmp_path):
    rows = "".join(f"{10 + i * 0.1} {100 + i} {10 + 0.1 * i}\n" for i in range(20))
    path = _write(tmp_path, "b.dat", rows)
    data = read_profile(path)
    assert data["has_sigma"] is True
    assert data["sigma"][0] == 10.0
    assert data["sigma"][-1] == pytest.approx(11.9)


def test_read_csv_comma(tmp_path):
    rows = "".join(f"{10 + i * 0.1},{100 + i}\n" for i in range(20))
    path = _write(tmp_path, "c.csv", rows)
    data = read_profile(path)
    assert len(data["x"]) == 20


def test_nan_value_is_rejected(tmp_path):
    path = _write(tmp_path, "nan.xy", "".join(f"{10 + i * 0.1} {100}\n" for i in range(20)))
    text = path.read_text().replace("11.9 100", "11.9 nan")
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ProfileError, match="нечислов"):
        read_profile(path)


def test_duplicate_angles_are_rejected(tmp_path):
    rows = [f"{10 + i * 0.1} {100}" for i in range(20)]
    rows[10] = rows[9]
    path = _write(tmp_path, "dup.xy", "\n".join(rows) + "\n")
    with pytest.raises(ProfileError, match="строго возрастать"):
        read_profile(path)


def test_unsorted_angles_are_rejected(tmp_path):
    rows = [f"{10 + i * 0.1} {100}" for i in range(20)]
    rows[5], rows[6] = rows[6], rows[5]
    path = _write(tmp_path, "unsorted.xy", "\n".join(rows) + "\n")
    with pytest.raises(ProfileError, match="строго возрастать"):
        read_profile(path)


def test_too_few_points_after_crop(tmp_path):
    rows = [f"{10 + i * 0.1} {100}" for i in range(100)]
    path = _write(tmp_path, "long.xy", "\n".join(rows) + "\n")
    x, y, sigma = crop_profile(
        np.array([float(r.split()[0]) for r in rows]),
        np.array([float(r.split()[1]) for r in rows]),
        None, 10.0, 10.5, min_points=5,
    )
    assert x.size < 10
    with pytest.raises(ProfileError, match="осталось"):
        crop_profile(
            np.array([float(r.split()[0]) for r in rows]),
            np.array([float(r.split()[1]) for r in rows]),
            None, 10.0, 10.5, min_points=50,
        )


def test_xrdml_adapter(tmp_path):
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<xrdMeasurements xmlns="http://www.xrdml.com/XRDMeasurement/1.5">
  <xrdMeasurement>
    <scanPoints>
      <positions axis="2Theta" unit="deg">""".replace('"', '"') + "\n"
    points = "\n".join(f'          <position>{10 + i * 0.1:.4f}</position>' for i in range(30))
    counts = "\n".join(f'          <count>{100 + i}</count>' for i in range(30))
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<xrdMeasurements xmlns="http://www.xrdml.com/XRDMeasurement/1.5">
  <xrdMeasurement>
    <scanPoints>
      <positions axis="2Theta" unit="deg">
{points}
      </positions>
      <counts>
{counts}
      </counts>
    </scanPoints>
  </xrdMeasurement>
</xrdMeasurements>
"""
    path = _write(tmp_path, "m.xrdml", xml)
    data = read_xrdml_profile(path)
    assert data["x"].size == 30
    assert data["y"][0] == 100.0


def test_read_mdi_profile_restores_axis(tmp_path):
    """Файл .mdi: ось 2θ восстанавливается из заголовка, σ нет."""
    from xrdtoolkit.io_profiles import read_mdi_header

    header = ("File format: STOE .mdi\n"
              "Sample: SrW N5\n"
              "Two theta range: 10.000 12.000 deg\n"
              "Two theta step: 0.010 deg\n"
              "Number of points: 201\n"
              "Anode: cu 1.54184\n"
              "Monochromator: ON\n")
    body = "".join(f"{100.0 + i}\n" for i in range(201))
    path = _write(tmp_path, "c.mdi", header + body + "-1 0 0\n")
    data = read_profile(path)
    assert data["x"].size == 201
    assert data["x"][0] == pytest.approx(10.0)
    assert data["x"][-1] == pytest.approx(12.0)
    assert data["sigma"] is None
    assert data["meta"]["wavelength_A"] == pytest.approx(1.54184)
    assert data["meta"]["monochromator"] is True
    head = read_mdi_header(path)
    assert head["wavelength_A"] == pytest.approx(1.54184)
    assert head["sample"] == "SrW N5"


def test_mdi_example_matches_reference_reader():
    """Читатель .mdi в пакете совпадает с эталонным (legacy_mdi)."""
    example = Path(__file__).resolve().parents[1] / "legacy_mdi/examples/SrW_N5_synthetic.mdi"
    if not example.exists():
        pytest.skip("нет эталонного файла .mdi")
    from xrdtoolkit.io_profiles import read_mdi_profile

    data = read_mdi_profile(example)
    assert data["x"].size == 4501
    assert data["meta"]["wavelength_A"] == pytest.approx(1.54184)
    assert data["meta"]["monochromator"] is True
    try:
        from legacy_mdi.mdi_reference import read_mdi
    except ImportError:  # pragma: no cover - эталонный пакет не в поставке
        pytest.skip("эталонный читатель legacy_mdi недоступен")
    reference = read_mdi(str(example))
    assert float(np.max(np.abs(data["x"] - reference.two_theta_deg))) == 0.0
    assert float(np.max(np.abs(data["y"] - reference.intensity))) == 0.0


def test_grid_uniformity_and_description():
    x = np.linspace(10, 20, 101)
    assert grid_is_uniform(x)
    assert not grid_is_uniform(np.array([10.0, 10.1, 10.25, 10.3]))
    info = describe_grid(x)
    assert info["n_points"] == 101
    assert info["uniform"] is True


def test_write_profile_csv_roundtrip(tmp_path):
    x = np.linspace(10, 11, 5)
    y = np.array([1.0, 2, 3, 4, 5])
    path = write_profile_csv(tmp_path / "p.csv", x, y, extra_columns={"background": y * 0})
    text = path.read_text(encoding="utf-8").splitlines()
    assert text[0] == "two_theta_deg,intensity_raw,background"
    assert len(text) == 6
