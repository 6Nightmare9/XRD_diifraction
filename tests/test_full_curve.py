'''Проверка полной кривой в командной строке ядра: порядок обработки, оба
остатка и локальный RMSE.

Тест работает с исполняемым файлом ядра (build/core/xrd-core). Если ядро не
собрано, тест пропускается: набор Python-проверок не должен зависеть от
состояния сборки C++.
'''

from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path

import pytest

from tests.conftest import ROOT

CORE_BINARY = ROOT / "build" / "core" / "xrd-core"

pytestmark = pytest.mark.skipif(
    not CORE_BINARY.exists(),
    reason="ядро не собрано: нужен build/core/xrd-core",
)


def _pseudo_voigt(x: float, center: float, fwhm: float, mixing: float = 0.5) -> float:
    width = max(fwhm, 1e-9)
    eta = min(max(mixing, 0.0), 1.0)
    sigma = width / 2.3548200450309493
    gauss = math.exp(-0.5 * ((x - center) / sigma) ** 2) / (
        sigma * math.sqrt(2.0 * math.pi)
    )
    half = 0.5 * width
    lorentz = half / (math.pi * ((x - center) ** 2 + half * half))
    return (1.0 - eta) * gauss + eta * lorentz


def _write_profile(path: Path, peaks: list, background: float = 40.0) -> Path:
    rows = []
    for index in range(5001):
        x = 10.0 + 0.01 * index
        y = background
        for peak in peaks:
            y += peak["area"] * _pseudo_voigt(x, peak["two_theta"], peak["fwhm"])
        rows.append(f"{x:.6f} {y:.6f}")
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return path


def _run_curve(profile: Path, out: Path, *extra: str) -> dict:
    command = [
        str(CORE_BINARY), "curve",
        "--input", str(profile),
        "--out", str(out),
    ]
    command.extend(extra)
    completed = subprocess.run(command, capture_output=True, text=True)
    assert completed.returncode == 0, completed.stderr
    with out.open(encoding="utf-8") as stream:
        return json.load(stream)


def test_curve_command_reports_full_order(tmp_path):
    profile = _write_profile(
        tmp_path / "profile.txt",
        [{"two_theta": 25.0, "area": 300.0, "fwhm": 0.2},
         {"two_theta": 40.0, "area": 150.0, "fwhm": 0.2}],
    )
    report = _run_curve(profile, tmp_path / "curve.json", "--mode", "empirical")

    assert report["mode"] == "empirical"
    for key in ("raw", "background", "corrected", "smoothed", "fit",
                "residual_smooth", "residual_raw", "mask", "segments"):
        assert key in report, key
    raw = report["raw"]
    background = report["background"]
    corrected = report["corrected"]
    smoothed = report["smoothed"]
    fit = report["fit"]
    residual_raw = report["residual_raw"]
    residual_smooth = report["residual_smooth"]
    assert len(raw) == len(background) == len(corrected) == len(smoothed) == len(fit)

    # Порядок: I_corr = I_raw − B, остатки считаются по той же сетке.
    for index in range(len(raw)):
        assert corrected[index] == pytest.approx(raw[index] - background[index], abs=1e-9)
        assert residual_raw[index] == pytest.approx(
            raw[index] - (background[index] + fit[index]), abs=1e-9
        )
        assert residual_smooth[index] == pytest.approx(
            smoothed[index] - fit[index], abs=1e-9
        )

    # Найденные пики: центр, высота, ширина, площадь и источник параметров.
    assert len(report["peaks"]) >= 2
    for peak in report["peaks"]:
        assert "two_theta_deg" in peak
        assert "height" in peak
        assert "fwhm_deg" in peak
        assert "area" in peak
        assert peak["source"] == "detected"


def test_curve_command_without_smoothing_uses_corrected_signal(tmp_path):
    profile = _write_profile(
        tmp_path / "profile.txt",
        [{"two_theta": 25.0, "area": 300.0, "fwhm": 0.2}],
    )
    report = _run_curve(
        profile, tmp_path / "curve.json", "--mode", "empirical", "--no-smooth"
    )
    assert report["smooth"]["applied"] is False
    assert report["smooth"]["window_points_used"] == 0
    for index in range(len(report["raw"])):
        assert report["smoothed"][index] == pytest.approx(
            report["corrected"][index], abs=0.0
        )


def test_curve_command_reports_quality_over_whole_range(tmp_path):
    profile = _write_profile(
        tmp_path / "profile.txt",
        [{"two_theta": 25.0, "area": 300.0, "fwhm": 0.2}],
    )
    report = _run_curve(profile, tmp_path / "curve.json", "--mode", "empirical")
    quality = report["quality_raw"]
    assert quality["n_points"] == len(report["raw"])
    assert quality["Rp"] >= 0.0
    assert quality["RMSE"] >= 0.0
    assert "mean_bias" in quality
    assert quality["weights_scheme"]
    # Без столбца σ статистический χ² недоступен, и причина объяснена.
    assert quality["chi2"] is None
    assert quality["chi2_reason"]
    # Локальный RMSE по скользящему окну и интервалы с наибольшим остатком.
    assert quality["local_windows"]
    assert quality["worst_intervals"]
    for window in quality["local_windows"]:
        assert window["to_deg"] > window["from_deg"]
        assert window["rmse"] >= 0.0


def test_curve_command_csv_contains_all_arrays(tmp_path):
    profile = _write_profile(
        tmp_path / "profile.txt",
        [{"two_theta": 25.0, "area": 300.0, "fwhm": 0.2}],
    )
    csv_path = tmp_path / "curve.csv"
    _run_curve(profile, tmp_path / "curve.json", "--mode", "empirical",
               "--csv", str(csv_path))
    header = csv_path.read_text(encoding="utf-8").splitlines()[0]
    for column in ("two_theta_deg", "raw", "background", "corrected", "smoothed",
                   "fit", "residual_smooth", "residual_raw", "mask"):
        assert column in header
