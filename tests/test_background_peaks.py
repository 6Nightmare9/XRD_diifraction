"""Методы вычитания фона, сглаживание и детекция пиков."""

from __future__ import annotations

import numpy as np
import pytest

from xrdtoolkit.background import (
    BACKGROUND_METHODS,
    background_quality,
    compute_background,
    manual_background,
    polynomial_background,
    snip_background,
)
from xrdtoolkit.crystal import pseudo_voigt
from xrdtoolkit.signal import detect_peaks, noise_sigma_mad, smooth_signal


def _profile():
    x = np.arange(10.0, 60.0 + 0.01, 0.01)
    bg = 300.0 + 400.0 * np.exp(-((x - 40.0) / 15.0) ** 2)
    y = bg.copy()
    for center, height in [(20.0, 5000.0), (30.0, 2000.0), (45.0, 3000.0)]:
        y = y + height * pseudo_voigt(x, center, 0.15, 0.5)
    return x, y, bg


@pytest.mark.parametrize("method", BACKGROUND_METHODS)
def test_all_background_methods_run(method):
    x, y, _ = _profile()
    params = {
        "snip": {"snip": {"iterations": 10, "window_deg": 1.0}},
        "fft_savgol": {"fft_savgol": {"cutoff": 0.05, "iterations": 4}},
        "polynomial": {"polynomial": {"degree": 6, "iterations": 6}},
        "manual": {"manual": {"anchors": [
            {"two_theta_deg": 10.0, "intensity": 300.0},
            {"two_theta_deg": 35.0, "intensity": 320.0},
            {"two_theta_deg": 60.0, "intensity": 300.0},
        ]}},
    }[method]
    bg, warnings = compute_background(x, y, method, params)
    assert bg.shape == y.shape
    assert np.all(np.isfinite(bg))
    assert isinstance(warnings, list)


def test_polynomial_background_accuracy():
    x, y, true_bg = _profile()
    bg = polynomial_background(x, y, degree=6, iterations=10)
    mask = (np.abs(x - 20.0) > 1.0) & (np.abs(x - 30.0) > 1.0) & (np.abs(x - 45.0) > 1.0)
    assert abs(float(np.mean((bg - true_bg)[mask]))) < 30.0


def test_snip_background_below_peaks():
    x, y, _ = _profile()
    bg = snip_background(x, y, iterations=25, window_deg=1.0)
    for center in (20.0, 30.0, 45.0):
        idx = int(np.argmin(np.abs(x - center)))
        assert bg[idx] < y[idx]


def test_manual_background_uses_anchors():
    x = np.linspace(10, 20, 11)
    anchors = [{"two_theta_deg": 10.0, "intensity": 100.0},
               {"two_theta_deg": 20.0, "intensity": 200.0}]
    bg = manual_background(x, np.zeros_like(x), anchors=anchors)
    assert bg[0] == pytest.approx(100.0)
    assert bg[-1] == pytest.approx(200.0)


def test_manual_background_requires_anchors():
    with pytest.raises(ValueError):
        manual_background(np.linspace(10, 20, 5), np.zeros(5), anchors=[])


def test_background_quality_reports_negative_fraction():
    x, y, _ = _profile()
    bg = compute_background(x, y, "polynomial", {"polynomial": {"degree": 6}})[0]
    q = background_quality(x, y, bg)
    assert 0.0 <= q["negative_fraction"] <= 1.0


def test_smoothing_only_touches_detection_signal():
    x, y, bg = _profile()
    corrected = y - bg
    detection, warnings = smooth_signal(x, corrected, {"enabled": True, "window_points": 11,
                                                        "polyorder": 3})
    assert detection.shape == corrected.shape
    assert not np.allclose(detection, corrected)
    raw, _ = smooth_signal(x, corrected, {"enabled": False})
    assert np.allclose(raw, corrected)


def test_peak_detection_positions_and_widths():
    x, y, bg = _profile()
    corrected = y - bg
    peaks = detect_peaks(
        x, corrected, y, bg,
        {"threshold_mode": "fraction", "min_height_fraction": 0.02,
         "min_prominence": 0.02, "min_distance_deg": 0.3},
        wavelength_A=1.5406,
    )
    assert len(peaks) == 3
    for peak, center in zip(peaks, (20.0, 30.0, 45.0)):
        assert abs(peak["two_theta_deg"] - center) < 0.01
        assert peak["fwhm_deg"] == pytest.approx(0.15, rel=0.15)
        assert peak["d_A"] is not None
        assert peak["snr_after"] > 0


def test_peak_detection_absolute_threshold_mode():
    x, y, bg = _profile()
    corrected = y - bg
    peaks = detect_peaks(
        x, corrected, y, bg,
        {"threshold_mode": "absolute", "min_height": 20000.0, "min_prominence": 0.0},
    )
    # высоты пиков (профиль нормирован на площадь): 26268, 10508, 15761
    assert len(peaks) == 1


def test_noise_sigma_mad_is_robust():
    values = np.concatenate([np.zeros(500), np.array([500.0])])
    assert noise_sigma_mad(values) < 1.0
