"""Вход уточнения: сглаженный профиль, пересчёт σ и сглаженная разность.

Проверяется новое поведение (после доработки «уточнить методы»):

* по умолчанию уточнение идёт по профилю с вычтенным фоном **и**
  сглаженным сигналом (``refine.input = "smoothed"``);
* старый режим (``"corrected"``) остаётся доступен и работает как раньше;
* неопределённости интенсивностей пересчитываются под измеренное подавление
  шума сглаживанием, и это фиксируется в отчёте;
* разность отсчётов по сглаженному входу меньше, чем по несглаженному;
* на графиках разностной кривой есть сглаженная версия.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pytest

from xrdtoolkit.config import build_config
from xrdtoolkit.plots import plot_jana_difference, smooth_curve
from xrdtoolkit.signal import estimate_noise_gain, noise_sigma_from_differences

from tests.conftest import CONFIG_PATH, run_cli


def _read_csv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _refinement(out_dir: Path, sample_id: str) -> dict:
    return json.loads(
        (out_dir / sample_id / "refinement.json").read_text(encoding="utf-8"))


def _residual_stats(ref_dir: Path, sample_id: str) -> tuple[float, float]:
    rows = _read_csv(ref_dir / sample_id / "fit.csv")
    residual = np.array([float(r["residual"]) for r in rows])
    return float(np.sqrt(np.mean(residual ** 2))), float(np.max(np.abs(residual)))


# --- конфигурация ---------------------------------------------------------


def test_default_config_uses_smoothed_input():
    cfg = build_config()
    assert cfg["refine"]["input"] == "smoothed"
    assert cfg["refine"]["plot_smoothing_points"] == 21


def test_example_config_declares_refine_input():
    data = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    assert data["refine"]["input"] == "smoothed"
    assert data["refine"]["plot_smoothing_points"] == 21


# --- оценка подавления шума ------------------------------------------------


def test_noise_sigma_from_differences_scales_with_noise():
    rng = np.random.default_rng(7)
    base = np.linspace(0.0, 10.0, 500)
    quiet = base + rng.normal(0.0, 1.0, base.size)
    loud = base + rng.normal(0.0, 4.0, base.size)
    assert noise_sigma_from_differences(loud) == pytest.approx(
        4 * noise_sigma_from_differences(quiet), rel=0.25)


def test_estimate_noise_gain_is_one_for_identical_signals():
    y = np.linspace(0.0, 5.0, 300)
    assert estimate_noise_gain(y, y) == pytest.approx(1.0, abs=1e-6)


def test_estimate_noise_gain_detects_suppression():
    rng = np.random.default_rng(11)
    base = np.linspace(0.0, 20.0, 2000)
    noisy = base + rng.normal(0.0, 5.0, base.size)
    smoothed = base + rng.normal(0.0, 0.5, base.size)
    gain = estimate_noise_gain(noisy, smoothed)
    assert 0.0 < gain < 1.0
    assert gain == pytest.approx(0.1, rel=0.6)


def test_estimate_noise_gain_is_clamped_to_unit_interval():
    rng = np.random.default_rng(3)
    base = np.linspace(0.0, 5.0, 400)
    noisy = base + rng.normal(0.0, 3.0, base.size)
    # «сглаживание» увеличило шум — такое подавление быть не может
    assert estimate_noise_gain(noisy, noisy * 3.0) <= 1.0


# --- уточнение по сглаженному входу ----------------------------------------


def test_refinement_reports_smoothed_input_and_noise_gain(pipeline):
    """Отчёт фиксирует вход уточнения и пересчёт неопределённостей."""
    sample_id = pipeline["mix_id"]
    report = _refinement(pipeline["ref"], sample_id)
    block = report["input"]
    assert block["kind"] == "smoothed"
    assert block["sigma_rescaled"] is True
    assert 0.0 < block["noise_gain"] < 1.0
    assert "сглажен" in block["column"]
    assert block["note"]


def test_smoothed_input_is_the_observed_profile(pipeline):
    """В уточнение подаётся именно сглаженный сигнал детекции."""
    sample_id = pipeline["mix_id"]
    profile = _read_csv(pipeline["pre"] / sample_id / "profile.csv")
    detection = np.array([float(r["intensity_detection"]) for r in profile])
    corrected = np.array([float(r["intensity_corrected"]) for r in profile])
    fit = _read_csv(pipeline["ref"] / sample_id / "fit.csv")
    observed = np.array([float(r["intensity_observed"]) for r in fit])
    assert observed == pytest.approx(detection, abs=1e-6)
    # вход не совпадает с несглаженным сигналом — это разные кривые
    assert not np.allclose(observed, corrected)


def test_corrected_input_keeps_sigma_unchanged(pipeline, tmp_path):
    """В режиме `corrected` пересчёта σ нет, а разность больше."""
    sample_id = pipeline["mix_id"]
    out = tmp_path / "ref_corrected"
    result = run_cli("cli_refine", [
        str(pipeline["pre"] / sample_id), "--out", str(out),
        "--config", str(CONFIG_PATH),
        "--phases", str(pipeline["candidates_mix"]),
        "--set", "refine.input=corrected",
    ])
    assert result.returncode == 0, result.stderr
    report = _refinement(out, sample_id)
    block = report["input"]
    assert block["kind"] == "corrected"
    assert block["sigma_rescaled"] is False
    assert block["noise_gain"] == pytest.approx(1.0)

    rms_smoothed, max_smoothed = _residual_stats(pipeline["ref"], sample_id)
    rms_corrected, max_corrected = _residual_stats(out, sample_id)
    # по сглаженному входу разность отсчётов заметно меньше
    assert rms_smoothed < rms_corrected
    assert max_smoothed < max_corrected


def test_corrected_input_gives_gof_close_to_one(pipeline, tmp_path):
    """Без сглаживания GOF остаётся «классическим» (около 1)."""
    sample_id = pipeline["mix_id"]
    out = tmp_path / "ref_corrected_gof"
    result = run_cli("cli_refine", [
        str(pipeline["pre"] / sample_id), "--out", str(out),
        "--config", str(CONFIG_PATH),
        "--phases", str(pipeline["candidates_mix"]),
        "--set", "refine.input=corrected",
    ])
    assert result.returncode == 0, result.stderr
    gof = _refinement(out, sample_id)["r_factors"]["GOF"]
    assert 0.5 < gof < 2.0


def test_smoothed_input_improves_rwp(pipeline, tmp_path):
    """Сглаженный вход даёт меньший Rwp, чем несглаженный."""
    sample_id = pipeline["mix_id"]
    out = tmp_path / "ref_corrected_rwp"
    result = run_cli("cli_refine", [
        str(pipeline["pre"] / sample_id), "--out", str(out),
        "--config", str(CONFIG_PATH),
        "--phases", str(pipeline["candidates_mix"]),
        "--set", "refine.input=corrected",
    ])
    assert result.returncode == 0, result.stderr
    rwp_smoothed = _refinement(pipeline["ref"], sample_id)["r_factors"]["Rwp"]
    rwp_corrected = _refinement(out, sample_id)["r_factors"]["Rwp"]
    assert rwp_smoothed < rwp_corrected


# --- согласованность отчёта ------------------------------------------------


def test_fit_csv_decomposition_is_consistent(pipeline):
    """background + intensity_crystal = intensity_calculated."""
    rows = _read_csv(pipeline["ref"] / pipeline["mix_id"] / "fit.csv")
    assert len(rows) > 1000
    assert "intensity_crystal" in rows[0]
    for row in rows[::37]:
        background = float(row["background"])
        crystal = float(row["intensity_crystal"])
        calculated = float(row["intensity_calculated"])
        observed = float(row["intensity_observed"])
        # CSV хранит 6 значащих цифр: погрешность округления пропорциональна
        # величине каждого слагаемого, а не их суммы
        sum_tolerance = 1e-5 * (abs(background) + abs(crystal)) + 1e-9
        assert background + crystal == pytest.approx(
            calculated, abs=sum_tolerance)
        residual = float(row["residual"])
        tolerance = (3e-6 * max(abs(observed), abs(calculated), 1.0)
                     + 1e-5 * abs(residual) + 1e-6)
        assert observed - calculated == pytest.approx(residual, abs=tolerance)


def test_fit_csv_background_is_not_all_zero(pipeline):
    """Фон в отчёте — реальный остаточный полином модели, а не нули."""
    rows = _read_csv(pipeline["ref"] / pipeline["mix_id"] / "fit.csv")
    backgrounds = {round(float(r["background"]), 6) for r in rows}
    assert len(backgrounds) > 1
    assert max(abs(b) for b in backgrounds) > 1e-3


# --- графики ----------------------------------------------------------------


def test_smooth_curve_reduces_point_to_point_noise():
    rng = np.random.default_rng(5)
    x = np.linspace(0.0, 40.0, 400)
    y = 50.0 * np.exp(-((x - 20.0) ** 2) / 8.0)
    noisy = y + rng.normal(0.0, 8.0, y.size)
    smoothed = smooth_curve(noisy, 21)
    assert smoothed.std() < noisy.std()
    # шум (вторые разности) после сглаживания заметно меньше
    noise_before = float(np.std(np.diff(noisy, 2)))
    noise_after = float(np.std(np.diff(smoothed, 2)))
    assert noise_after < 0.2 * noise_before
    # форма сигнала сохранена
    assert smoothed[int(np.argmax(smoothed))] == pytest.approx(
        float(np.max(smoothed)), rel=1e-6)
    assert float(np.max(smoothed)) == pytest.approx(50.0, rel=0.2)


def test_smooth_curve_keeps_short_arrays_unchanged():
    y = np.array([1.0, 2.0, 3.0])
    assert smooth_curve(y, 21).tolist() == y.tolist()


def test_jana_plot_is_written_with_smoothing(tmp_path):
    x = np.linspace(10.0, 40.0, 600)
    observed = 100.0 * np.exp(-((x - 25.0) ** 2) / 0.2)
    model = observed * 0.98
    residual = observed - model
    path = tmp_path / "jana.png"
    written = plot_jana_difference(
        path, x, observed, model, reflections=[], phase_ids=[],
        smoothing_points=21)
    assert written.is_file()
    assert written.stat().st_size > 0
    # сглаженная кривая строится без ошибок
    assert smooth_curve(residual, 21).size == residual.size


def test_refinement_plots_exist_for_both_inputs(pipeline, tmp_path):
    sample_id = pipeline["mix_id"]
    out = tmp_path / "ref_plots"
    result = run_cli("cli_refine", [
        str(pipeline["pre"] / sample_id), "--out", str(out),
        "--config", str(CONFIG_PATH),
        "--phases", str(pipeline["candidates_mix"]),
        "--plot",
    ])
    assert result.returncode == 0, result.stderr
    assert (out / sample_id / "refinement_jana.png").is_file()
    assert (out / sample_id / "refinement.png").is_file()


def test_demo_profile_has_all_three_signals(pipeline):
    """В profile.csv есть и несглаженный, и сглаженный сигнал."""
    rows = _read_csv(pipeline["pre"] / pipeline["mix_id"] / "profile.csv")
    assert len(rows) > 1000
    for column in ("intensity_raw", "intensity_corrected", "intensity_detection"):
        assert column in rows[0]
    raw = np.array([float(r["intensity_raw"]) for r in rows])
    corrected = np.array([float(r["intensity_corrected"]) for r in rows])
    detection = np.array([float(r["intensity_detection"]) for r in rows])
    assert not np.allclose(corrected, raw)
    assert not np.allclose(detection, corrected)
    # сглаживание уменьшает точечный разброс
    assert detection[10:-10].std() < corrected[10:-10].std()
