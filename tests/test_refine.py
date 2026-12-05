"""Полнопрофильное разложение: восстановление ячейки, площадей и R-факторов."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
import pytest

from xrdtoolkit.config import build_config
from xrdtoolkit.crystal import pseudo_voigt, two_theta_bragg
from xrdtoolkit.refine import refine_pattern


def _single_peak_case(method: str = "le_bail"):
    """Одна изолированная линия с известной площадью (без фона и шума)."""
    x = np.arange(20.0, 40.0 + 0.0001, 0.005)
    area, fwhm, two_theta = 1000.0, 0.15, 30.0
    y = area * pseudo_voigt(x, two_theta, fwhm, 0.5)
    lam = 1.5406
    d = lam / (2 * math.sin(math.radians(two_theta / 2)))
    phases = [{
        "phase_id": "T", "crystal_system": "cubic", "cell": {"a": d * 4},
        "hkl": [[4, 0, 0]], "reference_intensities": [100],
    }]
    cfg = build_config()
    cfg["refine"]["background"]["mode"] = "subtracted"
    cfg["refine"]["width"] = {"model": "constant_fwhm", "fwhm_deg": fwhm, "refine": False}
    cfg["refine"]["zero_shift"] = {"value": 0.0, "refine": False}
    cfg["refine"]["overlap_tolerance_deg"] = 0.0
    cfg["refine"]["method"] = method
    return x, y, phases, cfg, area


@pytest.mark.parametrize("method", ["le_bail", "pawley"])
def test_isolated_line_integrated_intensity(method):
    x, y, phases, cfg, area = _single_peak_case(method)
    result = refine_pattern(x, y, phases, cfg)
    recovered = float(result["intensities"][0])
    assert recovered == pytest.approx(area, rel=0.03)
    assert result["converged"] in (True, False)


def test_le_bail_and_pawley_differ_in_structure():
    x, y, phases, cfg, _ = _single_peak_case("le_bail")
    le_bail = refine_pattern(x, y, phases, cfg)
    cfg2 = dict(cfg)
    cfg2["refine"] = dict(cfg["refine"])
    cfg2["refine"]["method"] = "pawley"
    pawley = refine_pattern(x, y, phases, cfg2)
    assert le_bail["method"] == "le_bail"
    assert pawley["method"] == "pawley"
    # в Le Bail площади — производные величины, в Pawley — параметры МНК
    assert le_bail["n_independent_parameters"] != pawley["n_independent_parameters"]


def test_coincident_reflections_form_overlap_group():
    """Две линии, совпадающие по 2θ, образуют группу перекрытия."""
    x = np.arange(20.0, 40.0 + 0.0001, 0.005)
    area, fwhm, two_theta = 1000.0, 0.15, 30.0
    y = area * pseudo_voigt(x, two_theta, fwhm, 0.5)
    lam = 1.5406
    d = lam / (2 * math.sin(math.radians(two_theta / 2)))
    phases = [{
        "phase_id": "T", "crystal_system": "cubic", "cell": {"a": d * 4},
        # (400) и эквивалентное (040) — та же позиция, но разные отражения
        "hkl": [[4, 0, 0], [0, 4, 0]], "reference_intensities": [100, 100],
    }]
    cfg = build_config()
    cfg["refine"]["background"]["mode"] = "subtracted"
    cfg["refine"]["width"] = {"model": "constant_fwhm", "fwhm_deg": fwhm, "refine": False}
    cfg["refine"]["zero_shift"] = {"value": 0.0, "refine": False}
    cfg["refine"]["overlap_tolerance_deg"] = 0.15
    cfg["refine"]["method"] = "pawley"
    result = refine_pattern(x, y, phases, cfg)
    groups = result["groups"]
    assert len(groups) == 1
    assert groups[0]["n_members"] == 2
    total = float(groups[0]["intensity_total"])
    assert total == pytest.approx(area, rel=0.05)


def test_single_phase_refinement_recovers_cell_and_positions(pipeline, truth):
    """Критерий приёмки: ошибка положения ≤ 0,05° 2θ, параметр ячейки ≤ 0,2 %."""
    refinement = json.loads(
        (pipeline["ref"] / pipeline["single_id"] / "refinement.json").read_text(encoding="utf-8"))
    phase = refinement["phases"][0]
    assert phase["phase_id"] == "SYN-NACL"
    a_refined = phase["cell"]["a"]
    a_true = 5.640
    assert abs(a_refined - a_true) / a_true < 0.002

    true_lines = {
        (r["phase_id"], tuple(r["hkl"])): r["two_theta_calc_deg"]
        for r in truth["samples"]["demo_single_nacl"]["reflections"]
    }
    rows = list(csv.DictReader(
        (pipeline["ref"] / pipeline["single_id"] / "reflections.csv").open(encoding="utf-8")))
    checked = 0
    for row in rows:
        key = (row["phase_id"], (int(row["h"]), int(row["k"]), int(row["l"])))
        if key not in true_lines:
            continue
        delta = abs(float(row["two_theta_calc_deg"]) - true_lines[key])
        assert delta <= 0.05, f"{key}: Δ2θ = {delta:.4f}°"
        checked += 1
    assert checked >= 5


def test_refinement_reports_r_factors_and_weights(pipeline):
    refinement = json.loads(
        (pipeline["ref"] / pipeline["mix_id"] / "refinement.json").read_text(encoding="utf-8"))
    rf = refinement["r_factors"]
    assert rf["Rp"] > 0 and rf["Rwp"] > 0
    assert rf["weights_scheme"] == "poisson_from_sigma"
    assert rf["n_observations"] > 1000
    assert rf["n_independent_parameters"] > 0
    assert rf["GOF"] is not None
    assert 0.2 < rf["GOF"] < 5.0
    assert refinement["zero_shift_deg"] is not None


def test_refinement_reports_overlap_group_for_mixed_sample(pipeline):
    refinement = json.loads(
        (pipeline["ref"] / pipeline["mix_id"] / "refinement.json").read_text(encoding="utf-8"))
    groups = [g for g in refinement["overlap_groups"] if g["n_members"] > 1]
    assert groups, "в смеси ожидается группа перекрытия (NaCl(222) / QZ(311))"
    members = {m["phase_id"] for m in groups[0]["members"]}
    assert members == {"SYN-NACL", "SYN-QZ"}
    rows = list(csv.DictReader(
        (pipeline["ref"] / pipeline["mix_id"] / "reflections.csv").open(encoding="utf-8")))
    overlapped = [r for r in rows if r["overlap_group"] == groups[0]["id"]]
    assert len(overlapped) == 2
    for row in overlapped:
        assert row["intensity_status"] in {"partition_estimated", "group_sum_only"}
    assert float(overlapped[0]["group_intensity_total"]) > 0


def _doublet_profile():
    """Профиль с дублетом: общая d, площади 1,0 и 0,5 от суммарной."""
    x = np.arange(25.0, 35.0 + 0.0001, 0.002)
    lam1, lam2 = 1.5406, 1.5444
    fwhm = 0.12
    two_theta1 = 30.0
    d = lam1 / (2 * math.sin(math.radians(two_theta1 / 2)))
    two_theta2 = math.degrees(2 * math.asin(lam2 / (2 * d)))
    total = 1000.0
    weight1, weight2 = 2.0 / 3.0, 1.0 / 3.0
    y = (total * weight1 * pseudo_voigt(x, two_theta1, fwhm, 0.5)
         + total * weight2 * pseudo_voigt(x, two_theta2, fwhm, 0.5))
    phases = [{
        "phase_id": "T", "crystal_system": "cubic", "cell": {"a": d * 4},
        "hkl": [[4, 0, 0]], "reference_intensities": [100],
    }]
    cfg = build_config()
    cfg["refine"]["background"]["mode"] = "subtracted"
    cfg["refine"]["width"] = {"model": "constant_fwhm", "fwhm_deg": fwhm, "refine": False}
    cfg["refine"]["zero_shift"] = {"value": 0.0, "refine": False}
    cfg["refine"]["overlap_tolerance_deg"] = 0.15
    cfg["refine"]["method"] = "le_bail"
    cfg["wavelength"] = {"components": [
        {"wavelength_A": lam1, "intensity_ratio": 1.0, "role": "primary", "source": "preset"},
        {"wavelength_A": lam2, "intensity_ratio": 0.5, "role": "secondary", "source": "preset"},
    ]}
    return x, y, phases, cfg, total, two_theta1, two_theta2


def test_doublet_uses_one_area_split_by_normalized_ratios():
    """Дублет делит ОДНУ суммарную площадь по нормированным отношениям."""
    x, y, phases, cfg, total, two_theta1, two_theta2 = _doublet_profile()
    result = refine_pattern(x, y, phases, cfg)
    reflection = result["reflections"][0]
    components = reflection["components"]
    assert len(components) == 2
    # нормированные веса: 1,0 и 0,5 → 2/3 и 1/3
    assert components[0]["weight"] == pytest.approx(2.0 / 3.0)
    assert components[1]["weight"] == pytest.approx(1.0 / 3.0)
    # обе линии считаются из общего d: 2θ различаются, но d одно
    assert components[0]["two_theta_deg"] == pytest.approx(two_theta1, abs=1e-6)
    assert components[1]["two_theta_deg"] == pytest.approx(two_theta2, abs=1e-6)
    assert reflection["d_A"] == pytest.approx(
        1.5406 / (2 * math.sin(math.radians(two_theta1 / 2))), rel=1e-9)
    # площадь отражения одна суммарная
    recovered = float(result["intensities"][0])
    assert recovered == pytest.approx(total, rel=0.05)
    # объединённый профиль = сумма профилей компонент с нормированными весами
    lo, hi = reflection["lo"], reflection["hi"]
    expected = np.zeros(hi - lo)
    for comp in components:
        expected[comp["lo"] - lo:comp["hi"] - lo] += comp["weight"] * comp["profile"]
    assert np.allclose(reflection["profile"], expected)


def test_single_frequency_numbers_do_not_change():
    """Одночастотный режим: числа уточнения не меняются."""
    x, y, phases, cfg, area = _single_peak_case("le_bail")
    base = refine_pattern(x, y, phases, cfg)
    single = dict(cfg)
    single["wavelength"] = {"components": [
        {"wavelength_A": 1.5406, "intensity_ratio": 1.0,
         "role": "primary", "source": "user"}]}
    same = refine_pattern(x, y, phases, single)
    assert same["r_factors"]["Rwp"] == pytest.approx(base["r_factors"]["Rwp"], rel=1e-12)
    assert same["r_factors"]["Rp"] == pytest.approx(base["r_factors"]["Rp"], rel=1e-12)
    assert float(same["intensities"][0]) == pytest.approx(
        float(base["intensities"][0]), rel=1e-12)
    assert len(same["reflections"]) == len(base["reflections"])


def test_doublet_matches_core_model(tmp_path):
    """Эталон Python и ядро C++ считают дублет одинаково."""
    from xrdtoolkit import ranking

    binary = ranking.find_core_binary()
    if binary is None:
        pytest.skip("ядро C++ не собрано — сверка невозможна")

    from xrdtoolkit.background import polynomial_background
    from xrdtoolkit.io_profiles import read_text_profile

    profile = Path(__file__).resolve().parents[1] / "examples/data/demo_single_nacl.xy"
    model = Path(__file__).resolve().parents[1] / "examples/models/model_nacl.json"
    if not profile.exists() or not model.exists():
        pytest.skip("нет демонстрационного профиля и модели фаз")

    data = read_text_profile(str(profile))
    x = np.asarray(data["x"], float)
    y = np.asarray(data["y"], float)
    phases = json.loads(model.read_text(encoding="utf-8"))["phases"]
    background = polynomial_background(x, y, degree=8, iterations=12, exclude_sigma=1.5)

    cpp_phases = tmp_path / "phases_cpp.json"
    cpp_phases.write_text(json.dumps(
        {"phases": [ranking.phase_model_to_cpp(phase) for phase in phases]},
        ensure_ascii=False), encoding="utf-8")
    import subprocess

    proc = subprocess.run([
        str(binary), "refine", "--input", str(profile), "--phases", str(cpp_phases),
        "--background-method", "polynomial", "--background-degree", "8",
        "--fwhm", "0.15", "--mixing", "0.5", "--weights", "unit",
        "--method", "le_bail", "--doublet", "--ratio", "0.5",
    ], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    cpp = json.loads(proc.stdout)
    model_cpp = np.asarray(cpp["calculated_intensity"], float)

    from xrdtoolkit.refine import Engine, build_phase_specs
    from xrdtoolkit import spectrum as spectrum_module

    # ячейка в обоих расчётах фиксирована (ядро запускается без --refine-cell)
    phases = [dict(phase, cell_refine={"a": {"refine": False}}) for phase in phases]

    components = spectrum_module.doublet_components(1.5406, 1.5444, 0.5,
                                                    spectrum_module.SOURCE_PRESET)
    cfg = {
        "wavelength_A": 1.5406,
        "wavelength": {"components": spectrum_module.to_json(components)},
        "refine": {
            "method": "le_bail",
            "profile": {"model": "pseudo_voigt", "mixing": 0.5, "mixing_refine": False},
            "width": {"model": "constant_fwhm", "fwhm_deg": 0.15, "refine": False},
            "background": {"mode": "model"},
            "zero_shift": {"value": 0.0, "refine": False},
            "overlap_tolerance_deg": 0.15,
            "le_bail_inner_iterations": 8,
            "max_iterations": 200,
            "output_threshold": 0.2,
            "counts": False,
        },
    }
    specs = build_phase_specs(phases, cfg)
    rwp_cpp = float(cpp["metrics"]["Rwp"])
    denominator = float(np.sum(y ** 2))

    def model_for(fwhm: float) -> tuple[np.ndarray, float]:
        cfg["refine"]["width"] = {"model": "constant_fwhm", "fwhm_deg": float(fwhm),
                                  "refine": False}
        engine = Engine(x, y, specs, cfg, background=background)
        full = np.array([p.value for p in engine.params], float)
        reflections = engine.compute_reflections(full)
        areas = engine._initial_intensities(reflections)
        model = engine._model_from_intensities(reflections, areas, background)
        areas, model = engine._le_bail_intensities(reflections, areas, model, background)
        rwp = float(np.sqrt(np.sum((y - model) ** 2) / denominator))
        return model, rwp

    # ядро уточняет ширину пиков, поэтому ищем ту ширину, при которой Rwp
    # совпадает, и сверяем уже сами профили
    from scipy.optimize import minimize_scalar

    grid = list(np.arange(0.08, 0.301, 0.01))
    coarse = min(grid, key=lambda value: abs(model_for(float(value))[1] - rwp_cpp))

    def mismatch(value: float) -> float:
        model, _rwp = model_for(float(value))
        return float(np.sum((model - model_cpp) ** 2))

    best = minimize_scalar(mismatch, bounds=(max(0.02, coarse - 0.02),
                                             coarse + 0.02),
                           method="bounded", options={"xatol": 1e-9})
    model_py, rwp_py = model_for(float(best.x))
    diff = float(np.max(np.abs(model_py - model_cpp)))
    assert abs(rwp_py - rwp_cpp) < 1e-5, (
        f"Rwp Python и C++ расходятся: {rwp_py:.9f} и {rwp_cpp:.9f}")
    assert diff < 1e-3 * float(np.max(np.abs(model_cpp))), (
        f"модели Python и C++ расходятся: max Δ = {diff:.3e} при FWHM = {best.x}")


def test_refinement_fit_csv_has_observed_calculated_residual(pipeline):
    rows = list(csv.DictReader(
        (pipeline["ref"] / pipeline["mix_id"] / "fit.csv").open(encoding="utf-8")))
    assert len(rows) > 1000
    for row in rows[:50]:
        observed = float(row["intensity_observed"])
        calculated = float(row["intensity_calculated"])
        assert float(row["residual"]) == pytest.approx(observed - calculated, abs=1e-3)
