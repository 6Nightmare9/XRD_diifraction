"""Поиск фаз, количественный анализ, параметры ячейки, размер и микроискажения."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pytest

from xrdtoolkit.analyze import quantify, scherrer_size, score_phase, williamson_hall
from xrdtoolkit.config import build_config
from xrdtoolkit.crystal import d_spacing, pseudo_voigt, two_theta_bragg
from xrdtoolkit.database import load_reference_db


def _write_pattern(path: Path, db, phase_id: str, area_scale: float = 20.0,
                   two_theta_range=(10.0, 80.0), step: float = 0.01) -> dict:
    """Синтетический профиль одной фазы по данным базы эталонов."""
    phase = db[phase_id]
    x = np.arange(two_theta_range[0], two_theta_range[1] + step / 2, step)
    y = 300.0 + 200.0 * np.exp(-((x - 45.0) / 20.0) ** 2)
    truth = []
    for refl in phase.reflections:
        d = d_spacing(phase.crystal_system, phase.cell, refl.hkl)
        two_theta = two_theta_bragg(d, 1.5406)
        if two_theta is None:
            continue
        area = area_scale * (refl.relative_intensity / 100.0)
        y = y + area * pseudo_voigt(x, two_theta, 0.15, 0.5)
        truth.append({"hkl": list(refl.hkl), "two_theta": two_theta, "area": area})
    with path.open("w", encoding="utf-8") as fh:
        for xx, yy in zip(x, y):
            fh.write(f"{xx:.4f} {yy:.2f}\n")
    return {"path": path, "truth": truth}


def test_single_phase_identification(pipeline):
    analysis = json.loads(
        (pipeline["an"] / pipeline["single_id"] / "analysis.json").read_text(encoding="utf-8"))
    assert analysis["status"] == "ok"
    ids = [p["phase_id"] for p in analysis["phases"]]
    assert ids == ["SYN-NACL"]
    assert analysis["phases"][0]["score"] > 60


def test_mixture_identification_selects_two_true_phases(pipeline):
    analysis = json.loads(
        (pipeline["an"] / pipeline["mix_id"] / "analysis.json").read_text(encoding="utf-8"))
    ids = sorted(p["phase_id"] for p in analysis["phases"])
    assert ids == ["SYN-NACL", "SYN-QZ"]
    # посторонние фазы из базы не должны попасть в результат
    assert "SYN-CUB-BIG" not in ids
    assert "SYN-HEX" not in ids
    assert "SYN-CACO3" not in ids


def test_mixture_mass_fractions_within_5_points(pipeline, truth):
    analysis = json.loads(
        (pipeline["an"] / pipeline["mix_id"] / "analysis.json").read_text(encoding="utf-8"))
    true_weights = {p["phase_id"]: p["weight"]
                    for p in truth["samples"]["demo_mix_70_30"]["phases"]}
    total = 0.0
    for phase in analysis["phases"]:
        w = phase["quantification"]["w_percent"]
        assert w is not None
        assert abs(w - 100 * true_weights[phase["phase_id"]]) <= 5.0
        total += w
    assert total == pytest.approx(100.0, abs=0.5)
    # знаменатель нормировки — сумма включённых кристаллических фаз
    assert analysis["quantification"]["denominator_definition"].startswith("сумма")


def test_quantification_uses_refinement_areas(pipeline):
    analysis = json.loads(
        (pipeline["an"] / pipeline["mix_id"] / "analysis.json").read_text(encoding="utf-8"))
    assert analysis["refinement_used"] is True
    assert analysis["quantification"]["measure"] == "area"


def test_cell_taken_from_refinement(pipeline):
    analysis = json.loads(
        (pipeline["an"] / pipeline["mix_id"] / "analysis.json").read_text(encoding="utf-8"))
    for phase in analysis["phases"]:
        assert phase["cell_source"] == "refinement"
        assert phase["cell_status"] == "refined"
        assert phase["volume_A3"] > 0
        assert phase["cell"]["a"] > 0


def test_size_and_strain_estimates(pipeline, truth):
    analysis = json.loads(
        (pipeline["an"] / pipeline["mix_id"] / "analysis.json").read_text(encoding="utf-8"))
    true_phases = {p["phase_id"]: p
                   for p in truth["samples"]["demo_mix_70_30"]["phases"]}
    for phase in analysis["phases"]:
        sch = phase["size_scherrer"]
        assert sch["value"] is not None
        assert abs(sch["value"] - true_phases[phase["phase_id"]]["size_nm"]) < 8.0
        wh = phase["williamson_hall"]
        assert wh["CSize"] is not None
        assert wh["GStrain"] is not None
        assert wh["GStrain"] > 0
        assert wh["n_lines"] >= 3
        assert abs(wh["CSize"] - true_phases[phase["phase_id"]]["size_nm"]) < 12.0


def test_missing_rir_keeps_identification_but_blocks_quantification(tmp_path, root):
    db = {p.phase_id: p for p in load_reference_db(root / "data" / "reference_db.csv")}
    assert db["SYN-CACO3"].rir is None
    info = _write_pattern(tmp_path / "calcite.xy", db, "SYN-CACO3")
    from tests.conftest import run_cli

    pre = tmp_path / "pre"
    an = tmp_path / "an"
    r = run_cli("cli_preprocess", [str(info["path"]), "--out", str(pre),
                                   "--config", str(root / "examples" / "config_example.json")])
    assert r.returncode == 0, r.stderr
    r = run_cli("cli_analyze", [str(pre), "--out", str(an),
                                "--database", str(root / "data" / "reference_db.csv"),
                                "--config", str(root / "examples" / "config_example.json")])
    assert r.returncode == 0, r.stderr
    sample_id = next(p for p in pre.iterdir() if p.is_dir()).name
    analysis = json.loads((an / sample_id / "analysis.json").read_text(encoding="utf-8"))
    assert analysis["status"] == "ok"
    ids = [p["phase_id"] for p in analysis["phases"]]
    assert "SYN-CACO3" in ids
    row = next(p for p in analysis["phases"] if p["phase_id"] == "SYN-CACO3")["quantification"]
    assert row["w_percent"] is None
    assert row["status"] == "unavailable"
    assert "рассеяния" in row["reason"]
    assert analysis["quantification"]["complete"] is False


def test_no_match_sample_is_reported(tmp_path, root):
    """Образец, не соответствующий ни одному эталону: статус no_match."""
    x = np.arange(10.0, 80.0, 0.01)
    y = 300.0 + 150.0 * np.exp(-((x - 40.0) / 18.0) ** 2)
    # кубическая фаза с a = 9,0 Å — её нет в базе
    lam = 1.5406
    a = 9.0
    for hkl in [(1, 0, 0), (1, 1, 0), (1, 1, 1), (2, 0, 0), (2, 1, 1), (2, 2, 0)]:
        d = a / np.sqrt(sum(v * v for v in hkl))
        tt = two_theta_bragg(d, lam)
        y = y + 800.0 * pseudo_voigt(x, tt, 0.15, 0.5)
    path = tmp_path / "unknown.xy"
    with path.open("w", encoding="utf-8") as fh:
        for xx, yy in zip(x, y):
            fh.write(f"{xx:.4f} {yy:.2f}\n")

    from tests.conftest import run_cli

    pre = tmp_path / "pre"
    an = tmp_path / "an"
    r = run_cli("cli_preprocess", [str(path), "--out", str(pre),
                                   "--config", str(root / "examples" / "config_example.json")])
    assert r.returncode == 0, r.stderr
    r = run_cli("cli_analyze", [str(pre), "--out", str(an),
                                "--database", str(root / "data" / "reference_db.csv"),
                                "--config", str(root / "examples" / "config_example.json")])
    assert r.returncode == 0, r.stderr
    sample_id = next(p for p in pre.iterdir() if p.is_dir()).name
    analysis = json.loads((an / sample_id / "analysis.json").read_text(encoding="utf-8"))
    assert analysis["status"] == "no_match"
    assert analysis["phases"] == []
    assert analysis["unexplained_peaks"]
    candidates = json.loads((an / sample_id / "candidates.json").read_text(encoding="utf-8"))
    assert candidates["status"] == "no_match"
    assert candidates["candidates"] == []


def test_scherrer_reports_reason_when_below_resolution():
    result = scherrer_size(30.0, 0.01, 1.5406, 0.9, "constant", {"fwhm_deg": 0.05})
    assert result["value"] is None
    assert "разрешения" in result["reason"] or "инструментальную" in result["reason"]


def test_williamson_hall_requires_minimum_lines():
    result = williamson_hall(
        [{"two_theta_calc_deg": 30.0, "fwhm_deg": 0.1}], 1.5406, 0.9, min_lines=3)
    assert result["CSize"] is None
    assert "не менее" in result["reason"]


def test_score_range_and_penalty():
    db = {p.phase_id: p for p in load_reference_db(
        Path(__file__).resolve().parents[1] / "data" / "reference_db.csv")}
    cfg = build_config()
    peaks = [
        {"two_theta_deg": 27.37, "intensity": 10000.0},
        {"two_theta_deg": 31.70, "intensity": 5500.0},
        {"two_theta_deg": 45.45, "intensity": 3200.0},
    ]
    cand = score_phase(db["SYN-NACL"], peaks, 1.5406, cfg)
    assert 0.0 <= cand.score <= 100.0
    assert cand.unmatched_penalty == 0.0
    # посторонняя фаза: её сильные линии не наблюдаются
    other = score_phase(db["SYN-CUB-BIG"], peaks, 1.5406, cfg)
    assert other.score < cand.score
