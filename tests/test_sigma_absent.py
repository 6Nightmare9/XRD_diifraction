"""Поведение при данных без столбца σ и веса уточнения.

Проверяется:

* без σ и без пометки «счётчики» программа считает R-факторы, а χ², χ²red,
  Rexp и GOF недоступны — с конкретной причиной в отчёте;
* с пометкой «счётчики» (refine.counts) статистические величины становятся
  доступны и совпадают с расчётом по столбцу σ;
* пуассоновские веса опираются на исходные счётчики и учитывают подавление
  шума сглаживанием (в g² раз);
* пояснение в блоке `input` соответствует реальной ситуации.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pytest

from tests.conftest import CONFIG_PATH, DATA_DIR, run_cli

WITHOUT_SIGMA = DATA_DIR / "demo_mix_70_30.xy"


@pytest.fixture(scope="module")
def no_sigma_dir(tmp_path_factory) -> Path:
    """Каталог с демонстрационной дифрактограммой без столбца σ."""
    target = tmp_path_factory.mktemp("no_sigma")
    source = target / "mix_nosigma.xy"
    lines = []
    for line in WITHOUT_SIGMA.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) >= 2:
            lines.append(f"{parts[0]} {parts[1]}")
    source.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return target


@pytest.fixture(scope="module")
def no_sigma_run(no_sigma_dir, tmp_path_factory):
    """Прогон конвейера на данных без σ во всех четырёх комбинациях."""
    root = tmp_path_factory.mktemp("no_sigma_run")
    pre = root / "pre"
    r = run_cli("cli_preprocess", [str(no_sigma_dir / "mix_nosigma.xy"), "--out", str(pre),
                                   "--config", str(CONFIG_PATH)])
    assert r.returncode == 0, r.stderr
    ident = root / "an_ident"
    r = run_cli("cli_analyze", [str(pre), "--out", str(ident), "--config", str(CONFIG_PATH),
                                "--database", str(DATA_DIR.parent.parent / "data" / "reference_db.csv"),
                                "--identify-only"])
    assert r.returncode == 0, r.stderr
    sample_id = next(p.name for p in pre.iterdir() if p.is_dir())
    candidates = ident / sample_id / "candidates.json"

    runs = {}
    for input_kind in ("corrected", "smoothed"):
        for counts in (False, True):
            out = root / f"ref_{input_kind}_{int(counts)}"
            args = [str(pre / sample_id), "--out", str(out), "--config", str(CONFIG_PATH),
                    "--phases", str(candidates), "--set", f"refine.input={input_kind}"]
            if counts:
                args += ["--set", "refine.counts=true"]
            r = run_cli("cli_refine", args)
            assert r.returncode == 0, r.stderr
            report = json.loads(
                (out / sample_id / "refinement.json").read_text(encoding="utf-8"))
            runs[(input_kind, counts)] = (report, out / sample_id)
    return {"runs": runs, "sample_id": sample_id, "pre": pre}


def test_profile_without_sigma_has_no_sigma_column(no_sigma_run):
    profile = no_sigma_run["pre"] / no_sigma_run["sample_id"] / "profile.csv"
    header = profile.read_text(encoding="utf-8").splitlines()[0].split(",")
    assert "intensity_sigma" not in header
    assert "intensity_corrected" in header
    assert "intensity_detection" in header


def test_without_sigma_statistical_values_are_unavailable(no_sigma_run):
    """Без σ и без пометки «счётчики» статистические величины недоступны."""
    report, _ = no_sigma_run["runs"][("smoothed", False)]
    factors = report["r_factors"]
    assert factors["weights_scheme"] == "unit"
    assert factors["Rwp"] is not None and factors["Rwp"] > 0
    assert factors["Rp"] is not None
    for key in ("chi2", "chi2_red", "Rexp", "GOF"):
        assert factors[key] is None, key
    assert "σ" in (factors["chi2_reason"] or "")
    assert factors["unavailable_reason"]


def test_without_sigma_note_explains_that_counts_needed(no_sigma_run):
    report, _ = no_sigma_run["runs"][("smoothed", False)]
    block = report["input"]
    assert block["kind"] == "smoothed"
    assert block["sigma_available"] is False
    assert block["sigma_rescaled"] is False
    assert "счётчики" in block["note"]
    assert "пересчитаны" not in block["note"]


def test_counts_flag_restores_statistical_values(no_sigma_run):
    """С пометкой «счётчики» χ², GOF и Rexp становятся доступны."""
    report, _ = no_sigma_run["runs"][("smoothed", True)]
    factors = report["r_factors"]
    assert factors["weights_scheme"] == "poisson_from_counts"
    for key in ("chi2", "chi2_red", "Rexp", "GOF"):
        assert factors[key] is not None, key
    assert 0.1 < factors["GOF"] < 20.0


def test_counts_and_sigma_paths_agree(no_sigma_run, pipeline):
    """Восстановленные из счётчиков неопределённости дают те же числа, что и σ."""
    from_counts, _ = no_sigma_run["runs"][("smoothed", True)]
    from_sigma = json.loads(
        (pipeline["ref"] / pipeline["mix_id"] / "refinement.json").read_text(encoding="utf-8"))
    for key in ("Rwp", "Rexp", "GOF", "chi2_red"):
        assert from_counts["r_factors"][key] == pytest.approx(
            from_sigma["r_factors"][key], rel=1e-3), key


def test_corrected_input_with_counts_gives_classic_gof(no_sigma_run):
    """Без сглаживания GOF остаётся около 1."""
    report, _ = no_sigma_run["runs"][("corrected", True)]
    gof = report["r_factors"]["GOF"]
    assert 0.5 < gof < 2.0


def test_noise_gain_is_reported_even_without_sigma(no_sigma_run):
    """Подавление шума измеряется по данным и без столбца σ."""
    report, _ = no_sigma_run["runs"][("smoothed", True)]
    block = report["input"]
    assert 0.0 < block["noise_gain"] < 1.0
    assert "0,18" in block["note"] or "0.18" in block["note"]


def test_weights_use_original_counts_and_noise_gain():
    """Веса «по счётчикам» — это 1/(λ·g²), а не 1/λ."""
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from xrdtoolkit.refine import Engine

    class _Spec:
        phase_index = 0

    x = np.linspace(10.0, 20.0, 100)
    y = np.full(100, 100.0)
    cfg = {
        "refine": {"counts": True, "background": {"mode": "subtracted"},
                   "method": "le_bail", "profile": {"model": "pseudo_voigt"}},
        "wavelength_A": 1.5406,
    }
    engine = Engine(x, y, [], cfg, sigma=None, background=None, background_offset=None,
                    weights_source=y, noise_gain=0.5)
    # w = 1/(λ·g²) = 1/(100·0,25) = 0,04
    assert engine.weights[0] == pytest.approx(0.04, rel=1e-9)
    assert engine.weights_scheme == "poisson_from_counts"
    # без подавления шума вес в 4 раза меньше
    plain = Engine(x, y, [], cfg, sigma=None, background=None, background_offset=None,
                   weights_source=y, noise_gain=1.0)
    assert plain.weights[0] == pytest.approx(0.01, rel=1e-9)


def test_fit_csv_has_all_columns(no_sigma_run):
    report, directory = no_sigma_run["runs"][("smoothed", True)]
    rows = list(csv.DictReader((directory / "fit.csv").open(encoding="utf-8")))
    assert len(rows) > 1000
    for column in ("two_theta_deg", "intensity_observed", "background",
                   "intensity_crystal", "intensity_calculated", "residual"):
        assert column in rows[0]
