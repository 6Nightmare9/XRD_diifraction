"""Пакетная обработка через командную строку: коды возврата, сводки, графики."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from tests.conftest import DATA_DIR, DB_PATH, CONFIG_PATH, run_cli


def _summary(out: Path) -> list[dict]:
    with (out / "batch_summary.csv").open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def test_help_for_all_programs():
    for module in ("cli_preprocess", "cli_refine", "cli_analyze"):
        r = run_cli(module, ["--help"])
        assert r.returncode == 0
        assert "usage" in r.stdout.lower()


def test_cli_help_survives_output_redirection(tmp_path):
    """Справка CLI переживает перенаправление вывода — сценарий пользователя.

    На Windows консоль отдаёт текст в кодовой странице (cp1251/cp1252), и
    символ «θ» в справке приводил к UnicodeEncodeError. Здесь вывод
    перенаправлен в файл без PYTHONIOENCODING: так проверяется, что сама
    программа переключает потоки на UTF-8.
    """
    import os
    import subprocess
    import sys

    from tests.conftest import ROOT

    all_text = ""
    for module in ("cli_preprocess", "cli_refine", "cli_analyze"):
        out = tmp_path / f"help_{module}.txt"
        env = os.environ.copy()
        env["PYTHONPATH"] = str(ROOT)
        env.pop("PYTHONIOENCODING", None)
        with out.open("wb") as handle:
            result = subprocess.run(
                [sys.executable, "-m", f"xrdtoolkit.{module}", "--help"],
                cwd=str(ROOT), stdout=handle, stderr=subprocess.STDOUT, env=env)
        assert result.returncode == 0, module
        text = out.read_text(encoding="utf-8")
        assert "usage" in text.lower()
        # Кириллица в справке сохраняется во всех трёх программах.
        assert any("\u0400" <= ch <= "\u04ff" for ch in text), module
        all_text += text
    # Обозначения 2θ и градуса должны сохраниться там, где они есть.
    assert "2\u03b8" in all_text or "2θ" in all_text
    assert "\u00b0" in all_text or "°" in all_text


def test_batch_preprocess_continues_after_broken_file(tmp_path):
    out = tmp_path / "pre"
    r = run_cli("cli_preprocess", [str(DATA_DIR), "--out", str(out),
                                   "--config", str(CONFIG_PATH)])
    # код возврата не нулевой: один файл повреждён
    assert r.returncode == 1
    rows = _summary(out)
    assert len(rows) == 4
    failed = [r for r in rows if r["status"] == "error"]
    ok = [r for r in rows if r["status"] == "ok"]
    assert len(failed) == 1
    assert "demo-broken" in failed[0]["sample_id"]
    assert failed[0]["message"]
    assert len(ok) == 3
    # у соседних образцов результаты сохранены
    for row in ok:
        sample_dir = out / row["sample_id"]
        assert (sample_dir / "profile.csv").exists()
        assert (sample_dir / "peaks.csv").exists()
        assert (sample_dir / "preprocess.json").exists()


def test_preprocess_outputs_have_explicit_headers(tmp_path):
    out = tmp_path / "pre"
    r = run_cli("cli_preprocess", [str(DATA_DIR / "demo_single_nacl.xy"), "--out", str(out),
                                   "--config", str(CONFIG_PATH)])
    assert r.returncode == 0
    sample_dir = next(p for p in out.iterdir() if p.is_dir())
    header = (sample_dir / "profile.csv").read_text(encoding="utf-8").splitlines()[0]
    assert "two_theta_deg" in header
    assert "intensity_raw" in header
    assert "background" in header
    assert "intensity_corrected" in header
    peak_header = (sample_dir / "peaks.csv").read_text(encoding="utf-8").splitlines()[0]
    for column in ("two_theta_deg", "intensity", "fwhm_deg", "d_A", "snr_before", "snr_after"):
        assert column in peak_header
    meta = json.loads((sample_dir / "preprocess.json").read_text(encoding="utf-8"))
    assert meta["program"] == "xrd-preprocess"
    assert meta["status"] == "ok"
    assert meta["wavelength_A"] == 1.5406
    assert meta["timestamp_utc"]
    assert meta["config"]
    assert meta["background_method"] in {"snip", "fft_savgol", "polynomial", "manual"}


def test_plot_option_creates_png(tmp_path):
    out = tmp_path / "pre"
    r = run_cli("cli_preprocess", [str(DATA_DIR / "demo_single_nacl.xy"), "--out", str(out),
                                   "--config", str(CONFIG_PATH), "--plot"])
    assert r.returncode == 0
    sample_dir = next(p for p in out.iterdir() if p.is_dir())
    pngs = sorted(sample_dir.glob("*.png"))
    assert len(pngs) >= 2
    for png in pngs:
        assert png.stat().st_size > 1000


def test_empty_peaks_still_produce_valid_csv(tmp_path):
    """Файл без пиков: корректный CSV с заголовком."""
    x = [10.0 + 0.01 * i for i in range(200)]
    path = tmp_path / "flat.xy"
    with path.open("w", encoding="utf-8") as fh:
        for value in x:
            fh.write(f"{value:.4f} 100.0\n")
    out = tmp_path / "pre"
    r = run_cli("cli_preprocess", [str(path), "--out", str(out),
                                   "--config", str(CONFIG_PATH)])
    assert r.returncode == 0
    sample_dir = next(p for p in out.iterdir() if p.is_dir())
    lines = (sample_dir / "peaks.csv").read_text(encoding="utf-8").splitlines()
    assert len(lines) == 1
    assert "two_theta_deg" in lines[0]


def test_full_unknown_composition_workflow(tmp_path):
    """Сценарий: состав неизвестен → поиск → уточнение → итоговый отчёт."""
    pre = tmp_path / "pre"
    an1 = tmp_path / "an1"
    ref = tmp_path / "ref"
    an2 = tmp_path / "an2"
    source = str(DATA_DIR / "demo_mix_70_30.xy")

    assert run_cli("cli_preprocess", [source, "--out", str(pre),
                                      "--config", str(CONFIG_PATH)]).returncode == 0
    assert run_cli("cli_analyze", [str(pre), "--out", str(an1), "--database", str(DB_PATH),
                                   "--config", str(CONFIG_PATH),
                                   "--identify-only"]).returncode == 0
    sample_dir = next(p for p in an1.iterdir() if p.is_dir())
    candidates = sample_dir / "candidates.json"
    assert candidates.exists()
    payload = json.loads(candidates.read_text(encoding="utf-8"))
    assert payload["status"] == "ok"
    assert {c["phase_id"] for c in payload["candidates"]} == {"SYN-NACL", "SYN-QZ"}
    for cand in payload["candidates"]:
        assert cand["hkl"], "кандидат должен содержать явный список hkl"
        assert cand["cell"], "кандидат должен содержать начальную ячейку"

    assert run_cli("cli_refine", [str(pre), "--out", str(ref), "--config", str(CONFIG_PATH),
                                  "--phases", str(candidates)]).returncode == 0
    assert run_cli("cli_analyze", [str(pre), "--out", str(an2), "--database", str(DB_PATH),
                                   "--config", str(CONFIG_PATH),
                                   "--refinement", str(ref)]).returncode == 0
    final = json.loads((an2 / sample_dir.name / "analysis.json").read_text(encoding="utf-8"))
    weights = {p["phase_id"]: p["quantification"]["w_percent"] for p in final["phases"]}
    assert abs(weights["SYN-NACL"] - 70.0) <= 5.0
    assert abs(weights["SYN-QZ"] - 30.0) <= 5.0


def test_known_candidates_workflow(tmp_path):
    """Сценарий: фазы-кандидаты известны → уточнение → анализ."""
    pre = tmp_path / "pre"
    ref = tmp_path / "ref"
    an = tmp_path / "an"
    source = str(DATA_DIR / "demo_mix_70_30.xy")
    model = str(Path(__file__).resolve().parents[1] / "examples" / "models" / "model_mix.json")
    assert run_cli("cli_preprocess", [source, "--out", str(pre),
                                      "--config", str(CONFIG_PATH)]).returncode == 0
    assert run_cli("cli_refine", [str(pre), "--out", str(ref), "--config", str(CONFIG_PATH),
                                  "--phases", model]).returncode == 0
    assert run_cli("cli_analyze", [str(pre), "--out", str(an), "--database", str(DB_PATH),
                                   "--config", str(CONFIG_PATH),
                                   "--refinement", str(ref)]).returncode == 0
    sample_dir = next(p for p in an.iterdir() if p.is_dir())
    final = json.loads((sample_dir / "analysis.json").read_text(encoding="utf-8"))
    weights = {p["phase_id"]: p["quantification"]["w_percent"] for p in final["phases"]}
    assert abs(weights["SYN-NACL"] - 70.0) <= 5.0
    assert abs(weights["SYN-QZ"] - 30.0) <= 5.0


def test_cli_overrides_config(tmp_path):
    """CLI переопределяет конфиг, конфиг — умолчания."""
    out = tmp_path / "pre"
    r = run_cli("cli_preprocess", [str(DATA_DIR / "demo_single_nacl.xy"), "--out", str(out),
                                   "--config", str(CONFIG_PATH),
                                   "--two-theta-min", "40", "--two-theta-max", "60",
                                   "--background-method", "snip"])
    assert r.returncode == 0
    sample_dir = next(p for p in out.iterdir() if p.is_dir())
    meta = json.loads((sample_dir / "preprocess.json").read_text(encoding="utf-8"))
    assert meta["background_method"] == "snip"
    assert meta["config"]["preprocess"]["two_theta_min_deg"] == 40
    assert meta["config"]["preprocess"]["two_theta_max_deg"] == 60
    rows = list(csv.DictReader((sample_dir / "profile.csv").open(encoding="utf-8")))
    assert float(rows[0]["two_theta_deg"]) >= 40
    assert float(rows[-1]["two_theta_deg"]) <= 60


def test_set_override_is_applied(tmp_path):
    out = tmp_path / "pre"
    r = run_cli("cli_preprocess", [str(DATA_DIR / "demo_single_nacl.xy"), "--out", str(out),
                                   "--config", str(CONFIG_PATH),
                                   "--set", "preprocess.peaks.min_height_fraction=0.5"])
    assert r.returncode == 0
    sample_dir = next(p for p in out.iterdir() if p.is_dir())
    meta = json.loads((sample_dir / "preprocess.json").read_text(encoding="utf-8"))
    assert meta["config"]["preprocess"]["peaks"]["min_height_fraction"] == 0.5


def test_same_file_name_in_different_directories_gets_different_ids(tmp_path):
    d1 = tmp_path / "dir1"
    d2 = tmp_path / "dir2"
    d1.mkdir()
    d2.mkdir()
    for directory in (d1, d2):
        rows = "".join(f"{10 + i * 0.05} {100 + i}\n" for i in range(200))
        (directory / "sample.xy").write_text(rows, encoding="utf-8")
    out = tmp_path / "pre"
    r = run_cli("cli_preprocess", [str(d1), str(d2), "--out", str(out),
                                   "--config", str(CONFIG_PATH)])
    assert r.returncode == 0
    rows = _summary(out)
    assert len(rows) == 2
    assert len({row["sample_id"] for row in rows}) == 2
    assert len(list((out).glob("*/profile.csv"))) == 2
