"""Общие фикстуры тестов: пути проекта, синтетика и кэшированный прогон конвейера."""

from __future__ import annotations

import json
import subprocess
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "examples" / "data"
TRUTH_PATH = DATA_DIR / "truth.json"
CONFIG_PATH = ROOT / "examples" / "config_example.json"
DB_PATH = ROOT / "data" / "reference_db.csv"
MODELS = ROOT / "examples" / "models"


@pytest.fixture(scope="session")
def root() -> Path:
    return ROOT


@pytest.fixture(scope="session")
def truth() -> dict:
    return json.loads(TRUTH_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="session")
def sample_ids() -> dict:
    """Соответствие «имя образца → sample_id» (как их назначает xrdtoolkit)."""
    from xrdtoolkit.utils import make_sample_id

    out = {}
    for path in sorted(DATA_DIR.glob("*.xy")):
        out[path.stem] = make_sample_id(path, DATA_DIR)
    return out


def run_cli(module: str, args: list[str]) -> subprocess.CompletedProcess:
    """Запускает CLI как подпроцесс (проверяется именно интерфейс командной строки).

    Системное окружение сохраняется: на Windows подмена PATH и HOME
    ломала кодировку консоли, и справка падала с UnicodeEncodeError на
    символе «θ». PYTHONIOENCODING=UTF-8 задаёт кодировку вывода явно.
    """
    cmd = [sys.executable, "-m", f"xrdtoolkit.{module}"] + args
    env = os.environ.copy()
    env["PYTHONPATH"] = str(ROOT)
    env["MPLBACKEND"] = "Agg"
    env["PYTHONIOENCODING"] = "utf-8"
    return subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True,
                          env=env, encoding="utf-8", errors="replace")


@pytest.fixture(scope="session")
def pipeline(tmp_path_factory) -> dict:
    """Один прогон конвейера на демонстрационных данных (демонстрация + смесь)."""
    out = tmp_path_factory.mktemp("xrd_pipeline")
    pre = out / "pre"
    ref = out / "ref"
    an = out / "an"

    sources = [
        DATA_DIR / "demo_single_nacl.xy",
        DATA_DIR / "demo_mix_70_30.xy",
        DATA_DIR / "demo_mixed_amorphous.xy",
    ]
    r = run_cli("cli_preprocess", [str(sources[0]), "--out", str(pre),
                                   "--config", str(CONFIG_PATH)])
    assert r.returncode == 0, r.stderr
    r = run_cli("cli_preprocess", [str(sources[1]), "--out", str(pre),
                                   "--config", str(CONFIG_PATH)])
    assert r.returncode == 0, r.stderr
    r = run_cli("cli_preprocess", [str(sources[2]), "--out", str(pre),
                                   "--config", str(CONFIG_PATH)])
    assert r.returncode == 0, r.stderr

    r = run_cli("cli_analyze", [str(pre), "--out", str(out / "an_ident"),
                                "--config", str(CONFIG_PATH), "--database", str(DB_PATH),
                                "--identify-only"])
    assert r.returncode == 0, r.stderr

    # уточнение по автоматически сохранённым кандидатам (сценарий «состав неизвестен»)
    from xrdtoolkit.utils import make_sample_id

    mix_id = make_sample_id(sources[1], DATA_DIR)
    single_id = make_sample_id(sources[0], DATA_DIR)
    amorphous_id = make_sample_id(sources[2], DATA_DIR)
    candidates_mix = out / "an_ident" / mix_id / "candidates.json"
    candidates_single = out / "an_ident" / single_id / "candidates.json"
    candidates_amorphous = out / "an_ident" / amorphous_id / "candidates.json"

    r = run_cli("cli_refine", [str(pre), "--out", str(ref), "--config", str(CONFIG_PATH),
                                "--phases", str(candidates_mix)])
    assert r.returncode == 0, r.stderr

    r = run_cli("cli_analyze", [str(pre), "--out", str(an), "--config", str(CONFIG_PATH),
                                "--database", str(DB_PATH), "--refinement", str(ref)])
    assert r.returncode == 0, r.stderr

    return {
        "pre": pre, "ref": ref, "an": an, "out": out,
        "mix_id": mix_id, "single_id": single_id, "amorphous_id": amorphous_id,
        "candidates_mix": candidates_mix,
        "candidates_single": candidates_single,
        "candidates_amorphous": candidates_amorphous,
    }
