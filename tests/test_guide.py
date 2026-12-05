"""Согласованность инструкции (docs/USER_GUIDE_RU.md) с фактическим отчётом.

Проверяется, что числа, процитированные в разделе 4.9 инструкции, совпадают
с содержимым phases.csv, полученным тем же конвейером.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

import pytest

GUIDE = Path(__file__).resolve().parents[1] / "docs" / "USER_GUIDE_RU.md"


def _guide_numbers() -> dict[str, dict[str, float]]:
    """Разбирает таблицу «задано / получено / отклонение» из инструкции."""
    text = GUIDE.read_text(encoding="utf-8")
    rows = {}
    for match in re.finditer(
        r"\|\s*(Массовая доля `?([A-Z\-]+)`?|Параметр ячейки a.*?`?([A-Z\-]+)`?)\s*\|"
        r"[^|]*\|\s*\*\*([0-9,\.]+)\s*(%|[Åнм]|10⁻⁴)\*\*\s*\|",
        text,
    ):
        key = match.group(2) or match.group(3)
        rows.setdefault(key, {})[match.group(1).split()[0].lower()] = match.group(4)
    return rows


def test_guide_exists_and_links():
    readme = (Path(__file__).resolve().parents[1] / "README.md").read_text(encoding="utf-8")
    assert "docs/USER_GUIDE_RU.md" in readme
    assert GUIDE.exists()


def test_guide_quick_start_mentions_all_three_programs():
    text = GUIDE.read_text(encoding="utf-8")
    assert "xrd-preprocess" in text
    assert "xrd-refine" in text
    assert "xrd-analyze" in text
    for stage in ("out\\pre", "out\\an_ident", "out\\ref", "out\\an"):
        assert stage in text


def test_guide_section_49_matches_report(pipeline):
    """Числа из раздела 4.9 совпадают с phases.csv."""
    sample_id = pipeline["mix_id"]
    rows = list(csv.DictReader(
        (pipeline["an"] / sample_id / "phases.csv").open(encoding="utf-8")))
    by_id = {row["phase_id"]: row for row in rows}
    assert set(by_id) == {"SYN-NACL", "SYN-QZ"}

    text = GUIDE.read_text(encoding="utf-8")
    for phase_id, row in by_id.items():
        pattern = re.compile(
            rf"{phase_id}\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+"
            rf"([0-9.]+)\s+([0-9.e\-]+)")
        match = pattern.search(text)
        assert match, f"в разделе 4.9 нет строки для {phase_id}"
        values = {
            "w_percent": float(match.group(1)),
            "score": float(match.group(2)),
            "a": float(match.group(3)),
            "volume": float(match.group(4)),
            "size": float(match.group(5)),
            "strain": float(match.group(6)),
        }
        assert values["w_percent"] == pytest.approx(float(row["w_percent"]), abs=0.01)
        assert values["score"] == pytest.approx(float(row["score"]), abs=0.01)
        assert values["a"] == pytest.approx(float(row["a"]), abs=0.001)
        assert values["volume"] == pytest.approx(float(row["volume_A3"]), abs=0.01)
        assert values["size"] == pytest.approx(float(row["size_nm"]), abs=0.01)
        assert values["strain"] == pytest.approx(float(row["strain"]), rel=1e-3)


def test_guide_reports_r_factors(pipeline):
    import json

    refinement = json.loads(
        (pipeline["ref"] / pipeline["mix_id"] / "refinement.json").read_text(encoding="utf-8"))
    text = GUIDE.read_text(encoding="utf-8")
    rwp = refinement["r_factors"]["Rwp"]
    assert f"{rwp * 100:.2f}".replace(".", ",") in text
    gof = refinement["r_factors"]["GOF"]
    assert f"{gof:.3f}".replace(".", ",") in text
