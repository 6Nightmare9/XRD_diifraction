"""Данные сопоставления в стиле Match!: загрузка результатов конвейера.

Тесты не требуют дисплея: проверяется только чтение файлов и пересчёт
значений, которые показывает окно.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from xrdtoolkit.desktop.match_data import (
    LAYER_COLORS,
    MatchData,
    load_match_data,
    to_float,
    to_int,
)

PROFILE_HEADER = ("two_theta_deg,intensity_raw,intensity_sigma,background,"
                  "intensity_corrected,intensity_detection")
PHASES_HEADER = ("phase_id,name,source,w_percent,quant_method,quant_status,quant_reason,"
                 "scale,rir,score,n_matched,n_exclusive_lines,cell_source,cell_status,"
                 "cell_reason,a,b,c,alpha,beta,gamma,volume_A3,size_nm,size_method,"
                 "size_reason,strain,strain_method,strain_reason,doc_percent,notes")
REFLECTIONS_HEADER = ("phase_id,h,k,l,two_theta_calc_deg,d_A,intensity_integrated,"
                       "fwhm_deg,overlap_group,intensity_status,group_intensity_total,"
                       "group_relative_intensity,multiplicity,below_output_threshold")
MATCHED_HEADER = ("phase_id,obs_two_theta_deg,ref_two_theta_deg,delta_deg,h,k,l,d_A,"
                  "obs_intensity,obs_area,ref_intensity,exclusive,used_for_scale")
FIT_HEADER = ("two_theta_deg,intensity_observed,background,intensity_crystal,"
              "intensity_calculated,residual")


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _make_result(root: Path, *, with_refinement: bool = True) -> Path:
    """Готовит каталог результатов, как его оставляет конвейер."""
    _write(root / "pre" / "profile.csv",
           PROFILE_HEADER + "\n"
           "10,100,10,90,10,9\n"
           "20,300,17,95,205,200\n"
           "30,120,11,100,20,18\n")
    _write(root / "pre" / "preprocess.json",
           json.dumps({"wavelength_A": 1.5406, "sample_id": "sample-1"}))
    _write(root / "an" / "phases.csv",
           PHASES_HEADER + "\n"
           "SYN-NACL,синтетический NaCl,SYNTHETIC,70.5,rir,ok,,13.9,100,84.2,8,8,"
           "refinement,refined,,5.64,5.64,5.64,90,90,90,179.4,54.9,scherrer,,0.0,"
           "williamson_hall,,\n"
           "SYN-QZ,синтетический цинковый блеск,SYNTHETIC,29.5,rir,ok,,2.7,46,71.7,3,2,"
           "refinement,refined,,5.41,5.41,5.41,90,90,90,158.2,55.4,scherrer,,0.0,"
           "williamson_hall,,\n")
    _write(root / "an" / "candidates.json", json.dumps({
        "sample_id": "sample-1",
        "wavelength_A": 1.5406,
        "candidates": [
            {"phase_id": "SYN-NACL", "name": "синтетический NaCl", "score": 84.2,
             "matched_lines": [{"obs_two_theta_deg": 27.37}], "rir": 100.0,
             "reference_source": "SYNTHETIC", "cell": {"a": 5.64}},
            {"phase_id": "SYN-QZ", "name": "синтетический цинковый блеск", "score": 71.7,
             "matched_lines": [{"obs_two_theta_deg": 28.56}], "rir": 46.0},
        ],
        "alternatives": [
            {"phase_id": "SYN-HEX", "name": "посторонняя фаза", "score": 12.0,
             "n_matched": 1},
        ],
    }, ensure_ascii=False))
    if with_refinement:
        _write(root / "ref" / "reflections.csv",
               REFLECTIONS_HEADER + "\n"
               "SYN-NACL,1,1,1,27.3667,3.25621,1390.65,0.15,g1,individual,1390.65,1,8,false\n"
               "SYN-NACL,2,0,0,31.7,2.82,400.0,0.15,g2,individual,400.0,0.29,6,false\n"
               "SYN-QZ,1,1,1,28.5607,3.12274,266.4,0.15,g3,individual,266.4,1,8,false\n")
        _write(root / "ref" / "fit.csv",
               FIT_HEADER + "\n10,10,0,0,12,-2\n20,205,0,0,198,7\n30,20,0,0,24,-4\n")
        _write(root / "ref" / "refinement.json", json.dumps({"converged": True}))
    else:
        _write(root / "an" / "matched_lines.csv",
               MATCHED_HEADER + "\n"
               "SYN-NACL,27.37,27.3667,0.0033,1,1,1,3.25621,100,900,1000,true,true\n")
    return root


# --- разбор чисел -----------------------------------------------------------

def test_to_float_handles_ru_format_and_garbage():
    assert to_float("12,5") == pytest.approx(12.5)
    assert to_float(" 3.25 ") == pytest.approx(3.25)
    assert to_float("nan") is None
    assert to_float("") is None
    assert to_float(None, 1.0) == 1.0
    assert to_float(4) == pytest.approx(4.0)


def test_to_int_rounds():
    assert to_int("7.6") == 8
    assert to_int("", 3) == 3
    assert to_int("abc", 0) == 0


# --- загрузка ---------------------------------------------------------------

def test_load_match_data_reads_profile_phases_and_lines(tmp_path):
    data = load_match_data(_make_result(tmp_path / "sample"))
    assert data.wavelength == pytest.approx(1.5406)
    assert data.x == [10.0, 20.0, 30.0]
    assert data.y == [10.0, 205.0, 20.0]
    assert data.calculated == [12.0, 198.0, 24.0]
    assert data.has_refinement is True
    assert [phase.phase_id for phase in data.phases] == ["SYN-NACL", "SYN-QZ"]
    assert data.phases[0].weight == pytest.approx(70.5)
    assert data.phases[0].score == pytest.approx(84.2)
    assert data.phases[0].rir == pytest.approx(100.0)
    assert data.phases[0].lines[0].two_theta == pytest.approx(27.3667)
    assert data.phases[0].lines[0].d == pytest.approx(3.25621)
    assert data.phases[0].lines[0].hkl == "(111)"
    assert data.phases[0].color == LAYER_COLORS[0]
    assert data.phases[1].color == LAYER_COLORS[1]


def test_load_match_data_reads_candidates_with_alternatives(tmp_path):
    data = load_match_data(_make_result(tmp_path / "sample"))
    accepted = [c for c in data.candidates if c.accepted]
    rejected = [c for c in data.candidates if not c.accepted]
    assert [c.phase_id for c in accepted] == ["SYN-NACL", "SYN-QZ"]
    assert [c.phase_id for c in rejected] == ["SYN-HEX"]
    assert rejected[0].score == pytest.approx(12.0)
    assert rejected[0].n_matched == 1
    assert accepted[0].cell["a"] == pytest.approx(5.64)


def test_load_match_data_without_refinement_uses_matched_lines(tmp_path):
    data = load_match_data(_make_result(tmp_path / "sample", with_refinement=False))
    assert data.has_refinement is False
    assert data.calculated == []
    nacl = data.phases[0]
    assert nacl.lines
    assert nacl.lines[0].two_theta == pytest.approx(27.3667)
    assert nacl.lines[0].hkl == "(111)"


def test_load_match_data_reports_missing_result_dir(tmp_path):
    data = load_match_data(tmp_path / "нет-такой-папки")
    assert isinstance(data, MatchData)
    assert data.x == []
    assert data.notes
    assert "не найден" in data.notes[0]


def test_load_match_data_notes_missing_phases(tmp_path):
    root = tmp_path / "sample"
    _write(root / "pre" / "profile.csv", PROFILE_HEADER + "\n10,100,10,90,10,9\n")
    data = load_match_data(root)
    assert data.x == [10.0]
    assert any("Фазы не определены" in note for note in data.notes)


def test_visible_phases_respects_flag():
    data = MatchData()
    from xrdtoolkit.desktop.match_data import MatchPhase

    first = MatchPhase(phase_id="A")
    second = MatchPhase(phase_id="B", visible=False)
    data.phases.extend([first, second])
    assert [phase.phase_id for phase in data.visible_phases()] == ["A"]
