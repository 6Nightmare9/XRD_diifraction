"""Кристаллография и профильные функции."""

from __future__ import annotations

import math

import numpy as np
import pytest

from xrdtoolkit.utils import trapezoid

from xrdtoolkit.crystal import (
    cell_parameters,
    cell_volume,
    d_spacing,
    metric_tensor,
    multiplicity,
    pseudo_voigt,
    reflection_allowed,
    two_theta_bragg,
    thompson_cox_hastings,
)


def test_cubic_d_spacing():
    d = d_spacing("cubic", {"a": 5.64}, (1, 1, 1))
    assert d == pytest.approx(5.64 / math.sqrt(3), rel=1e-12)
    assert d_spacing("cubic", {"a": 5.64}, (2, 0, 0)) == pytest.approx(2.82, rel=1e-12)


def test_tetragonal_and_hexagonal_d_spacing():
    d = d_spacing("tetragonal", {"a": 4.0, "c": 9.0}, (1, 0, 1))
    assert d == pytest.approx(1.0 / math.sqrt(1 / 16 + 1 / 81), rel=1e-12)
    d = d_spacing("hexagonal", {"a": 3.0, "c": 5.0}, (1, 0, 0))
    assert d == pytest.approx(3.0 / math.sqrt(4 / 3), rel=1e-12)
    d = d_spacing("hexagonal", {"a": 3.0, "c": 5.0}, (0, 0, 2))
    assert d == pytest.approx(2.5, rel=1e-12)


def test_bragg_round_trip():
    lam = 1.5406
    for d in (1.5, 2.0, 3.25, 5.0):
        two_theta = two_theta_bragg(d, lam)
        assert two_theta is not None
        theta = math.radians(two_theta / 2)
        assert lam / (2 * math.sin(theta)) == pytest.approx(d, rel=1e-12)


def test_bragg_returns_none_for_unobservable():
    assert two_theta_bragg(0.5, 1.5406) is None


def test_cell_volume_and_parameters():
    v = cell_volume("cubic", {"a": 5.0})
    assert v == pytest.approx(125.0, rel=1e-12)
    params = cell_parameters("hexagonal", {"a": 3.0, "c": 5.0})
    assert params["gamma"] == 120.0
    assert params["b"] == 3.0


def test_metric_tensor_is_symmetric_positive():
    g = metric_tensor("orthorhombic", {"a": 4.0, "b": 5.0, "c": 6.0})
    assert np.allclose(g, g.T)
    assert np.all(np.linalg.eigvalsh(g) > 0)


def test_systematic_absences():
    assert reflection_allowed((1, 1, 1), centering="F")
    assert not reflection_allowed((1, 1, 0), centering="F")
    assert reflection_allowed((1, 1, 0), centering="P")
    assert reflection_allowed((1, 1, 0), centering="I")
    assert not reflection_allowed((1, 0, 0), centering="I")
    assert reflection_allowed((0, 1, 2), centering="R")
    assert not reflection_allowed((1, 0, 0), centering="R")
    # алмазное правило: все нечётные — разрешены, все чётные — при h+k+l = 4n
    assert reflection_allowed((1, 1, 1), centering="F", extinction="diamond")
    assert reflection_allowed((2, 2, 0), centering="F", extinction="diamond")
    assert not reflection_allowed((2, 2, 2), centering="F", extinction="diamond")
    assert not reflection_allowed((2, 1, 0), centering="F", extinction="diamond")


def test_multiplicity():
    assert multiplicity((1, 1, 1), "cubic") == 8
    assert multiplicity((2, 0, 0), "cubic") == 6
    assert multiplicity((1, 1, 0), "cubic") == 12
    assert multiplicity((3, 1, 1), "cubic") == 24
    assert multiplicity((3, 2, 1), "cubic") == 48


def test_pseudo_voigt_unit_area_and_fwhm():
    x = np.linspace(-200, 200, 400001)
    p = pseudo_voigt(x, 0.0, 0.4, 0.5)
    area = trapezoid(p, x)
    assert area == pytest.approx(1.0, rel=1e-3)
    half = 0.5 * p.max()
    above = x[p >= half]
    assert (above[-1] - above[0]) == pytest.approx(0.4, rel=0.02)


def test_tch_unit_area_fwhm_and_difference():
    x = np.linspace(-200, 200, 400001)
    pv = pseudo_voigt(x, 0.0, 0.4, 0.5)
    tch = thompson_cox_hastings(x, 0.0, 0.4, 0.5)
    assert trapezoid(tch, x) == pytest.approx(1.0, rel=1e-3)
    half = 0.5 * tch.max()
    above = x[tch >= half]
    assert (above[-1] - above[0]) == pytest.approx(0.4, rel=0.03)
    # профили различаются (у TCH иная нормировка смешивания)
    assert not np.allclose(pv, tch)


def test_tch_is_positive_and_symmetric():
    x = np.linspace(-3, 3, 6001)
    p = thompson_cox_hastings(x, 0.0, 0.3, 0.5)
    assert np.all(p >= 0)
    assert p[0] == pytest.approx(p[-1], rel=1e-9)
