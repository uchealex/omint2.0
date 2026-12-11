from __future__ import annotations

import numpy as np
import pytest

from omint.geometry import (
    DistanceFormula,
    angular_separation,
    hyperbolic_distance,
    pairwise_distances,
)

FORMULAS = list(DistanceFormula)


@pytest.mark.parametrize("formula", FORMULAS)
def test_angular_separation_wraps_around(formula: DistanceFormula) -> None:
    assert angular_separation(0.1, 2 * np.pi - 0.1, formula) == pytest.approx(0.2)
    assert angular_separation(0.0, np.pi, formula) == pytest.approx(np.pi)
    assert angular_separation(1.0, 1.0, formula) == 0.0


def test_stable_angular_separation_keeps_tiny_angles_exact() -> None:
    assert angular_separation(0.0, 1e-12) == 1e-12
    assert angular_separation(0.0, 1e-12, DistanceFormula.LEGACY) != 1e-12


@pytest.mark.parametrize("formula", FORMULAS)
def test_same_angle_is_radial_difference(formula: DistanceFormula) -> None:
    assert hyperbolic_distance(1.0, 0.3, 4.0, 0.3, formula) == pytest.approx(3.0)


@pytest.mark.parametrize("formula", FORMULAS)
def test_opposite_angles_pass_through_origin(formula: DistanceFormula) -> None:
    assert hyperbolic_distance(2.0, 0.0, 3.0, np.pi, formula) == pytest.approx(5.0)


@pytest.mark.parametrize("formula", FORMULAS)
def test_identical_points_are_zero(formula: DistanceFormula) -> None:
    assert hyperbolic_distance(18.5, 2.79, 18.5, 2.79, formula) == 0.0


@pytest.mark.parametrize("formula", FORMULAS)
def test_symmetry_and_non_negativity(formula: DistanceFormula) -> None:
    rng = np.random.default_rng(0)
    r1, r2 = rng.uniform(0, 20, 500), rng.uniform(0, 20, 500)
    t1, t2 = rng.uniform(0, 2 * np.pi, 500), rng.uniform(0, 2 * np.pi, 500)
    d12 = hyperbolic_distance(r1, t1, r2, t2, formula)
    np.testing.assert_array_equal(d12, hyperbolic_distance(r2, t2, r1, t1, formula))
    assert (d12 >= 0).all()


def test_triangle_inequality() -> None:
    rng = np.random.default_rng(1)
    r = rng.uniform(0, 10, (3, 1000))
    t = rng.uniform(0, 2 * np.pi, (3, 1000))
    ab = hyperbolic_distance(r[0], t[0], r[1], t[1])
    bc = hyperbolic_distance(r[1], t[1], r[2], t[2])
    ac = hyperbolic_distance(r[0], t[0], r[2], t[2])
    assert (ac <= ab + bc + 1e-9).all()


def test_formulas_agree_when_well_conditioned() -> None:
    rng = np.random.default_rng(2)
    r1, r2 = rng.uniform(0, 8, 1000), rng.uniform(0, 8, 1000)
    t1, t2 = rng.uniform(0, 2 * np.pi, 1000), rng.uniform(0, 2 * np.pi, 1000)
    np.testing.assert_allclose(
        hyperbolic_distance(r1, t1, r2, t2, DistanceFormula.STABLE),
        hyperbolic_distance(r1, t1, r2, t2, DistanceFormula.LEGACY),
        rtol=1e-6,
        atol=1e-6,
    )


def test_stable_formula_avoids_cancellation_at_network_scale() -> None:
    """At r ≈ 19 (typical in the Omint embedding) the legacy formula breaks down for close nodes.

    For equal radii the exact distance is ``2 asinh(sinh r · sin(Δθ/2))``.
    """
    r, dtheta = 19.0, 1e-8
    exact = 2 * np.arcsinh(np.sinh(r) * np.sin(dtheta / 2))
    stable = hyperbolic_distance(r, 0.0, r, dtheta, DistanceFormula.STABLE)
    legacy = hyperbolic_distance(r, 0.0, r, dtheta, DistanceFormula.LEGACY)
    assert stable == pytest.approx(exact, rel=1e-10)
    assert abs(legacy - exact) > 0.1 * exact


def test_pairwise_shape_and_values() -> None:
    rows_r, rows_t = np.array([1.0, 2.0]), np.zeros(2)
    cols_r, cols_t = np.array([1.0, 3.0, 6.0]), np.zeros(3)
    matrix = pairwise_distances(rows_r, rows_t, cols_r, cols_t)
    assert matrix.shape == (2, 3)
    np.testing.assert_allclose(matrix, [[0, 2, 5], [1, 1, 4]], atol=1e-9)
