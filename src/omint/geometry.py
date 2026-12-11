"""Hyperbolic geometry on the native (polar) representation of the hyperbolic plane H².

Each node of the lipid–metabolite–protein network is embedded at polar coordinates
``(r, theta)``. The distance between two nodes follows the hyperbolic law of cosines::

    cosh d = cosh r1 cosh r2 - sinh r1 sinh r2 cos Δθ

Two formulas are provided:

* ``legacy`` — the expression above, exactly as the original R/Shiny app computed it.
  With radii around 19 the two products are ~1e16, so their difference suffers from
  catastrophic cancellation: errors of several units in ``cosh d`` for nearby nodes.
* ``stable`` — the algebraically identical half-distance form::

      sinh²(d / 2) = sinh²((r1 - r2) / 2) + sinh r1 sinh r2 sin²(Δθ / 2)

  Both terms are non-negative (no cancellation) and ``asinh`` is well conditioned near
  zero, unlike ``acosh`` near one, so even very close nodes keep full precision. Default.
"""

from __future__ import annotations

from enum import StrEnum

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]


class DistanceFormula(StrEnum):
    STABLE = "stable"
    LEGACY = "legacy"


def angular_separation(
    theta1: npt.ArrayLike,
    theta2: npt.ArrayLike,
    formula: DistanceFormula = DistanceFormula.STABLE,
) -> FloatArray:
    """Smallest angle between two directions in ``[0, 2π)``, in ``[0, π]``.

    The legacy expression ``π - |π - Δ|`` rounds tiny angles to a multiple of eps(π)
    (~4e-16); the stable one returns ``Δ`` itself whenever ``Δ <= π``.
    """
    diff = np.abs(np.asarray(theta1, dtype=np.float64) - np.asarray(theta2, dtype=np.float64))
    if formula is DistanceFormula.LEGACY:
        return np.asarray(np.pi - np.abs(np.pi - diff), dtype=np.float64)
    return np.asarray(np.where(diff <= np.pi, diff, 2.0 * np.pi - diff), dtype=np.float64)


def hyperbolic_distance(
    r1: npt.ArrayLike,
    theta1: npt.ArrayLike,
    r2: npt.ArrayLike,
    theta2: npt.ArrayLike,
    formula: DistanceFormula = DistanceFormula.STABLE,
) -> FloatArray:
    """Element-wise hyperbolic distance with NumPy broadcasting.

    Pass column vectors for one side and row vectors for the other to obtain a full
    pairwise distance matrix in one vectorised call.
    """
    r1a = np.asarray(r1, dtype=np.float64)
    r2a = np.asarray(r2, dtype=np.float64)
    delta = angular_separation(theta1, theta2, formula)

    if formula is DistanceFormula.LEGACY:
        cosh_d = np.cosh(r1a) * np.cosh(r2a) - np.sinh(r1a) * np.sinh(r2a) * np.cos(delta)
        distance = np.arccosh(np.maximum(cosh_d, 1.0))
    else:
        half_sq = (
            np.sinh((r1a - r2a) / 2.0) ** 2 + np.sinh(r1a) * np.sinh(r2a) * np.sin(delta / 2.0) ** 2
        )
        distance = 2.0 * np.arcsinh(np.sqrt(half_sq))
    # Identical points are exactly zero apart (mirrors the R implementation).
    identical = (r1a == r2a) & (delta == 0.0)
    return np.asarray(np.where(identical, 0.0, distance), dtype=np.float64)


def pairwise_distances(
    r_rows: FloatArray,
    theta_rows: FloatArray,
    r_cols: FloatArray,
    theta_cols: FloatArray,
    formula: DistanceFormula = DistanceFormula.STABLE,
) -> FloatArray:
    """Distance matrix of shape ``(len(r_rows), len(r_cols))``."""
    return hyperbolic_distance(
        r_rows[:, np.newaxis], theta_rows[:, np.newaxis], r_cols, theta_cols, formula
    )
