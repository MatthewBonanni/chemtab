"""Presumed PDFs: exact beta-PDF means of fields piecewise linear on a grid."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.special import betainc

Array = NDArray[np.float64]


def beta_weights(z: Array, mean: float, sz: float) -> Array:
    """Weights w with sum(w * phi) = the mean of phi over beta(z; mean, sz) for phi piecewise linear on z.

    sz is the normalized variance var / (mean (1 - mean)). On a segment [z_i, z_i+1] of width h,
    int phi P dz = (phi_i (z_i+1 dF - dG) + phi_i+1 (dG - z_i dF)) / h, with F(z) = I_z(a, b) the
    beta CDF and G(z) = mean I_z(a + 1, b) its first moment. sz = 0 is a delta at the mean; sz = 1,
    and means at 0 or 1, are deltas at z = 0 and z = 1 with weights 1 - mean and mean. Both
    segment integrals are nonnegative; they are clipped at zero against cancellation.
    """
    z = np.asarray(z, dtype=float)
    w = np.zeros_like(z)
    if sz <= 0.0:
        i = int(np.clip(np.searchsorted(z, mean, side="right") - 1, 0, len(z) - 2))
        t = (mean - z[i]) / (z[i + 1] - z[i])
        w[i], w[i + 1] = 1.0 - t, t
        return w
    if mean <= 0.0 or mean >= 1.0 or sz >= 1.0:
        w[0], w[-1] = 1.0 - mean, mean
        return w
    a = mean * (1.0 / sz - 1.0)
    b = (1.0 - mean) * (1.0 / sz - 1.0)
    F = betainc(a, b, z)
    G = mean * betainc(a + 1.0, b, z)
    dF, dG, h = np.diff(F), np.diff(G), np.diff(z)
    w[:-1] += np.maximum(z[1:] * dF - dG, 0.0) / h
    w[1:] += np.maximum(dG - z[:-1] * dF, 0.0) / h
    return w


def beta_matrix(z: Array, means: Array, sz: float) -> Array:
    """beta_weights for every mean: (len(means), len(z))."""
    return np.array([beta_weights(z, float(m), sz) for m in means])
