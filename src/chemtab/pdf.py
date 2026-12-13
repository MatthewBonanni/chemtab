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
    return np.asarray(beta_matrix(z, np.array([mean], dtype=float), sz)[0], dtype=float)


def beta_matrix(z: Array, means: Array, sz: float) -> Array:
    """beta_weights for every mean: (len(means), len(z))."""
    z = np.asarray(z, dtype=float)
    means = np.asarray(means, dtype=float)
    w = np.zeros((len(means), len(z)))
    rows = np.arange(len(means))
    if sz <= 0.0:
        i = np.clip(np.searchsorted(z, means, side="right") - 1, 0, len(z) - 2)
        t = (means - z[i]) / (z[i + 1] - z[i])
        w[rows, i], w[rows, i + 1] = 1.0 - t, t
        return w
    edge = (means <= 0.0) | (means >= 1.0) | (sz >= 1.0)
    w[edge, 0], w[edge, -1] = 1.0 - means[edge], means[edge]
    m = means[~edge][:, None]
    if len(m) == 0:
        return w
    a = m * (1.0 / sz - 1.0)
    b = (1.0 - m) * (1.0 / sz - 1.0)
    F = betainc(a, b, z)
    G = m * betainc(a + 1.0, b, z)
    dF, dG, h = np.diff(F, axis=1), np.diff(G, axis=1), np.diff(z)
    inner = np.zeros((len(m), len(z)))
    inner[:, :-1] += np.maximum(z[1:] * dF - dG, 0.0) / h
    inner[:, 1:] += np.maximum(dG - z[:-1] * dF, 0.0) / h
    w[~edge] = inner
    return w
