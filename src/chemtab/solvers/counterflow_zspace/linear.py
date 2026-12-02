"""The flamelet Jacobian as a block-tridiagonal matrix, and its block LU factorization, bordered by a
row and a column for pseudo-arclength continuation."""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from numpy.typing import NDArray
from scipy.linalg.lapack import dgetrf as getrf
from scipy.linalg.lapack import dgetri as getri
from scipy.linalg.lapack import dgetrs as getrs

Array = NDArray[np.float64]


class BlockTridiagonal:
    """A block-tridiagonal matrix whose off-diagonal blocks are multiples of the identity: diagonal
    blocks D (n, K, K), lower[i] I in block row i + 1 and column i, upper[i] I in block row i and
    column i + 1."""

    def __init__(self, D: Array, lower: Array, upper: Array):
        self.D, self.lower, self.upper = D, lower, upper
        self.n, self.K = D.shape[0], D.shape[1]
        self.shape = (self.n * self.K, self.n * self.K)

    def shifted(self, s: float) -> BlockTridiagonal:
        """The matrix plus s I."""
        return BlockTridiagonal(self.D + s * np.eye(self.K), self.lower, self.upper)

    def tocsc(self) -> sp.csc_matrix:
        """The sparse matrix."""
        n, K = self.n, self.K
        node = np.arange(n)[:, None, None] * K
        rows = np.broadcast_to(node + np.arange(K)[None, :, None], (n, K, K))
        cols = np.broadcast_to(node + np.arange(K)[None, None, :], (n, K, K))
        lo = (np.arange(1, n)[:, None] * K + np.arange(K)).ravel()
        up = (np.arange(n - 1)[:, None] * K + np.arange(K)).ravel()
        return sp.csc_matrix(
            (
                np.concatenate([self.D.ravel(), np.repeat(self.lower, K), np.repeat(self.upper, K)]),
                (np.concatenate([rows.ravel(), lo, up]), np.concatenate([cols.ravel(), lo - K, up + K])),
            ),
            shape=self.shape,
        )

    def toarray(self) -> Array:
        """The dense matrix."""
        return np.asarray(self.tocsc().toarray())

    def factor(self, border: tuple[Array, Array, float] | None = None) -> BlockLU:
        """The LU factorization of the matrix, or with border = (column, row, corner) of the bordered
        matrix [[A, column], [row^T, corner]]."""
        return BlockLU(self, border)


class BlockLU:
    """Block LU of a BlockTridiagonal by block Thomas elimination, the border eliminated with it.

    With a border, the last block is factored together with the border's row and column, where the
    singularity of the matrix at a turning point appears, so the bordered system stays solvable there.
    Pivoting is within the blocks (LAPACK getrf).
    """

    def __init__(self, A: BlockTridiagonal, border: tuple[Array, Array, float] | None):
        n, K = A.n, A.K
        self.A, self.bordered = A, border is not None
        self.lu: list[tuple[Array, Array]] = []
        if border is not None:
            b = np.array(border[0], dtype=float).reshape(n, K)
            c = np.array(border[1], dtype=float).reshape(n, K)
            d = float(border[2])
            self.b, self.w = b, np.empty((n - 1, K))
        P = A.D[0]
        for i in range(n - 1):
            lu, piv, _ = getrf(P)
            self.lu.append((lu, piv))
            P_inv, _ = getri(lu, piv)
            if border is not None:
                b[i + 1] -= A.lower[i] * (P_inv @ b[i])
                self.w[i] = c[i] @ P_inv
                c[i + 1] -= A.upper[i] * self.w[i]
                d -= float(self.w[i] @ b[i])
            P = A.D[i + 1] - (A.lower[i] * A.upper[i]) * P_inv
        if border is not None:
            P = np.block([[P, b[n - 1][:, None]], [c[n - 1][None, :], np.array([[d]])]])
        lu, piv, _ = getrf(P)
        self.last = (lu, piv)

    def solve(self, rhs: Array) -> Array:
        """The solution of the (bordered) system for a right-hand side of length N (N + 1 bordered)."""
        A = self.A
        n, K = A.n, A.K
        rhs = np.asarray(rhs, dtype=float)
        y = rhs[: n * K].reshape(n, K).copy()
        g = float(rhs[-1]) if self.bordered else 0.0
        for i in range(n - 1):
            y[i + 1] -= A.lower[i] * getrs(*self.lu[i], y[i])[0]
            if self.bordered:
                g -= float(self.w[i] @ y[i])
        x = np.empty((n, K))
        if self.bordered:
            last = getrs(*self.last, np.concatenate([y[-1], [g]]))[0]
            x[-1], lam = last[:-1], last[-1]
        else:
            x[-1], lam = getrs(*self.last, y[-1])[0], 0.0
        for i in range(n - 2, -1, -1):
            r = y[i] - A.upper[i] * x[i + 1]
            if self.bordered:
                r = r - lam * self.b[i]
            x[i] = getrs(*self.lu[i], r)[0]
        return np.concatenate([x.ravel(), [lam]]) if self.bordered else x.ravel()
