"""Principal components of daily yield-curve changes."""
from __future__ import annotations

import numpy as np


def pca(dX: np.ndarray, k: int = 3):
    """PCA on the covariance of changes (rows = days, columns = maturities).

    Returns (explained share of variance for all components, loadings[:, :k]).
    Signs are fixed so results are comparable across samples:
      PC1 (level)     average loading > 0
      PC2 (slope)     last minus first loading > 0 (long end up)
      PC3 (curvature) middle loading > average of the two ends (belly up)
    """
    dX = np.asarray(dX, float)
    cov = np.cov(dX - dX.mean(0), rowvar=False)
    val, vec = np.linalg.eigh(cov)
    order = np.argsort(val)[::-1]
    val, vec = val[order], vec[:, order]
    vec = vec[:, :k].copy()
    m = vec.shape[0] // 2
    tests = [lambda v: v.mean(), lambda v: v[-1] - v[0], lambda v: v[m] - 0.5 * (v[0] + v[-1])]
    for j in range(min(k, 3)):
        if tests[j](vec[:, j]) < 0:
            vec[:, j] *= -1
    return val / val.sum(), vec


def cosine(a, b) -> float:
    """|cos| of the angle between two loading vectors (1 = same shape)."""
    return float(abs(np.dot(a, b)) / (np.linalg.norm(a) * np.linalg.norm(b)))
