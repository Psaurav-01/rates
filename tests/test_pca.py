import numpy as np

from rates.pca import cosine, pca


def test_recovers_planted_level_factor():
    rng = np.random.default_rng(0)
    level = np.ones(8) / np.sqrt(8)
    X = rng.normal(size=(2000, 1)) * 10 @ level[None, :] + rng.normal(size=(2000, 8)) * 0.5
    share, vec = pca(X, 1)
    assert share[0] > 0.95
    assert cosine(vec[:, 0], level) > 0.999
    assert vec[:, 0].mean() > 0


def test_shares_sum_to_one_and_vectors_orthonormal():
    X = np.random.default_rng(1).normal(size=(500, 6))
    share, vec = pca(X, 3)
    assert np.isclose(share.sum(), 1)
    assert np.allclose(vec.T @ vec, np.eye(3), atol=1e-10)
