import numpy as np
import pytest

from rates.curve import bootstrap
from rates.hull_white import HullWhite, bachelier_vol

TEN = np.array([1 / 12, 0.25, 0.5, 1, 2, 3, 5, 7, 10, 20, 30])
PAR = np.array([4.29, 4.37, 4.55, 4.69, 4.74, 4.72, 4.73, 4.80, 4.88, 5.30, 5.26]) / 100


@pytest.fixture(scope="module")
def hw():
    return HullWhite(bootstrap(TEN, PAR), a=0.05, sigma=0.009)


def test_tree_reprices_discount_curve(hw):
    tr = hw.tree(5.0, 24)
    # value of 1 paid at 5y by backward induction = P(0,5)
    V = np.ones(tr["j"].size)
    for m in range(tr["N"] - 1, -1, -1):
        V = hw._step_back(tr, m, V)
    assert abs(V[tr["jmax"]] - hw.P(5.0)) < 1e-10


def test_put_call_parity(hw):
    T, S, K = 2.0, 5.0, 0.88
    c, p = hw.zcb_option(T, S, K, "call"), hw.zcb_option(T, S, K, "put")
    assert np.isclose(c - p, hw.P(S) - K * hw.P(T), atol=1e-12)


def test_tree_matches_analytic_zcb_option(hw):
    T, S = 2.0, 7.0
    K = float(hw.P(S) / hw.P(T))
    assert abs(hw.tree_zcb_option(T, S, K, "put", 96) / hw.zcb_option(T, S, K, "put") - 1) < 0.01


def test_tree_matches_jamshidian_and_bermudan_is_worth_more(hw):
    K = hw.swap_rate(1.0, 6.0)
    an = hw.swaption(1.0, 5.0, K)
    eu = hw.tree_swaption(1.0, 5.0, K, steps_per_year=96)
    be = hw.tree_swaption(1.0, 5.0, K, bermudan=True, steps_per_year=96)
    assert abs(eu / an - 1) < 0.01
    assert be > eu


def test_bachelier_roundtrip():
    from scipy.stats import norm
    F, K, T, v, A = 0.045, 0.045, 2.0, 0.009, 3.0
    price = A * v * np.sqrt(T) * norm.pdf(0)
    assert np.isclose(bachelier_vol(price, F, K, T, A), v)
