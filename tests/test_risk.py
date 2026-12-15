import numpy as np

from rates.curve import ZeroCurve, bootstrap, model_par_yields
from rates.risk import duration_convexity, key_rate_dv01, par_bond, price, shape_dv01

TEN = np.array([1 / 12, 0.25, 0.5, 1, 2, 3, 5, 7, 10, 20, 30])


def flat(r):
    return ZeroCurve(TEN, np.full(TEN.size, r), "linear_zero")


def test_par_bond_prices_at_100():
    par = np.array([4.3, 4.35, 4.5, 4.6, 4.2, 4.0, 3.9, 4.0, 4.2, 4.7, 4.6]) / 100
    c = bootstrap(TEN, par, "pchip_zero")
    t, cf = par_bond(10, par[8])
    assert abs(price(c, t, cf) - 100) < 1e-8


def test_zero_coupon_duration_equals_maturity():
    t, cf = np.array([7.0]), np.array([100.0])
    d, cx = duration_convexity(flat(0.04), t, cf)
    assert np.isclose(d, 7.0, atol=1e-6)
    assert np.isclose(cx, 49.0, atol=1e-3)


def test_dv01_matches_duration():
    c = flat(0.04)
    t, cf = par_bond(10, 0.05)
    d, _ = duration_convexity(c, t, cf)
    assert np.isclose(shape_dv01(c, t, cf), d * price(c, t, cf) * 1e-4, rtol=1e-4)


def test_key_rates_sum_close_to_parallel_par_dv01():
    par = np.array([4.3, 4.35, 4.5, 4.6, 4.2, 4.0, 3.9, 4.0, 4.2, 4.7, 4.6]) / 100
    t, cf = par_bond(10, 0.042)
    krd = key_rate_dv01(TEN, par, t, cf)
    c = bootstrap(TEN, par, "pchip_zero")
    # a 10Y par bond: almost all risk sits on the 10Y input
    assert krd[8] / krd.sum() > 0.95
    allup = (price(bootstrap(TEN, par - 1e-4), t, cf) - price(bootstrap(TEN, par + 1e-4), t, cf)) / 2
    assert np.isclose(krd.sum(), allup, rtol=1e-3)
