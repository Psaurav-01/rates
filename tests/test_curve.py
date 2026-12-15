import numpy as np
import pytest

from rates.curve import METHODS, ZeroCurve, bootstrap, model_par_yields

TEN = np.array([1 / 12, 0.25, 0.5, 1, 2, 3, 5, 7, 10, 20, 30])


@pytest.mark.parametrize("method", METHODS)
def test_flat_par_curve_gives_flat_zero_curve(method):
    y = 0.04
    c = bootstrap(TEN, np.full(TEN.size, y), method)
    # semi-annual 4% == continuous 2 ln(1.02)
    assert np.allclose(c.zero(np.linspace(0.1, 30, 50)), 2 * np.log(1.02), atol=1e-10)


@pytest.mark.parametrize("method", METHODS)
def test_bootstrap_reprices_inputs(method):
    par = np.array([4.3, 4.35, 4.5, 4.6, 4.2, 4.0, 3.9, 4.0, 4.2, 4.7, 4.6]) / 100
    c = bootstrap(TEN, par, method)
    assert np.max(np.abs(model_par_yields(c, TEN) - par)) < 1e-10


def test_discount_factors_decrease_for_positive_curve():
    par = np.linspace(0.01, 0.05, TEN.size)
    c = bootstrap(TEN, par, "pchip_zero")
    d = c.df(np.linspace(0.01, 30, 300))
    assert np.all(np.diff(d) < 0)


def test_flat_forward_is_piecewise_constant():
    c = ZeroCurve(np.array([1.0, 2.0]), np.array([0.02, 0.03]), "flat_forward")
    # forward between 1 and 2 = (0.03*2 - 0.02*1)/1 = 0.04
    assert np.allclose(c.forward(np.array([1.2, 1.5, 1.8])), 0.04, atol=1e-8)
