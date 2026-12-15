import numpy as np

from rates.curve import model_par_yields
from rates.nelson_siegel import NSCurve, fit

TEN = np.array([1 / 12, 0.25, 0.5, 1, 2, 3, 5, 7, 10, 20, 30])


def test_limits_of_ns():
    c = NSCurve([0.05, -0.02, 0.01], 2.0)
    assert np.isclose(c.zero(1e-8), 0.03)          # short rate = b0 + b1
    assert np.isclose(c.zero(1e5), 0.05, atol=1e-4)  # long rate = b0
    assert np.isclose(c.forward(1e-8), 0.03)


def test_forward_matches_numerical_derivative():
    c = NSCurve([0.045, -0.01, 0.02, -0.015], 1.2, 6.0)
    t, h = np.linspace(0.5, 25, 30), 1e-5
    num = ((t + h) * c.zero(t + h) - (t - h) * c.zero(t - h)) / (2 * h)
    assert np.allclose(c.forward(t), num, atol=1e-8)


def test_fit_recovers_ns_generated_quotes():
    true = NSCurve([0.05, -0.015, 0.01], 1.8)
    par = model_par_yields(true, TEN)
    c, rmse, _ = fit(TEN, par, svensson=False)
    assert rmse < 0.01  # bp
    assert np.allclose(c.zero(TEN), true.zero(TEN), atol=1e-6)


def test_svensson_never_worse_than_ns():
    par = np.array([4.29, 4.37, 4.55, 4.69, 4.74, 4.72, 4.73, 4.80, 4.88, 5.30, 5.26]) / 100
    _, r_ns, _ = fit(TEN, par, svensson=False)
    _, r_nss, _ = fit(TEN, par, svensson=True)
    assert r_nss <= r_ns + 1e-6
