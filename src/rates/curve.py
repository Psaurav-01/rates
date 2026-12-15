"""Zero curve bootstrapped from par yields, with a choice of interpolation.

Conventions (stated, not hidden):
  * Zero rates are continuously compounded, D(t) = exp(-z(t) t).
  * Maturities <= 1Y are treated as zero-coupon bills. Their H.15 yield is on a
    bond-equivalent (semi-annual) basis, so D(T) = (1 + y/2)^(-2T).
  * Maturities > 1Y are par bonds paying y/2 every 6 months:
        y/2 * sum_{k=1}^{2T} D(k/2) + D(T) = 1.
  * Day counts, settlement lags and accrued interest are ignored: CMT yields
    are already constant-maturity par yields read off the Treasury's own curve.
"""
from __future__ import annotations

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import root

METHODS = {
    "linear_zero": "Linear in zero rate",
    "flat_forward": "Log-linear in discount factor (flat forwards)",
    "cubic_zero": "Natural cubic spline in zero rate",
    "pchip_zero": "Monotone cubic (PCHIP) in zero rate",
}


class ZeroCurve:
    def __init__(self, t: np.ndarray, z: np.ndarray, method: str = "pchip_zero"):
        if method not in METHODS:
            raise ValueError(method)
        self.t = np.asarray(t, float)
        self.z = np.asarray(z, float)
        self.method = method
        if method == "cubic_zero":
            self._f = CubicSpline(self.t, self.z, bc_type="natural")
        elif method == "pchip_zero":
            self._f = PchipInterpolator(self.t, self.z)
        elif method == "flat_forward":
            # anchor ln D(0) = 0, so the forward is flat from 0 to the first pillar
            self._tt = np.r_[0.0, self.t]
            self._lnd = np.r_[0.0, -self.z * self.t]

    def zero(self, t) -> np.ndarray:
        t = np.asarray(t, float)
        tc = np.clip(t, self.t[0], self.t[-1])  # flat extrapolation in zero rate
        if self.method == "linear_zero":
            return np.interp(tc, self.t, self.z)
        if self.method == "flat_forward":
            ts = np.maximum(tc, 1e-12)
            return -np.interp(ts, self._tt, self._lnd) / ts
        return self._f(tc)

    def df(self, t) -> np.ndarray:
        t = np.asarray(t, float)
        return np.exp(-self.zero(t) * t)

    def forward(self, t, h: float = 1e-4) -> np.ndarray:
        """Instantaneous forward f(t) = d/dt [z(t) t], central difference."""
        t = np.asarray(t, float)
        # one-sided at the last pillar, so the flat extrapolation beyond it
        # does not leak into the derivative
        lo = np.maximum(t - h, 1e-8)
        hi = np.minimum(t + h, np.maximum(self.t[-1], t))
        return (self.zero(hi) * hi - self.zero(lo) * lo) / (hi - lo)


def model_par_yields(curve, tenors) -> np.ndarray:
    """Par yield (bond-equivalent) each instrument would have on this curve.

    Vectorised: discount factors on the half-year coupon grid are computed once.
    """
    tenors = np.asarray(tenors, float)
    out = np.empty(tenors.size)
    bill = tenors <= 1.0 + 1e-9
    if bill.any():
        tb = tenors[bill]
        out[bill] = 2.0 * (curve.df(tb) ** (-1.0 / (2.0 * tb)) - 1.0)
    if (~bill).any():
        n = np.rint(2 * tenors[~bill]).astype(int)
        d = curve.df(np.arange(1, n.max() + 1) / 2.0)
        annuity = np.cumsum(d)[n - 1]
        out[~bill] = 2.0 * (1.0 - d[n - 1]) / annuity
    return out


def bootstrap(tenors, par, method: str = "pchip_zero", tol: float = 1e-13) -> ZeroCurve:
    """Find the zero rates at the pillars so every instrument reprices exactly.

    Solved as one system (needed for spline methods, where a pillar affects the
    whole curve). Start from the par yield converted to continuous compounding.
    """
    tenors = np.asarray(tenors, float)
    par = np.asarray(par, float)
    z0 = 2.0 * np.log1p(par / 2.0)

    def resid(z):
        return model_par_yields(ZeroCurve(tenors, z, method), tenors) - par

    sol = root(resid, z0, method="hybr", tol=tol)
    if np.max(np.abs(resid(sol.x))) > 1e-9:  # 1e-5 bp; hybr may stop at round-off
        raise RuntimeError(f"bootstrap failed ({method}): {sol.message}")
    return ZeroCurve(tenors, sol.x, method)
