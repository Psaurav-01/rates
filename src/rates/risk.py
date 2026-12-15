"""Bond pricing and rate risk on a zero curve: DV01, duration, convexity,
key-rate DV01 and exposure to any curve shape (e.g. a PCA loading).

All prices per 100 face. Bumps are on continuously compounded zero rates.
"""
from __future__ import annotations

import numpy as np

from .curve import bootstrap

BP = 1e-4


class ShiftedCurve:
    """base curve + shift(t) added to every zero rate."""

    def __init__(self, base, shift):
        self.base, self.shift = base, shift

    def zero(self, t):
        return self.base.zero(t) + self.shift(np.asarray(t, float))

    def df(self, t):
        t = np.asarray(t, float)
        return np.exp(-self.zero(t) * t)


def par_bond(T: float, coupon: float):
    """Cash flows (times, amounts per 100) of a bond with semi-annual coupons.
    T <= 1 is a zero-coupon bill (coupon ignored)."""
    if T <= 1.0 + 1e-9:
        return np.array([T]), np.array([100.0])
    n = int(round(2 * T))
    times = np.arange(1, n + 1) / 2.0
    cfs = np.full(n, 100 * coupon / 2)
    cfs[-1] += 100.0
    return times, cfs


def price(curve, times, cfs) -> float:
    return float(np.dot(cfs, curve.df(times)))


def shape_dv01(curve, times, cfs, shape=lambda t: np.ones_like(t), h=1.0):
    """Price gain for a 1bp move *down* along `shape` (central difference).
    With shape = 1 this is the usual DV01 (positive for a long bond)."""
    up = ShiftedCurve(curve, lambda t: shape(t) * h * BP)
    dn = ShiftedCurve(curve, lambda t: -shape(t) * h * BP)
    return (price(dn, times, cfs) - price(up, times, cfs)) / (2 * h)


def duration_convexity(curve, times, cfs, h=10.0):
    """Effective (curve-based) modified duration and convexity, parallel bumps of h bp."""
    p0 = price(curve, times, cfs)
    pu = price(ShiftedCurve(curve, lambda t: np.full_like(t, h * BP)), times, cfs)
    pd = price(ShiftedCurve(curve, lambda t: np.full_like(t, -h * BP)), times, cfs)
    dy = h * BP
    return (pd - pu) / (2 * p0 * dy), (pu + pd - 2 * p0) / (p0 * dy ** 2)


def key_rate_dv01(tenors, par, times, cfs, method="pchip_zero"):
    """DV01 to each *par* input: bump one par yield by 1bp, re-bootstrap, reprice.
    Sum over tenors is close to the parallel-par DV01."""
    tenors, par = np.asarray(tenors, float), np.asarray(par, float)
    out = np.empty(tenors.size)
    for i in range(tenors.size):
        b = np.zeros_like(par); b[i] = BP
        out[i] = (price(bootstrap(tenors, par - b, method), times, cfs)
                  - price(bootstrap(tenors, par + b, method), times, cfs)) / 2
    return out
