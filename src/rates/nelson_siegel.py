"""Nelson-Siegel (1987) and Svensson (1994) zero curves, fitted to par yields.

    NS:  z(t) = b0 + b1 L(t/tau1) + b2 C(t/tau1)
    NSS: z(t) = NS + b3 C(t/tau2)
    L(x) = (1 - e^-x) / x            loading of the slope factor (1 at t=0, 0 at t=inf)
    C(x) = L(x) - e^-x               loading of the curvature hump (0 at both ends)

z is continuously compounded (same convention as the Fed GSW curve). b0 is the
long-run level, b0 + b1 the instantaneous short rate, b2/b3 humps.

Fitting: least squares on *par yield* errors at the observed tenors (the
quotes we actually have), using the same bill / semi-annual par-bond pricing
as the bootstrap. tau2 is written as tau1 + gap (gap >= 0.5y) so the two humps
cannot collapse onto each other, a known source of exploding betas in NSS.
With fixed_tau the model is the Diebold-Li version: tau is the same every day,
so b0, b1, b2 are comparable through time (free tau makes them jump).
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

from .curve import model_par_yields


def _L(x):
    x = np.maximum(x, 1e-10)
    return -np.expm1(-x) / x


def _C(x):
    return _L(x) - np.exp(-np.maximum(x, 1e-10))


class NSCurve:
    """Same interface as ZeroCurve (zero, df, forward)."""

    def __init__(self, b, tau1, tau2=None):
        self.b = np.asarray(b, float)
        self.tau1, self.tau2 = float(tau1), (None if tau2 is None else float(tau2))

    def zero(self, t):
        t = np.asarray(t, float)
        b = self.b
        z = b[0] + b[1] * _L(t / self.tau1) + b[2] * _C(t / self.tau1)
        if self.tau2 is not None:
            z = z + b[3] * _C(t / self.tau2)
        return z

    def df(self, t):
        t = np.asarray(t, float)
        return np.exp(-self.zero(t) * t)

    def forward(self, t):
        t = np.asarray(t, float)
        b = self.b
        x = t / self.tau1
        f = b[0] + b[1] * np.exp(-x) + b[2] * x * np.exp(-x)
        if self.tau2 is not None:
            x2 = t / self.tau2
            f = f + b[3] * x2 * np.exp(-x2)
        return f

    @property
    def params(self):
        return np.r_[self.b, self.tau1] if self.tau2 is None else np.r_[self.b, self.tau1, self.tau2]


def _unpack(p, svensson):
    if svensson:
        b0, b1, b2, b3, tau1, gap = p
        return NSCurve([b0, b1, b2, b3], tau1, tau1 + gap)
    b0, b1, b2, tau1 = p
    return NSCurve([b0, b1, b2], tau1)


DL_TAU = 1 / (0.0609 * 12)  # Diebold-Li (2006): lambda = 0.0609 per month, tau ~ 1.37y


def fit(tenors, par, svensson=False, x0=None, fixed_tau=None):
    """Fit NS or NSS to par yields. Returns (curve, rmse_bp).

    Tries the warm start x0 (yesterday's parameters) plus a few fixed starts
    and keeps the lowest error, so a bad local minimum on one day does not
    carry forward.
    """
    tenors = np.asarray(tenors, float)
    par = np.asarray(par, float)
    lvl, short = par[-1], par[0]
    if fixed_tau is not None:  # NS with tau fixed: 3 betas only, factors comparable day to day
        def r3(b):
            return (model_par_yields(NSCurve(b, fixed_tau), tenors) - par) * 1e4
        st = [lvl, short - lvl, 0.0] if x0 is None else list(x0[:3])
        r = least_squares(r3, st, x_scale="jac")
        return NSCurve(r.x, fixed_tau), float(np.sqrt(np.mean(r.fun ** 2))), np.r_[r.x, fixed_tau]
    if svensson:
        lb = [-0.05, -0.30, -0.50, -0.50, 0.08, 0.5]
        ub = [0.20, 0.30, 0.50, 0.50, 10.0, 30.0]
        starts = [[lvl, short - lvl, 0.0, 0.0, t1, g] for t1, g in [(0.5, 4.0), (1.5, 8.0), (3.0, 10.0)]]
    else:
        lb = [-0.05, -0.30, -0.50, 0.08]
        ub = [0.20, 0.30, 0.50, 15.0]
        starts = [[lvl, short - lvl, 0.0, t1] for t1 in (0.5, 1.5, 4.0)]
    if x0 is not None:
        starts = [np.clip(x0, np.array(lb) + 1e-9, np.array(ub) - 1e-9)] + starts

    def resid(p):
        return (model_par_yields(_unpack(p, svensson), tenors) - par) * 1e4  # bp

    best = None
    for s in starts:
        r = least_squares(resid, s, bounds=(lb, ub), x_scale="jac", max_nfev=400)
        if best is None or r.cost < best.cost:
            best = r
    rmse = float(np.sqrt(np.mean(best.fun ** 2)))
    return _unpack(best.x, svensson), rmse, best.x
