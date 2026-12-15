"""One-factor Hull-White model  dr = (theta(t) - a r) dt + sigma dW.

theta(t) is chosen so the model reprices today's zero curve exactly; a (mean
reversion) and sigma (normal vol of the short rate, in rate units per sqrt(year))
are the only free parameters.

Analytic: zero-coupon bond options, caplets/caps, European swaptions (Jamshidian).
Numerical check: a trinomial tree (Hull and White 1994) fitted to the same curve,
which also prices Bermudan swaptions.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm


def B(a, tau):
    tau = np.asarray(tau, float)
    return tau if a == 0 else -np.expm1(-a * tau) / a


def zero_rate_vol(a, sigma, tau):
    """Normal vol of the zero rate with fixed time to maturity tau: sigma B(tau)/tau."""
    tau = np.asarray(tau, float)
    return sigma * B(a, tau) / tau


class HullWhite:
    def __init__(self, curve, a: float, sigma: float):
        self.curve, self.a, self.sigma = curve, float(a), float(sigma)

    # ---------- analytic ----------
    def P(self, t):
        return self.curve.df(t)

    def sigma_p(self, T, S):
        a, s = self.a, self.sigma
        v = (1 - np.exp(-2 * a * T)) / (2 * a) if a > 0 else T
        return s * B(a, S - T) * np.sqrt(v)

    def zcb_option(self, T, S, K, kind="call"):
        """Option expiring T on a zero-coupon bond maturing S >= T, strike K (per 1 face)."""
        PT, PS = self.P(T), self.P(S)
        sp = self.sigma_p(T, S)
        h = np.log(PS / (PT * K)) / sp + sp / 2
        if kind == "call":
            return PS * norm.cdf(h) - K * PT * norm.cdf(h - sp)
        return K * PT * norm.cdf(-h + sp) - PS * norm.cdf(-h)

    def caplet(self, T, S, X):
        """Caplet on the simple rate from T to S, strike X, per 1 notional, paid at S."""
        tau = S - T
        return (1 + X * tau) * self.zcb_option(T, S, 1 / (1 + X * tau), "put")

    def cap(self, start, end, X, freq=4):
        dates = np.arange(start, end + 1e-9, 1 / freq)
        return sum(self.caplet(t0, t1, X) for t0, t1 in zip(dates[:-1], dates[1:]))

    def swap_rate(self, start, end, freq=2):
        pay = np.arange(start + 1 / freq, end + 1e-9, 1 / freq)
        return (self.P(start) - self.P(end)) / (np.sum(self.P(pay)) / freq)

    def _A_B(self, T, t):
        """P(T, t) = A exp(-B r(T)) for the HW model fitted to the curve."""
        a, s = self.a, self.sigma
        b = B(a, t - T)
        f = self.curve.forward(T)
        lnA = np.log(self.P(t) / self.P(T)) + b * f - s ** 2 / (4 * a) * (1 - np.exp(-2 * a * T)) * b ** 2
        return np.exp(lnA), b

    def swaption(self, expiry, tenor, K, freq=2, payer=True):
        """European swaption (exercise into a swap expiry -> expiry+tenor), Jamshidian."""
        pay = expiry + np.arange(1, int(round(tenor * freq)) + 1) / freq
        c = np.full(pay.size, K / freq); c[-1] += 1
        A, b = self._A_B(expiry, pay)
        rstar = brentq(lambda r: np.sum(c * A * np.exp(-b * r)) - 1, -1, 1)
        Ki = A * np.exp(-b * rstar)
        kind = "put" if payer else "call"
        return float(np.sum(c * np.array([self.zcb_option(expiry, t, k, kind) for t, k in zip(pay, Ki)])))

    # ---------- trinomial tree ----------
    def tree(self, T_end, steps_per_year=48):
        """Build the HW trinomial tree to T_end. Returns a dict with the grid."""
        a, s = self.a, self.sigma
        dt = 1 / steps_per_year
        N = int(round(T_end / dt))
        dx = s * np.sqrt(3 * dt)
        jmax = int(np.ceil(0.184 / (a * dt)))
        j = np.arange(-jmax, jmax + 1)
        # branching probabilities (standard / edge nodes)
        M = -a * dt
        pu = 1 / 6 + (j ** 2 * M ** 2 + j * M) / 2
        pm = 2 / 3 - j ** 2 * M ** 2
        pd = 1 / 6 + (j ** 2 * M ** 2 - j * M) / 2
        top, bot = j == jmax, j == -jmax
        pu[top], pm[top], pd[top] = 7 / 6 + (j[top] ** 2 * M ** 2 + 3 * j[top] * M) / 2, \
            -1 / 3 - j[top] ** 2 * M ** 2 - 2 * j[top] * M, 1 / 6 + (j[top] ** 2 * M ** 2 + j[top] * M) / 2
        pu[bot], pm[bot], pd[bot] = 1 / 6 + (j[bot] ** 2 * M ** 2 - j[bot] * M) / 2, \
            -1 / 3 - j[bot] ** 2 * M ** 2 + 2 * j[bot] * M, 7 / 6 + (j[bot] ** 2 * M ** 2 - 3 * j[bot] * M) / 2
        mid = np.clip(j, -jmax + 1, jmax - 1)        # index of the middle child
        # fit alpha_m so the tree reprices P(0, (m+1) dt)
        alpha = np.empty(N)
        Q = np.zeros(j.size); Q[jmax] = 1.0
        width = np.zeros(N + 1, int)
        for m in range(N):
            alpha[m] = (np.log(np.sum(Q * np.exp(-j * dx * dt))) - np.log(self.P((m + 1) * dt))) / dt
            disc = Q * np.exp(-(alpha[m] + j * dx) * dt)
            Qn = np.zeros(j.size)
            for off, p in ((1, pu), (0, pm), (-1, pd)):
                np.add.at(Qn, mid + off + jmax, disc * p)
            Q = Qn
        return dict(dt=dt, N=N, dx=dx, j=j, jmax=jmax, pu=pu, pm=pm, pd=pd, mid=mid, alpha=alpha)

    @staticmethod
    def _step_back(tr, m, V):
        """Discounted expectation from step m+1 to step m."""
        jj = tr["mid"] + tr["jmax"]
        cont = tr["pu"] * V[jj + 1] + tr["pm"] * V[jj] + tr["pd"] * V[jj - 1]
        return cont * np.exp(-(tr["alpha"][m] + tr["j"] * tr["dx"]) * tr["dt"])

    def tree_zcb_option(self, T, S, K, kind="put", steps_per_year=48):
        tr = self.tree(S, steps_per_year)
        nT = int(round(T / tr["dt"]))
        V = np.ones(tr["j"].size)                    # bond pays 1 at S
        for m in range(tr["N"] - 1, nT - 1, -1):
            V = self._step_back(tr, m, V)
        V = np.maximum(V - K, 0) if kind == "call" else np.maximum(K - V, 0)
        for m in range(nT - 1, -1, -1):
            V = self._step_back(tr, m, V)
        return float(V[tr["jmax"]])

    def tree_swaption(self, expiry, tenor, K, freq=2, bermudan=False, steps_per_year=48):
        """Payer swaption on the tree. Bermudan: may exercise on any coupon date
        from `expiry` up to the last-but-one payment, into the remaining swap."""
        end = expiry + tenor
        tr = self.tree(end, steps_per_year)
        dt = tr["dt"]
        pay_steps = {int(round(t / dt)) for t in expiry + np.arange(1, int(round(tenor * freq)) + 1) / freq}
        ex_steps = {int(round(expiry / dt))}
        if bermudan:
            ex_steps |= {s for s in pay_steps if s < tr["N"]}
        CB = np.ones(tr["j"].size) * (1 + K / freq)   # fixed-rate bond: last coupon + principal
        opt = np.zeros(tr["j"].size)
        for m in range(tr["N"] - 1, -1, -1):
            CB, opt = self._step_back(tr, m, CB), self._step_back(tr, m, opt)
            if m in ex_steps:
                opt = np.maximum(opt, 1 - CB)          # payer swap value = 1 - fixed bond
            if m in pay_steps:
                CB = CB + K / freq                      # coupon paid at this date (after exercise check)
        return float(opt[tr["jmax"]])


def bachelier_vol(price, F, K, T, annuity):
    """Normal (bp) implied vol from a caplet/swaption price, payer/call form."""
    def f(v):
        d = (F - K) / (v * np.sqrt(T))
        return annuity * ((F - K) * norm.cdf(d) + v * np.sqrt(T) * norm.pdf(d)) - price
    return brentq(f, 1e-6, 0.2)


def mc_bermudan_payer(hw: HullWhite, expiry, tenor, K, freq=2, n=100_000, steps_per_year=48, seed=0):
    """Independent check: exact simulation of x = r - alpha(t) (an OU process),
    bank-account discounting, Longstaff-Schwartz regression (cubic in r) for the
    exercise decision. Returns (european, bermudan) per 1 notional. LSM is a
    lower bound for the Bermudan value."""
    a, s = hw.a, hw.sigma
    end = expiry + tenor
    dt = 1 / steps_per_year
    N = int(round(end / dt))
    t = np.arange(N + 1) * dt
    alpha = hw.curve.forward(np.maximum(t, 1e-4)) + s ** 2 / (2 * a ** 2) * (1 - np.exp(-a * t)) ** 2
    rng = np.random.default_rng(seed)
    sd = s * np.sqrt((1 - np.exp(-2 * a * dt)) / (2 * a))
    x = np.zeros((N + 1, n))
    for i in range(N):
        x[i + 1] = x[i] * np.exp(-a * dt) + sd * rng.standard_normal(n)
    r = x + alpha[:, None]
    disc = np.exp(-np.vstack([np.zeros((1, n)), np.cumsum((r[:-1] + r[1:]) / 2 * dt, axis=0)]))

    def swap_value(te, rt):
        pay = np.arange(te + 1 / freq, end + 1e-9, 1 / freq)
        A, b = hw._A_B(te, pay)
        P = A[:, None] * np.exp(-b[:, None] * rt[None, :])
        return 1 - (K / freq * P.sum(0) + P[-1])

    ex = np.arange(expiry, end - 1e-9, 1 / freq)
    i0 = int(round(expiry / dt))
    euro = float(np.mean(disc[i0] * np.maximum(swap_value(expiry, r[i0]), 0)))
    cash = np.zeros(n)
    for k, te in enumerate(ex[::-1]):
        i = int(round(te / dt))
        v = swap_value(te, r[i])
        itm = v > 0
        if k == 0:
            cash = np.where(itm, v * disc[i], 0.0)
            continue
        coef = np.polyfit(r[i][itm], cash[itm] / disc[i][itm], 3)
        exer = np.zeros(n, bool)
        exer[itm] = v[itm] > np.polyval(coef, r[i][itm])
        cash = np.where(exer, v * disc[i], cash)
    return euro, float(cash.mean())
