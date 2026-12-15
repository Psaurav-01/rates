"""Stage 5: Hull-White one-factor model: calibrate, price, verify.

No free market data on cap/swaption volatilities exists for this period, so the
model is calibrated to *historical* volatility: the realised normal vol of
daily zero-rate changes, which HW says equals sigma * B(tau) / tau. Prices are
therefore "historical-vol prices", not market prices, and are labelled so.

Outputs
  results/stage5_vol_calibration.csv    realised vs fitted zero-rate vols (last year)
  results/stage5_params_by_window.csv   (a, sigma) for each calibration window
  results/stage5_zcb_option_check.csv   tree vs analytic, by number of steps
  results/stage5_caps.csv               ATM caps 1Y-10Y and caplet implied normal vols
  results/stage5_swaptions.csv          European (analytic vs tree) and Bermudan
  results/stage5_calibration_risk.csv   same products priced under each window
  results/stage5_sofr_vasicek.csv       Vasicek fitted to SOFR (2018-2026)
  figures/stage5_calibration.png, figures/stage5_pricing.png
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from common import FIG, RES
from rates.curve import bootstrap
from rates.data import TENORS, load_par, load_short_rates
from rates.hull_white import HullWhite, bachelier_vol, mc_bermudan_payer, zero_rate_vol

T = np.array(list(TENORS.values()))
WINDOWS = [("2025-12-12", "2026-12-11", "last 1y (main)"),
           ("2006-01-04", "2026-12-11", "full 2006-26"),
           ("2008-12-16", "2015-12-16", "2008-15 zero rates"),
           ("2015-12-17", "2020-03-13", "2015-20 normalisation"),
           ("2022-03-17", "2026-12-11", "2022-26 hikes, high rates")]


def realised_vols(dz, a, b):
    return dz.loc[a:b].std() * np.sqrt(252)      # bp per sqrt(year), normal


def fit_hw(mats, vols):
    r = least_squares(lambda p: zero_rate_vol(p[0], p[1], mats) - vols, [0.05, 80.0],
                      bounds=([1e-4, 1.0], [2.0, 500.0]))
    return r.x[0], r.x[1] / 1e4, float(np.sqrt(np.mean(r.fun ** 2)))


def main():
    z = pd.read_csv(RES / "stage1_zero_curves.csv", index_col=0, parse_dates=True)
    mats = np.array([float(c[2:-1]) for c in z.columns])
    dz = z.diff().dropna() * 1e4
    long = mats >= 2

    # ---------- calibration ----------
    a0, b0, w0 = WINDOWS[0]
    rv = realised_vols(dz, a0, b0).values
    fits = {"all maturities": fit_hw(mats, rv), "2Y-30Y only": fit_hw(mats[long], rv[long])}
    cal = pd.DataFrame({"maturity_y": mats, "realised_bp": rv,
                        **{f"hw_{k}_bp": zero_rate_vol(f[0], f[1] * 1e4, mats) for k, f in fits.items()}})
    cal.round(2).to_csv(RES / "stage5_vol_calibration.csv", index=False)
    print(f"Calibration window {a0} to {b0} ({len(dz.loc[a0:b0])} daily changes)")
    for k, (a, s, rm) in fits.items():
        print(f"  fit on {k:15s}: a = {a:.4f}, sigma = {s * 1e4:.1f} bp, RMSE {rm:.1f} bp vol")
    print(cal.round(1).to_string(index=False))

    rows = []
    for a_, b_, name in WINDOWS:
        v = realised_vols(dz, a_, b_).values
        a, s, rm = fit_hw(mats[long], v[long])
        rows.append({"window": name, "start": a_, "end": b_, "a": a, "sigma_bp": s * 1e4, "fit_rmse_bp": rm,
                     "realised_3M_bp": v[0], "model_3M_bp": zero_rate_vol(a, s * 1e4, 0.25)})
    params = pd.DataFrame(rows).round(4)
    params.to_csv(RES / "stage5_params_by_window.csv", index=False)
    print("\n", params.to_string(index=False))

    # ---------- pricing on the latest curve ----------
    par, _ = load_par()
    d = par.index[-1]
    curve = bootstrap(T, par.loc[d].values, "pchip_zero")
    a, sigma, _ = fits["2Y-30Y only"]
    hw = HullWhite(curve, a, sigma)
    print(f"\nPricing date {d.date()}, a = {a:.4f}, sigma = {sigma * 1e4:.1f} bp")

    Tx, S = 2.0, 7.0
    K = float(hw.P(S) / hw.P(Tx))
    an = hw.zcb_option(Tx, S, K, "put")
    chk = pd.DataFrame([{"steps_per_year": n, "tree": hw.tree_zcb_option(Tx, S, K, "put", n), "analytic": an}
                        for n in [6, 12, 24, 48, 96, 192]])
    chk["rel_error_pct"] = 100 * (chk.tree / chk.analytic - 1)
    chk.round(8).to_csv(RES / "stage5_zcb_option_check.csv", index=False)
    print("ATM-forward put, expiry 2y, on 7y zero bond (per 1 face):\n", chk.round(6).to_string(index=False))

    caps, caplet_vols = [], []
    for end in [1, 2, 3, 5, 7, 10]:
        dates = np.arange(0.25, end + 1e-9, 0.25)
        ann = np.sum(hw.P(dates[1:]) * 0.25)
        Katm = (hw.P(dates[0]) - hw.P(dates[-1])) / ann
        px = hw.cap(0.25, end, Katm)
        caps.append({"cap": f"{end}Y", "atm_strike_pct": 100 * Katm, "price_bp_of_notional": 1e4 * px,
                     "flat_normal_vol_bp": None})
    for t0 in np.arange(0.25, 10, 0.25):
        t1 = t0 + 0.25
        F = (hw.P(t0) / hw.P(t1) - 1) / 0.25
        p = hw.caplet(t0, t1, F)
        caplet_vols.append({"fixing_y": t0, "fwd_pct": 100 * F,
                            "implied_normal_vol_bp": 1e4 * bachelier_vol(p, F, F, t0, 0.25 * hw.P(t1))})
    caps = pd.DataFrame(caps).drop(columns="flat_normal_vol_bp")
    cv = pd.DataFrame(caplet_vols)
    caps.round(3).to_csv(RES / "stage5_caps.csv", index=False)
    cv.round(3).to_csv(RES / "stage5_caplet_vols.csv", index=False)
    print("\nATM caps (quarterly, from 3M):\n", caps.round(2).to_string(index=False))
    print("caplet implied normal vol (bp):", cv.set_index("fixing_y").implied_normal_vol_bp.iloc[[0, 3, 7, 19, 38]].round(1).to_dict())

    sw = []
    for e, ten in [(1, 5), (2, 10), (5, 5), (10, 10)]:
        Ks = hw.swap_rate(e, e + ten)
        ana = hw.swaption(e, ten, Ks)
        eu = hw.tree_swaption(e, ten, Ks, steps_per_year=48)
        be = hw.tree_swaption(e, ten, Ks, bermudan=True, steps_per_year=48)
        pay = e + np.arange(1, 2 * ten + 1) / 2
        A = np.sum(hw.P(pay)) / 2
        co_term = max(hw.swaption(e + k / 2, ten - k / 2, Ks) for k in range(0, 2 * ten))
        mc_eu, mc_be = mc_bermudan_payer(hw, e, ten, Ks, n=50_000)
        sw.append({"swaption": f"{e}Y x {ten}Y payer, ATM", "strike_pct": 100 * Ks,
                   "jamshidian_bp": 1e4 * ana, "tree_european_bp": 1e4 * eu, "tree_vs_analytic_pct": 100 * (eu / ana - 1),
                   "mc_european_bp": 1e4 * mc_eu,
                   "bermudan_bp": 1e4 * be, "mc_lsm_bermudan_bp": 1e4 * mc_be,
                   "max_coterminal_european_bp": 1e4 * co_term,
                   "bermudan_premium_pct": 100 * (be / eu - 1),
                   "bermudan_over_max_european_pct": 100 * (be / co_term - 1),
                   "implied_normal_vol_bp": 1e4 * bachelier_vol(ana, Ks, Ks, e, A)})
    sw = pd.DataFrame(sw).round(3)
    sw.to_csv(RES / "stage5_swaptions.csv", index=False)
    with pd.option_context("display.width", 200):
        print("\n", sw.to_string(index=False))

    # ---------- calibration risk ----------
    cr = []
    for _, r in params.iterrows():
        m = HullWhite(curve, r.a, r.sigma_bp / 1e4)
        cr.append({"window": r.window, "a": r.a, "sigma_bp": r.sigma_bp,
                   "cap_5Y_atm_bp": 1e4 * m.cap(0.25, 5, caps.loc[caps.cap == "5Y", "atm_strike_pct"].iloc[0] / 100),
                   "swaption_1x5_bp": 1e4 * m.swaption(1, 5, hw.swap_rate(1, 6)),
                   "swaption_10x10_bp": 1e4 * m.swaption(10, 10, hw.swap_rate(10, 20))})
    cr = pd.DataFrame(cr).round(2)
    cr.to_csv(RES / "stage5_calibration_risk.csv", index=False)
    print("\n", cr.to_string(index=False))

    # ---------- SOFR layer: Vasicek on the overnight rate ----------
    sofr = load_short_rates()["SOFR"].dropna()
    mth = sofr.resample("ME").mean()
    x, y = mth.values[:-1], mth.values[1:]
    phi, c = np.polyfit(x, y, 1)
    e = y - (c + phi * x)
    dt = 1 / 12
    av = -np.log(phi) / dt if 0 < phi < 1 else np.nan
    sv = e.std(ddof=2) * np.sqrt(2 * av / (1 - phi ** 2)) if 0 < phi < 1 else np.nan
    vas = pd.DataFrame([{"sample": f"{sofr.index[0].date()} to {sofr.index[-1].date()}", "monthly_obs": len(mth),
                         "ar1_phi": phi, "a_implied": av, "half_life_years": np.log(2) / av,
                         "long_run_mean_pct": 100 * c / (1 - phi), "sigma_bp": 1e4 * sv,
                         "sofr_on_pricing_date_pct": 100 * sofr.loc[:d].iloc[-1],
                         "curve_short_rate_f0_pct": 100 * float(curve.forward(1e-3))}]).round(4)
    vas.to_csv(RES / "stage5_sofr_vasicek.csv", index=False)
    print("\nVasicek on monthly-average SOFR:\n", vas.T.to_string())

    # ---------- figures ----------
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    ax[0].plot(mats, rv, "ko-", label=f"Realised, {a0[:7]} to {b0[:7]}")
    for k, (fa, fs, _) in fits.items():
        ax[0].plot(mats, zero_rate_vol(fa, fs * 1e4, mats), label=f"HW fit to {k}: a={fa:.3f}, sigma={fs*1e4:.0f}bp")
    ax[0].set(title="Zero-rate normal vol: data vs Hull-White", xlabel="Maturity (years)", ylabel="bp per year")
    ax[0].legend(fontsize=8)
    for a_, b_, name in WINDOWS[1:]:
        ax[1].plot(mats, realised_vols(dz, a_, b_).values, marker=".", label=name)
    ax[1].set(title="Realised zero-rate vol by regime: humped, not decreasing", xlabel="Maturity (years)",
              ylabel="bp per year"); ax[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "stage5_calibration.png", dpi=130); plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    ax[0].semilogx(chk.steps_per_year, chk.rel_error_pct, "o-")
    ax[0].axhline(0, color="k", lw=0.5)
    ax[0].set(title="Trinomial tree vs analytic: 2y option on 7y zero bond", xlabel="Tree steps per year",
              ylabel="Error vs analytic (%)")
    ax[1].plot(cv.fixing_y, cv.implied_normal_vol_bp, label="HW caplet implied normal vol")
    ax[1].plot(mats[mats <= 10], rv[mats <= 10], "k.--", label="Realised zero-rate vol (last 1y)")
    ax[1].set(title="What the calibrated model implies", xlabel="Caplet fixing / maturity (years)", ylabel="bp")
    ax[1].legend()
    fig.tight_layout(); fig.savefig(FIG / "stage5_pricing.png", dpi=130); plt.close(fig)


if __name__ == "__main__":
    main()
