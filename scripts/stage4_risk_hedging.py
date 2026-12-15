"""Stage 4: DV01, duration, convexity, key-rate DV01, and a 2008-2026 hedging
backtest: a long 30Y Treasury hedged with shorter bonds, DV01 vs PCA hedges.

Instruments are constant-maturity par bonds priced off each day's PCHIP curve
(bootstrapped from the real CMT par yields). Daily P&L = reprice the same cash
flows on the next day's curve. Carry and roll-down are left out on purpose, so
the P&L is pure rate risk, which is what a hedge is meant to remove.

Outputs
  results/stage4_bond_risk.csv          price, duration, DV01, convexity (latest date)
  results/stage4_convexity_accuracy.csv duration-only vs duration+convexity errors, 30Y
  results/stage4_barbell_bullet.csv     same DV01, different curve exposure
  results/stage4_key_rate_dv01.csv      key-rate DV01 for bullet and barbell
  results/stage4_hedge_summary.csv      hedge effectiveness, full sample and regimes
  results/stage4_hedge_daily_pnl.csv    daily P&L per strategy
  figures/stage4_convexity_keyrate.png
  figures/stage4_hedge_backtest.png
"""
from multiprocessing import Pool

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import FIG, RES
from rates.curve import ZeroCurve, bootstrap
from rates.data import LABELS, TENORS, load_par
from rates.pca import pca
from rates.risk import (BP, ShiftedCurve, duration_convexity, key_rate_dv01, par_bond, price,
                        shape_dv01)

T = np.array(list(TENORS.values()))
LAB = [LABELS[k] for k in TENORS]
WIN, STEP = 504, 21
REGIMES = [("2008-01-01", "2008-12-15", "2008 GFC"),
           ("2008-12-16", "2015-12-16", "2008-15 zero rates"),
           ("2015-12-17", "2020-03-13", "2015-20 normalisation"),
           ("2020-03-16", "2022-03-16", "2020-22 zero rates"),
           ("2022-03-17", "2026-12-11", "2022-26 hikes, high rates")]


def boot(y):
    return bootstrap(T, y, "pchip_zero").z


def static_analysis(par):
    d = par.index[-1]
    y = par.loc[d].values
    c = bootstrap(T, y, "pchip_zero")
    rows = []
    for k in ["DGS2", "DGS5", "DGS10", "DGS30"]:
        t, cf = par_bond(TENORS[k], par.loc[d, k])
        dur, cx = duration_convexity(c, t, cf)
        rows.append({"bond": f"{LABELS[k]} par bond", "coupon_pct": 100 * par.loc[d, k],
                     "price": price(c, t, cf), "mod_duration": dur,
                     "dv01_per_100": shape_dv01(c, t, cf), "convexity": cx})
    risk = pd.DataFrame(rows).round(4)
    risk.to_csv(RES / "stage4_bond_risk.csv", index=False)
    print(f"Bond risk on {d.date()}:\n", risk.to_string(index=False))

    # convexity accuracy for the 30Y
    t, cf = par_bond(30, par.loc[d, "DGS30"])
    p0 = price(c, t, cf)
    dur, cx = duration_convexity(c, t, cf)
    acc = []
    for s in [-300, -200, -100, -50, 50, 100, 200, 300]:
        exact = price(ShiftedCurve(c, lambda tt, s=s: np.full_like(tt, s * BP)), t, cf) - p0
        d1 = -dur * p0 * s * BP
        d2 = d1 + 0.5 * cx * p0 * (s * BP) ** 2
        acc.append({"shift_bp": s, "exact_change": exact, "duration_only": d1, "dur_plus_convexity": d2,
                    "error_duration_only": d1 - exact, "error_with_convexity": d2 - exact})
    acc = pd.DataFrame(acc).round(4)
    acc.to_csv(RES / "stage4_convexity_accuracy.csv", index=False)
    print("\n30Y par bond, parallel shifts (per 100 face):\n", acc.to_string(index=False))

    # bullet (10Y) vs barbell (2Y + 30Y) with the same market value and DV01
    b = {k: par_bond(TENORS[k], par.loc[d, k]) for k in ["DGS2", "DGS10", "DGS30"]}
    dv = {k: shape_dv01(c, *b[k]) for k in b}
    # w2 + w30 = 1 (same cost: all par bonds price at 100), w2 dv2 + w30 dv30 = dv10
    w30 = (dv["DGS10"] - dv["DGS2"]) / (dv["DGS30"] - dv["DGS2"])
    w = {"DGS2": 1 - w30, "DGS30": w30}

    def port_price(curve, legs):
        return sum(wt * price(curve, *b[k]) for k, wt in legs.items())

    bullet, barbell = {"DGS10": 1.0}, w
    shapes = {"parallel +100bp": lambda tt: np.full_like(tt, 100 * BP),
              "parallel -100bp": lambda tt: np.full_like(tt, -100 * BP),
              "steepener: 2Y -50, 30Y +50": lambda tt: np.interp(tt, [2, 30], [-50, 50]) * BP,
              "flattener: 2Y +50, 30Y -50": lambda tt: np.interp(tt, [2, 30], [50, -50]) * BP}
    bb = []
    for name, legs in [("bullet 10Y", bullet), (f"barbell {w['DGS2']:.2f} x 2Y + {w30:.2f} x 30Y", barbell)]:
        row = {"portfolio": name, "value": port_price(c, legs),
               "dv01": sum(wt * dv[k] for k, wt in legs.items()),
               "convexity": sum(wt * duration_convexity(c, *b[k])[1] * price(c, *b[k]) for k, wt in legs.items())
               / port_price(c, legs)}
        for sn, sh in shapes.items():
            row[f"pnl_{sn}"] = port_price(ShiftedCurve(c, sh), legs) - port_price(c, legs)
        bb.append(row)
    bb = pd.DataFrame(bb).round(4)
    bb.to_csv(RES / "stage4_barbell_bullet.csv", index=False)
    print("\nBullet vs barbell (per 100 invested):\n", bb.T.to_string())

    krd = pd.DataFrame({"bullet 10Y": key_rate_dv01(T, y, *b["DGS10"]),
                        "barbell 2Y+30Y": w["DGS2"] * key_rate_dv01(T, y, *b["DGS2"])
                        + w30 * key_rate_dv01(T, y, *b["DGS30"])}, index=LAB)
    krd.round(5).to_csv(RES / "stage4_key_rate_dv01.csv", index_label="par_input")
    print("\nKey-rate DV01 (per 100, par inputs bumped 1bp):\n", krd.round(4).T.to_string())
    return c, acc, krd, d


def hedge_backtest(par, fixed_vec=None):
    """fixed_vec: use these PCA loadings every day instead of the rolling
    2-year estimate (diagnostic only: full-sample loadings use future data)."""
    with Pool(4) as pool:
        Z = np.array(pool.map(boot, list(par.values), chunksize=50))
    curves = [ZeroCurve(T, z, "pchip_zero") for z in Z]
    zg = pd.read_csv(RES / "stage1_zero_curves.csv", index_col=0, parse_dates=True)
    mats = np.array([float(c[2:-1]) for c in zg.columns])
    dz = zg.diff().values * 1e4
    keys = ["DGS2", "DGS5", "DGS10", "DGS30"]
    rows, vec = [], None
    for i in range(WIN + 1, len(par) - 1):
        if vec is None or (i - WIN - 1) % STEP == 0:
            _, vec = pca(dz[i - WIN + 1:i + 1]) if fixed_vec is None else (None, fixed_vec)
            pcs = [lambda tt, j=j: np.interp(tt, mats, vec[:, j]) for j in range(3)]
        c0, c1 = curves[i], curves[i + 1]
        bonds = {k: par_bond(TENORS[k], par.iloc[i][k]) for k in keys}
        dP = {k: price(c1, *bonds[k]) - price(c0, *bonds[k]) for k in keys}
        ex = {k: np.array([shape_dv01(c0, *bonds[k])] + [shape_dv01(c0, *bonds[k], p) for p in pcs])
              for k in keys}
        tgt = ex["DGS30"]
        strategies = {"unhedged": {}}
        strategies["DV01 hedge, 10Y"] = {"DGS10": tgt[0] / ex["DGS10"][0]}
        strategies["PC1 hedge, 10Y"] = {"DGS10": tgt[1] / ex["DGS10"][1]}
        A = np.array([ex["DGS2"][1:3], ex["DGS10"][1:3]]).T
        strategies["PC1+PC2 hedge, 2Y+10Y"] = dict(zip(["DGS2", "DGS10"], np.linalg.solve(A, tgt[1:3])))
        A = np.array([ex[k][1:4] for k in ["DGS2", "DGS5", "DGS10"]]).T
        strategies["PC1-3 hedge, 2Y+5Y+10Y"] = dict(zip(["DGS2", "DGS5", "DGS10"], np.linalg.solve(A, tgt[1:4])))
        row = {"date": par.index[i + 1]}
        for s, h in strategies.items():
            row[s] = dP["DGS30"] - sum(n * dP[k] for k, n in h.items())
            row[f"gross_{s}"] = sum(abs(n) for n in h.values())
        rows.append(row)
    return pd.DataFrame(rows).set_index("date")


def main():
    par, _ = load_par()
    c, acc, krd, d = static_analysis(par)

    pnl = hedge_backtest(par)
    strat = [s for s in pnl if not s.startswith("gross_")]
    pnl[strat].round(6).to_csv(RES / "stage4_hedge_daily_pnl.csv")
    print(f"\nHedge backtest: {len(pnl)} days, {pnl.index[0].date()} to {pnl.index[-1].date()}")

    out = []
    for a, b, name in [(str(pnl.index[0].date()), str(pnl.index[-1].date()), "full 2008-26")] + REGIMES:
        p = pnl.loc[a:b]
        for s in strat:
            out.append({"period": name, "strategy": s, "days": len(p),
                        "daily_sd_per_100": p[s].std(),
                        "hedge_effectiveness_pct": 100 * (1 - p[s].var() / p["unhedged"].var()),
                        "worst_day": p[s].min(), "p1": p[s].quantile(0.01),
                        "avg_gross_hedge_notional": p[f"gross_{s}"].mean() if s != "unhedged" else 0})
    summ = pd.DataFrame(out).round(4)
    summ.to_csv(RES / "stage4_hedge_summary.csv", index=False)
    with pd.option_context("display.width", 200):
        print(summ[summ.period == "full 2008-26"].to_string(index=False))
        print(summ.pivot(index="strategy", columns="period", values="hedge_effectiveness_pct").round(1).to_string())

    # diagnostic: same backtest with full-sample (look-ahead) PCA loadings
    zg = pd.read_csv(RES / "stage1_zero_curves.csv", index_col=0, parse_dates=True)
    _, vfull = pca(zg.diff().dropna().values * 1e4)
    la = hedge_backtest(par, vfull)
    diag = pd.DataFrame([{"strategy": s, "effectiveness_rolling_pct": 100 * (1 - pnl[s].var() / pnl["unhedged"].var()),
                          "effectiveness_lookahead_pct": 100 * (1 - la[s].var() / la["unhedged"].var()),
                          "gross_rolling": pnl[f"gross_{s}"].mean(), "gross_lookahead": la[f"gross_{s}"].mean()}
                         for s in strat if s != "unhedged"]).round(2)
    diag.to_csv(RES / "stage4_lookahead_diagnostic.csv", index=False)
    print("\nDiagnostic: rolling vs full-sample (look-ahead) loadings\n", diag.to_string(index=False))

    # ---------- figures ----------
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    ax[0].plot(acc.shift_bp, acc.error_duration_only, "o-", label="duration only")
    ax[0].plot(acc.shift_bp, acc.error_with_convexity, "o-", label="duration + convexity")
    ax[0].axhline(0, color="k", lw=0.5)
    ax[0].set(title=f"30Y par bond: approximation error vs full repricing ({d.date()})",
              xlabel="Parallel shift (bp)", ylabel="Error (per 100 face)"); ax[0].legend()
    x = np.arange(len(LAB))
    ax[1].bar(x - 0.2, krd["bullet 10Y"], 0.4, label="bullet: 10Y")
    ax[1].bar(x + 0.2, krd["barbell 2Y+30Y"], 0.4, label="barbell: 2Y + 30Y, same DV01")
    ax[1].set_xticks(x, LAB)
    ax[1].set(title="Key-rate DV01 (per 100, 1bp bump of each par input)", ylabel="DV01"); ax[1].legend()
    fig.tight_layout(); fig.savefig(FIG / "stage4_convexity_keyrate.png", dpi=130); plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    for s in strat:
        ax[0].plot(pnl.index, pnl[s].cumsum(), lw=0.9, label=s)
    ax[0].set(title="Long 30Y par bond, cumulative rate P&L (per 100 face)", ylabel="P&L")
    ax[0].legend(fontsize=8)
    f = summ[summ.period != "full 2008-26"].pivot(index="period", columns="strategy",
                                                  values="hedge_effectiveness_pct")
    f = f.loc[[r[2] for r in REGIMES], [s for s in strat if s != "unhedged"]]
    f.plot.bar(ax=ax[1], width=0.8)
    ax[1].set(title="Hedge effectiveness by regime (% of variance removed)", ylabel="%", xlabel="", ylim=(0, 100))
    ax[1].tick_params(axis="x", labelrotation=20, labelsize=8); ax[1].legend(fontsize=7, loc="lower left")
    fig.tight_layout(); fig.savefig(FIG / "stage4_hedge_backtest.png", dpi=130); plt.close(fig)


if __name__ == "__main__":
    main()
