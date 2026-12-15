"""Stage 1: bootstrap zero and forward curves from Treasury par yields,
and compare four interpolation methods on every trading day 2006-2026.

Outputs
  results/stage1_cleaning_log.csv     what was removed from the raw file and why
  results/stage1_method_comparison.csv  repricing, forward smoothness, leave-one-out
  results/stage1_loo_errors.csv       daily leave-one-out errors (bp)
  results/stage1_zero_curves.csv      daily zero curve (chosen method) on a fixed grid
  figures/stage1_curves_latest.png    par / zero / forward on the latest date
  figures/stage1_history.png          zero curves on five dates + 2s10s history
"""
from __future__ import annotations

from multiprocessing import Pool

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import FIG, RES
from rates.curve import METHODS, bootstrap, model_par_yields
from rates.data import LABELS, TENORS, load_par, load_raw

T = np.array(list(TENORS.values()))
GRID_M = np.arange(1, 361) / 12          # monthly grid, 1M to 30Y
OUT_GRID = np.array([0.25, 0.5, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20, 25, 30], float)
LOO = ["DGS3", "DGS7", "DGS20"]          # interior tenors to hide and predict
CHOSEN = "pchip_zero"


def one_day(args):
    date, y = args
    rows, zeros = [], None
    for m in METHODS:
        c = bootstrap(T, y, m)
        rep = np.max(np.abs(model_par_yields(c, T) - y)) * 1e4
        f = c.forward(GRID_M) * 1e4
        row = {"date": date, "method": m, "reprice_bp": rep,
               "max_fwd_jump_bp": np.max(np.abs(np.diff(f))),
               "fwd_rms_2nd_diff_bp": np.sqrt(np.mean(np.diff(f, 2) ** 2)),
               "min_fwd_pct": f.min() / 100}
        for sid in LOO:
            keep = np.array([k != sid for k in TENORS])
            c2 = bootstrap(T[keep], y[keep], m)
            pred = model_par_yields(c2, [TENORS[sid]])[0]
            row[f"loo_{LABELS[sid]}_bp"] = (pred - y[list(TENORS).index(sid)]) * 1e4
        rows.append(row)
        if m == CHOSEN:
            zeros = c.zero(OUT_GRID)
    return rows, zeros


def main():
    raw = load_raw()
    par, dff = load_par(raw)
    dgs = list(TENORS)
    log = pd.DataFrame([
        {"step": "raw rows (FRED, 7-day calendar)", "rows": len(raw)},
        {"step": "removed: every Treasury tenor blank (weekends/holidays)",
         "rows": int((~raw[dgs].notna().any(axis=1)).sum())},
        {"step": "trading days with some tenors blank", "rows": int(par.isna().any(axis=1).sum())},
        {"step": "trading days kept", "rows": len(par)},
        {"step": "first date", "rows": str(par.index[0].date())},
        {"step": "last date", "rows": str(par.index[-1].date())},
    ])
    log.to_csv(RES / "stage1_cleaning_log.csv", index=False)
    print(log.to_string(index=False))

    jobs = [(d, r.values) for d, r in par.iterrows()]
    with Pool() as pool:
        out = pool.map(one_day, jobs, chunksize=40)
    daily = pd.DataFrame([r for rows, _ in out for r in rows])
    zeros = pd.DataFrame([z for _, z in out], index=par.index,
                         columns=[f"z_{g:g}y" for g in OUT_GRID])
    zeros.to_csv(RES / "stage1_zero_curves.csv")
    loo_cols = [c for c in daily if c.startswith("loo_")]
    daily[["date", "method"] + loo_cols].to_csv(RES / "stage1_loo_errors.csv", index=False)

    g = daily.groupby("method")
    summ = pd.DataFrame({
        "method": [METHODS[m] for m in g.groups],
        "max_reprice_error_bp": g["reprice_bp"].max().values,
        "median_max_fwd_jump_bp": g["max_fwd_jump_bp"].median().values,
        "median_fwd_roughness_bp": g["fwd_rms_2nd_diff_bp"].median().values,
        "days_with_negative_fwd": g["min_fwd_pct"].apply(lambda s: int((s < 0).sum())).values,
    }, index=list(g.groups))
    for c in loo_cols:
        summ[c.replace("_bp", "_mae_bp")] = g[c].apply(lambda s: s.abs().mean()).values
        summ[c.replace("_bp", "_p95_bp")] = g[c].apply(lambda s: s.abs().quantile(0.95)).values
    summ = summ.loc[list(METHODS)]
    summ.round(3).to_csv(RES / "stage1_method_comparison.csv", index_label="key")
    with pd.option_context("display.width", 200):
        print(summ.round(2).T.to_string())

    # ---------- figure 1: latest date, par / zero / forward by method ----------
    d = par.index[-1]
    y = par.loc[d].values
    tt = np.linspace(1 / 12, 30, 600)
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    ax[0].plot(T, y * 100, "ko", label="Par yield (market)")
    c = bootstrap(T, y, CHOSEN)
    ax[0].plot(tt, c.zero(tt) * 100, label="Zero rate (PCHIP)")
    ax[0].plot(tt, c.forward(tt) * 100, label="Instantaneous forward (PCHIP)")
    ax[0].set(title=f"US Treasury curve, {d.date()}", xlabel="Maturity (years)", ylabel="%")
    ax[0].legend()
    for m in METHODS:
        ax[1].plot(tt, bootstrap(T, y, m).forward(tt) * 100, label=METHODS[m], lw=1.3)
    ax[1].set(title="Same data, four interpolation methods: forward curves",
              xlabel="Maturity (years)", ylabel="Forward rate %")
    ax[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "stage1_curves_latest.png", dpi=130); plt.close(fig)

    # ---------- figure 2: history ----------
    picks = ["2007-06-29", "2012-07-25", "2020-08-04", "2023-07-03", str(d.date())]
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    for p in picks:
        p = par.index[par.index.get_indexer([pd.Timestamp(p)], method="nearest")[0]]
        ax[0].plot(tt, bootstrap(T, par.loc[p].values, CHOSEN).zero(tt) * 100, label=str(p.date()))
    ax[0].set(title="Zero curves on five dates", xlabel="Maturity (years)", ylabel="Zero rate %")
    ax[0].legend()
    ax[1].plot(par.index, (par["DGS10"] - par["DGS2"]) * 1e4, lw=0.8, color="tab:blue")
    ax[1].axhline(0, color="k", lw=0.6)
    ax[1].set(title="10Y minus 2Y par yield (bp)", ylabel="bp")
    fig.tight_layout(); fig.savefig(FIG / "stage1_history.png", dpi=130); plt.close(fig)

    s = (par["DGS10"] - par["DGS2"]) * 1e4
    print(f"2s10s: min {s.min():.0f}bp on {s.idxmin().date()}, max {s.max():.0f}bp on {s.idxmax().date()}, "
          f"inverted on {(s < 0).sum()} days")
    print("latest par:", dict(zip([LABELS[k] for k in TENORS], np.round(y * 100, 2))))
    print("latest zero (PCHIP):", dict(zip(OUT_GRID, np.round(c.zero(OUT_GRID) * 100, 3))))


if __name__ == "__main__":
    main()
