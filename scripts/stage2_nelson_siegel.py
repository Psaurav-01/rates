"""Stage 2: Nelson-Siegel and Svensson fitted every day 2006-2026,
compared with the market, with the Stage 1 bootstrap, and with the Fed's GSW curve.

Outputs
  results/stage2_ns_params.csv, stage2_nss_params.csv   daily parameters + RMSE (bp)
  results/stage2_fit_summary.csv     in-sample fit and leave-one-out, by model
  results/stage2_residuals_by_tenor.csv   mean and mean-abs par residual (bp)
  results/stage2_gsw_comparison.csv  our zero curves minus the Fed GSW curve (bp)
  results/stage2_factor_check.csv    NS factors vs simple curve measures
  figures/stage2_fits.png            latest fit + residuals by tenor
  figures/stage2_factors.png         NS level / slope / curvature over 20 years
"""
from __future__ import annotations

from multiprocessing import Pool

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import FIG, RES
from rates.curve import bootstrap, model_par_yields
from rates.data import LABELS, TENORS, load_gsw, load_par
from rates.nelson_siegel import DL_TAU, NSCurve, fit

T = np.array(list(TENORS.values()))
LAB = [LABELS[k] for k in TENORS]
LOO = ["DGS3", "DGS7", "DGS20"]
LOO_EVERY = 5                      # leave-one-out on every 5th day (run time)
GSW_T = [2, 5, 10, 20, 30]
NAMES = {"dl": "Nelson-Siegel, fixed tau (Diebold-Li, 3 params)",
         "ns": "Nelson-Siegel, free tau (4 params)", "nss": "Svensson (6 params)"}


def run_chunk(args):
    """Fit a contiguous block of days, warm-starting from the previous day."""
    model, dates, Y, loo_flags = args
    svensson = model == "nss"
    ftau = DL_TAU if model == "dl" else None
    rows, x = [], None
    for d, y, do_loo in zip(dates, Y, loo_flags):
        c, rmse, x = fit(T, y, svensson, x, ftau)
        res = (model_par_yields(c, T) - y) * 1e4
        row = {"date": d, "rmse_bp": rmse, **{f"p{i}": v for i, v in enumerate(x)},
               **{f"res_{l}": r for l, r in zip(LAB, res)}}
        if do_loo:
            for sid in LOO:
                keep = np.array([k != sid for k in TENORS])
                c2, _, _ = fit(T[keep], y[keep], svensson, x, ftau)
                row[f"loo_{LABELS[sid]}_bp"] = (model_par_yields(c2, [TENORS[sid]])[0]
                                                - y[list(TENORS).index(sid)]) * 1e4
        rows.append(row)
    return rows


def fit_all(par, model):
    path = RES / f"stage2_{model}_params.csv"
    if path.exists():  # reuse saved fits (delete the file to refit)
        return pd.read_csv(path, index_col=0, parse_dates=True)
    svensson = model == "nss"
    idx = np.arange(len(par))
    chunks = np.array_split(idx, 8)
    jobs = [(model, par.index[c], par.values[c], (c % LOO_EVERY == 0)) for c in chunks]
    with Pool(4) as pool:
        out = pool.map(run_chunk, jobs)
    df = pd.DataFrame([r for rows in out for r in rows]).set_index("date")
    names = ["b0", "b1", "b2", "b3", "tau1", "gap"] if svensson else ["b0", "b1", "b2", "tau1"]
    df = df.rename(columns={f"p{i}": n for i, n in enumerate(names)})
    if svensson:
        df["tau2"] = df["tau1"] + df["gap"]
    df.to_csv(path)
    return df


def curve_from_row(r, svensson):
    if svensson is True or svensson == "nss":
        return NSCurve([r.b0, r.b1, r.b2, r.b3], r.tau1, r.tau2)
    return NSCurve([r.b0, r.b1, r.b2], r.tau1)


def main():
    par, _ = load_par()
    fits = {}
    for name in ["dl", "ns", "nss"]:
        fits[name] = fit_all(par, name)
        print(f"{name}: fitted {len(fits[name])} days")

    # ---------- fit summary ----------
    s1 = pd.read_csv(RES / "stage1_loo_errors.csv", parse_dates=["date"])
    s1 = s1[s1.method == "pchip_zero"].set_index("date")
    loo_days = par.index[::LOO_EVERY]
    rows = []
    for name, df in fits.items():
        row = {"model": NAMES[name],
               "median_rmse_bp": df.rmse_bp.median(), "p90_rmse_bp": df.rmse_bp.quantile(0.9),
               "max_rmse_bp": df.rmse_bp.max(), "worst_day": df.rmse_bp.idxmax().date()}
        for l in ["3Y", "7Y", "20Y"]:
            row[f"loo_{l}_mae_bp"] = df[f"loo_{l}_bp"].abs().mean()
        rows.append(row)
    rows.append({"model": "PCHIP bootstrap (Stage 1, exact fit)", "median_rmse_bp": 0, "p90_rmse_bp": 0,
                 "max_rmse_bp": 0, "worst_day": "",
                 **{f"loo_{l}_mae_bp": s1.loc[loo_days, f"loo_{l}_bp"].abs().mean() for l in ["3Y", "7Y", "20Y"]}})
    summ = pd.DataFrame(rows).round(2)
    summ.to_csv(RES / "stage2_fit_summary.csv", index=False)
    print(summ.to_string(index=False))

    rbt = pd.DataFrame({f"{n}_{stat}": (fits[n][[f"res_{l}" for l in LAB]].mean() if stat == "mean"
                                         else fits[n][[f"res_{l}" for l in LAB]].abs().mean()).values
                        for n in fits for stat in ["mean", "mae"]}, index=LAB).round(2)
    rbt.to_csv(RES / "stage2_residuals_by_tenor.csv", index_label="tenor")
    print("\npar residual by tenor (model - market, bp):\n", rbt.to_string())

    # ---------- comparison with the Fed GSW curve ----------
    gsw = load_gsw()
    common = par.index.intersection(gsw.index)
    gz = gsw.loc[common, [f"SVENY{t:02d}" for t in GSW_T]] / 100
    pch = pd.read_csv(RES / "stage1_zero_curves.csv", index_col=0, parse_dates=True).loc[common]
    comp = []
    for t in GSW_T:
        g = gz[f"SVENY{t:02d}"]
        ours = {"PCHIP bootstrap": pch[f"z_{t}y"],
                "NSS (ours)": pd.Series([curve_from_row(r, True).zero(t) for r in fits["nss"].loc[common].itertuples()], index=common),
                "NS fixed tau (ours)": pd.Series([curve_from_row(r, False).zero(t) for r in fits["dl"].loc[common].itertuples()], index=common),
                "NS (ours)": pd.Series([curve_from_row(r, False).zero(t) for r in fits["ns"].loc[common].itertuples()], index=common)}
        for k, v in ours.items():
            dlt = ((v - g) * 1e4).dropna()
            comp.append({"maturity_y": t, "curve": k, "mean_bp": dlt.mean(), "mae_bp": dlt.abs().mean(),
                         "p95_abs_bp": dlt.abs().quantile(0.95), "days": len(dlt)})
    comp = pd.DataFrame(comp).round(2)
    comp.to_csv(RES / "stage2_gsw_comparison.csv", index=False)
    print(f"\nvs Fed GSW zero curve, {common[0].date()} to {common[-1].date()} ({len(common)} days):")
    print(comp.pivot(index="curve", columns="maturity_y", values="mae_bp").to_string())
    print(comp.pivot(index="curve", columns="maturity_y", values="mean_bp").to_string())

    # ---------- what the NS factors mean ----------
    ns = fits["dl"]
    chk = pd.DataFrame([
        {"factor": "level b0", "compared_with": "30Y par", "corr": ns.b0.corr(par.DGS30)},
        {"factor": "short end b0+b1", "compared_with": "3M par", "corr": (ns.b0 + ns.b1).corr(par.DGS3MO)},
        {"factor": "slope -b1", "compared_with": "10Y - 3M", "corr": (-ns.b1).corr(par.DGS10 - par.DGS3MO)},
        {"factor": "curvature b2", "compared_with": "2x2Y - 3M - 10Y", "corr": ns.b2.corr(2 * par.DGS2 - par.DGS3MO - par.DGS10)},
    ]).round(3)
    chk.to_csv(RES / "stage2_factor_check.csv", index=False)
    print("\n", chk.to_string(index=False))
    nsf = fits["ns"]
    chk2 = pd.DataFrame([{"model": n, "factor": f, "corr": v} for n, src in [("NS fixed tau", ns), ("NS free tau", nsf)]
                         for f, v in [("b0 vs 30Y", src.b0.corr(par.DGS30)),
                                      ("-b1 vs 10Y-3M", (-src.b1).corr(par.DGS10 - par.DGS3MO)),
                                      ("b2 vs 2x2Y-3M-10Y", src.b2.corr(2 * par.DGS2 - par.DGS3MO - par.DGS10)),
                                      ("median daily |change| b2 (bp)", src.b2.diff().abs().median() * 1e4)]]).round(3)
    chk2.to_csv(RES / "stage2_factor_stability.csv", index=False)
    print(chk2.pivot(index="factor", columns="model", values="corr").to_string())
    print("NS free tau1 percentiles (y):", nsf.tau1.quantile([0.05, 0.5, 0.95]).round(2).to_dict(),
          "days at bounds:", int(((nsf.tau1 < 0.081) | (nsf.tau1 > 14.99)).sum()))
    nss = fits["nss"]
    print("NSS |b2| or |b3| > 0.2 on", int(((nss.b2.abs() > 0.2) | (nss.b3.abs() > 0.2)).sum()), "days;",
          "median daily |change| in b0:", round(nss.b0.diff().abs().median() * 1e4, 1), "bp (NSS) vs",
          round(nsf.b0.diff().abs().median() * 1e4, 1), "bp (NS free tau)")
    for y in [2008, 2012, 2020, 2023, 2026]:
        print(f"  {y}: median RMSE DL {ns.loc[str(y), 'rmse_bp'].median():.2f}bp, NS {nsf.loc[str(y), 'rmse_bp'].median():.2f}bp, NSS {nss.loc[str(y), 'rmse_bp'].median():.2f}bp")

    # ---------- figure: latest common date fit + residuals ----------
    d = common[-1]
    y = par.loc[d].values
    tt = np.linspace(1 / 12, 30, 400)
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    ax[0].plot(T, y * 100, "ko", label="Market par yield (CMT)")
    for n, lab in [("dl", "NS fixed tau"), ("ns", "NS free tau"), ("nss", "Svensson")]:
        c = curve_from_row(next(fits[n].loc[[d]].itertuples()), n == "nss")
        ptt = np.r_[np.array([1 / 12, 0.25, 0.5, 0.75, 1.0]), np.arange(1.5, 30.01, 0.5)]
        ax[0].plot(ptt, model_par_yields(c, ptt) * 100, label=f"{lab} par curve")
    g = gsw.loc[d]
    ax[0].plot(range(1, 31), [g[f"SVENPY{t:02d}"] for t in range(1, 31)], "--", color="grey", label="Fed GSW par curve")
    ax[0].set(title=f"Fits on {d.date()}", xlabel="Maturity (years)", ylabel="%"); ax[0].legend(fontsize=8)
    w = 0.27
    xs = np.arange(len(LAB))
    for k, (n, lab) in enumerate([("dl", "NS fixed tau"), ("ns", "NS free tau"), ("nss", "Svensson")]):
        ax[1].bar(xs + (k - 1) * w, rbt[f"{n}_mae"], w, label=lab)
    ax[1].set_xticks(xs, LAB)
    ax[1].set(title="Average absolute par-yield error by tenor, 2006-2026", ylabel="bp"); ax[1].legend()
    fig.tight_layout(); fig.savefig(FIG / "stage2_fits.png", dpi=130); plt.close(fig)

    fig, ax = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
    ax[0].plot(ns.index, ns.b0 * 100, lw=0.8, label="level b0")
    ax[0].plot(ns.index, -ns.b1 * 100, lw=0.8, label="slope -b1 (long minus short)")
    ax[0].plot(ns.index, ns.b2 * 100, lw=0.8, label="curvature b2")
    ax[0].axhline(0, color="k", lw=0.5)
    ax[0].set(ylabel="%", title=f"Nelson-Siegel factors with tau fixed at {DL_TAU:.2f}y (Diebold-Li)")
    ax[0].legend(fontsize=8)
    ax[1].plot(ns.index, ns.rmse_bp, lw=0.6, label="NS fixed tau")
    ax[1].plot(nsf.index, nsf.rmse_bp, lw=0.6, label="NS free tau")
    ax[1].plot(nss.index, nss.rmse_bp, lw=0.6, label="Svensson")
    ax[1].set_ylim(0, 40)
    ax[1].set(ylabel="RMSE (bp)", title="Daily fit error across 11 tenors"); ax[1].legend()
    fig.tight_layout(); fig.savefig(FIG / "stage2_factors.png", dpi=130); plt.close(fig)


if __name__ == "__main__":
    main()
