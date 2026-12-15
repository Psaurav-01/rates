"""Stage 3: PCA of daily zero-curve changes, 2006-2026, by regime and out of sample.

Input: results/stage1_zero_curves.csv (PCHIP bootstrap, 17 maturities 3M-30Y).
Outputs
  results/stage3_explained_variance.csv   share of variance by PC, full sample and regimes
  results/stage3_loadings.csv             full-sample loadings
  results/stage3_regime_similarity.csv    |cos| between regime and full-sample loadings
  results/stage3_out_of_sample.csv        rolling 2y PCA: in-sample vs next-month share
  results/stage3_ns_link.csv              PCA vs Nelson-Siegel (fixed tau) factors
  figures/stage3_loadings.png             loadings + explained variance by regime
  figures/stage3_regimes.png              PC1 and PC2 loadings by regime
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import FIG, RES
from rates.data import load_par
from rates.nelson_siegel import DL_TAU, _C, _L
from rates.pca import cosine, pca

REGIMES = [("2006-01-03", "2008-12-15", "2006-08 pre-ZLB / GFC"),
           ("2008-12-16", "2015-12-16", "2008-15 zero rates"),
           ("2015-12-17", "2020-03-13", "2015-20 normalisation"),
           ("2020-03-16", "2022-03-16", "2020-22 zero rates"),
           ("2022-03-17", "2026-12-11", "2022-26 hikes, high rates")]
WIN, STEP = 504, 21   # rolling: 2 years of history, re-estimated monthly


def main():
    z = pd.read_csv(RES / "stage1_zero_curves.csv", index_col=0, parse_dates=True)
    mats = np.array([float(c[2:-1]) for c in z.columns])
    dz = z.diff().dropna() * 1e4            # daily changes in bp
    print(f"{len(dz)} daily changes, {dz.index[0].date()} to {dz.index[-1].date()}, {len(mats)} maturities")

    share, vec = pca(dz.values)
    ev_rows = [{"sample": "full 2006-26", "days": len(dz), **{f"PC{i+1}": share[i] for i in range(3)},
                "PC1-3": share[:3].sum(), "PC1_daily_vol_bp": np.sqrt(np.var(dz.values @ vec[:, 0]))}]
    load = pd.DataFrame(vec, index=mats, columns=["PC1 level", "PC2 slope", "PC3 curvature"])
    load.round(4).to_csv(RES / "stage3_loadings.csv", index_label="maturity_y")
    print(load.round(3).T.to_string())

    # robustness: PCA on raw par-yield changes (no bootstrap/interpolation involved)
    par, _ = load_par()
    sp, _ = pca(par.diff().dropna().values * 1e4)
    ev_rows.append({"sample": "full, par yields (check)", "days": len(par) - 1,
                    **{f"PC{i+1}": sp[i] for i in range(3)}, "PC1-3": sp[:3].sum()})

    reg_vec, sim = {}, []
    for a, b, name in REGIMES:
        d = dz.loc[a:b]
        s, v = pca(d.values)
        reg_vec[name] = v
        ev_rows.append({"sample": name, "days": len(d), **{f"PC{i+1}": s[i] for i in range(3)},
                        "PC1-3": s[:3].sum(), "PC1_daily_vol_bp": np.sqrt(np.var(d.values @ v[:, 0]))})
        sim.append({"regime": name, **{f"PC{j+1}_cos_vs_full": cosine(v[:, j], vec[:, j]) for j in range(3)},
                    "PC1_loading_3M": v[0, 0], "PC1_loading_10Y": v[list(mats).index(10.0), 0]})
    ev = pd.DataFrame(ev_rows)
    ev.round(4).to_csv(RES / "stage3_explained_variance.csv", index=False)
    sim = pd.DataFrame(sim).round(3)
    sim.to_csv(RES / "stage3_regime_similarity.csv", index=False)
    print("\n", ev.round(3).to_string(index=False))
    print("\n", sim.to_string(index=False))

    # ---------- out of sample: does a 2y PCA explain next month's moves? ----------
    X = dz.values
    rows = []
    for start in range(WIN, len(X) - STEP + 1, STEP):
        s_in, v = pca(X[start - WIN:start])
        nxt = X[start:start + STEP]
        nxt = nxt - X[start - WIN:start].mean(0)
        resid = nxt - nxt @ v @ v.T
        rows.append({"date": dz.index[start], "in_sample_3pc": s_in[:3].sum(),
                     "next_month_3pc": 1 - (resid ** 2).sum() / (nxt ** 2).sum(),
                     "next_month_1pc": 1 - ((nxt - nxt @ v[:, :1] @ v[:, :1].T) ** 2).sum() / (nxt ** 2).sum()})
    oos = pd.DataFrame(rows).set_index("date")
    oos.round(4).to_csv(RES / "stage3_out_of_sample.csv")
    print(f"\nrolling {WIN}-day PCA, {len(oos)} months: in-sample 3-PC share median "
          f"{oos.in_sample_3pc.median():.3f}; next-month median {oos.next_month_3pc.median():.3f}, "
          f"5th pct {oos.next_month_3pc.quantile(0.05):.3f}, worst {oos.next_month_3pc.min():.3f} "
          f"({oos.next_month_3pc.idxmin().date()})")

    # ---------- link to Nelson-Siegel (Stage 2, fixed tau) ----------
    x = mats / DL_TAU
    ns_load = {"level (1)": np.ones_like(mats), "slope (-L)": -_L(x), "curvature (C)": _C(x)}
    dl = pd.read_csv(RES / "stage2_dl_params.csv", index_col=0, parse_dates=True)
    dl_chg = dl[["b0", "b1", "b2"]].diff().loc[dz.index] * 1e4
    scores = pd.DataFrame(dz.values @ vec, index=dz.index)
    link = []
    for j, (k, l) in enumerate(ns_load.items()):
        lc = l - l.mean() if j > 0 else l
        b = dl_chg.iloc[:, j] * (-1 if j == 1 else 1)
        link.append({"PC": f"PC{j+1}", "NS_factor": k, "loading_cos": cosine(vec[:, j], lc),
                     "score_corr_with_NS_beta_change": scores[j].corr(b)})
    link = pd.DataFrame(link).round(3)
    link.to_csv(RES / "stage3_ns_link.csv", index=False)
    print("\n", link.to_string(index=False))

    # ---------- figures ----------
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    for c in load:
        ax[0].plot(mats, load[c], marker="o", ms=3, label=c)
    ax[0].axhline(0, color="k", lw=0.5)
    ax[0].set(title="PCA loadings, daily zero-rate changes 2006-2026", xlabel="Maturity (years)", ylabel="Loading")
    ax[0].legend()
    e = ev[ev["sample"].isin([r[2] for r in REGIMES] + ["full 2006-26"])]
    bottom = np.zeros(len(e))
    for i in range(3):
        ax[1].bar(range(len(e)), e[f"PC{i+1}"] * 100, bottom=bottom, label=f"PC{i+1}")
        bottom += e[f"PC{i+1}"].values * 100
    ax[1].set_xticks(range(len(e)), [s.replace(" ", "\n", 1) for s in e["sample"]], fontsize=8)
    ax[1].set(ylim=(50, 100), ylabel="% of variance", title="Variance explained by regime")
    ax[1].legend(loc="lower right")
    fig.tight_layout(); fig.savefig(FIG / "stage3_loadings.png", dpi=130); plt.close(fig)

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
    for name, v in reg_vec.items():
        for j in range(2):
            ax[j].plot(mats, v[:, j], marker="o", ms=3, label=name)
    ax[0].set(title="PC1 (level) loadings by regime", xlabel="Maturity (years)")
    ax[1].set(title="PC2 (slope) loadings by regime", xlabel="Maturity (years)")
    ax[0].legend(fontsize=8)
    for a in ax[:2]:
        a.axhline(0, color="k", lw=0.5)
    ax[2].plot(oos.index, oos.in_sample_3pc * 100, label="in sample (last 2y)")
    ax[2].plot(oos.index, oos.next_month_3pc * 100, label="next month (out of sample)")
    ax[2].set(title="Share of variance explained by 3 PCs", ylabel="%", ylim=(60, 100)); ax[2].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "stage3_regimes.png", dpi=130); plt.close(fig)


if __name__ == "__main__":
    main()
