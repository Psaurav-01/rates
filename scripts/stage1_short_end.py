"""Stage 1 (extra layer): SOFR against fed funds and Treasury bills.

SOFR is only published from 3 Apr 2018, so this is a 2018-2026 side analysis,
not part of the 20-year curve work. Outputs
  results/stage1_short_end.csv       spread statistics (bp)
  figures/stage1_sofr.png            SOFR, fed funds, 1M bill and the spreads
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import FIG, RES
from rates.data import load_par, load_short_rates


def main():
    par, _ = load_par()
    sr = load_short_rates()
    df = pd.concat([sr, par[["DGS1MO", "DGS3MO"]]], axis=1).dropna()
    print(f"SOFR sample: {df.index[0].date()} to {df.index[-1].date()}, {len(df)} days "
          "(days with SOFR, fed funds and a Treasury quote)")
    # 1M bill is quoted bond-equivalent; SOFR/DFF are money-market (act/360).
    # Put the bill on the same act/360 simple basis before comparing.
    bill_mm = 2 * ((1 + df["DGS1MO"] / 2) ** (1 / 12) - 1) * 12 * 360 / 365
    spreads = pd.DataFrame({
        "SOFR - fed funds": (df["SOFR"] - df["DFF"]) * 1e4,
        "SOFR - 1M bill (act/360)": (df["SOFR"] - bill_mm) * 1e4,
    })
    rows = []
    for c in spreads:
        s = spreads[c]
        rows.append({"spread": c, "mean_bp": s.mean(), "median_bp": s.median(),
                     "sd_bp": s.std(), "min_bp": s.min(), "max_bp": s.max(),
                     "max_date": s.idxmax().date(), "pct_days_positive": 100 * (s > 0).mean()})
    out = pd.DataFrame(rows).round(2)
    out.to_csv(RES / "stage1_short_end.csv", index=False)
    print(out.to_string(index=False))
    for y in sorted(set(spreads.index.year)):
        s = spreads.loc[str(y), "SOFR - fed funds"]
        print(f"  {y}: SOFR - fed funds mean {s.mean():6.1f}bp, sd {s.std():5.1f}bp")

    fig, ax = plt.subplots(1, 2, figsize=(13, 4.6))
    ax[0].plot(df.index, df["SOFR"] * 100, lw=0.8, label="SOFR")
    ax[0].plot(df.index, df["DFF"] * 100, lw=0.8, label="Effective fed funds")
    ax[0].plot(df.index, bill_mm * 100, lw=0.8, label="1M T-bill (act/360)")
    ax[0].set(title="Overnight rates and 1M bill, 2018-2026", ylabel="%"); ax[0].legend()
    for c in spreads:
        ax[1].plot(spreads.index, spreads[c], lw=0.7, label=c)
    ax[1].axhline(0, color="k", lw=0.6)
    ax[1].set(title="Spreads (bp)", ylabel="bp", ylim=(-60, 60)); ax[1].legend()
    clipped = int((spreads.abs() > 60).any(axis=1).sum())
    ax[1].text(0.01, 0.02, f"{clipped} days outside +/-60bp not shown (e.g. Sep 2019 repo spike)",
               transform=ax[1].transAxes, fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "stage1_sofr.png", dpi=130); plt.close(fig)


if __name__ == "__main__":
    main()
