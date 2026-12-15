# US Treasury curve: construction, factor models, risk and Hull-White

Building the US Treasury yield curve from 20 years of real daily data, then using it: interpolation choices, Nelson-Siegel/Svensson fits checked against the Federal Reserve's own curve, PCA of curve moves, DV01/convexity and a 19-year hedging backtest, and a Hull-White model priced three ways.

**Data** (fetched with `scripts/fetch_rates.py`, committed in `data/raw/`, snapshot 15 Dec 2026):
- **Treasury par yields:** FRED H.15 constant-maturity yields, 11 tenors 1M-30Y, **3 Jan 2006 to 11 Dec 2026, 5,240 trading days**. Only weekend/holiday rows (every tenor blank) are removed. No trading day has a gap.
- **Fed GSW curve:** Gürkaynak-Sack-Wright fitted Svensson curve (`feds200628.csv`), used only as a benchmark. 5,235 common days, to 4 Dec 2026.
- **Short rates:** effective fed funds (2006-2026) and **SOFR, which starts on 3 Apr 2018** (2,171 days to 11 Dec 2026). SOFR has less than 10 years of history, so it is used only as an extra layer (Stage 1 spreads, Stage 5 Vasicek check), not in the 20-year analysis.

Nothing is filtered, reweighted or smoothed to improve a fit. Every modelling choice and its sensitivity is in the stage notes, and poor fits are reported as they are.

## Results

| Stage | Question | Result |
|---|---|---|
| 1 Bootstrapping | Which interpolation? | All 4 methods reprice every bond exactly, yet forwards differ by over 100 bp. Leave-one-out error at 3Y: PCHIP **2.6 bp**, flat forwards 11.9 bp. PCHIP chosen; it overshoots to -1.7% forwards at 30Y in 2008-09 (reported). |
| 2 Nelson-Siegel / Svensson | Fit vs meaning | Median RMSE: Svensson **2.8 bp**, NS 4.4 bp, NS fixed tau 10.1 bp. Fixed tau gives clean factors (corr 0.97-0.995 with level/slope/curvature); free tau doesn't (0.43-0.78). Svensson overfits: worse than NS at a hidden 20Y (13.9 vs 12.0 bp). |
| 2 vs Fed curve | Do we agree with the Fed? | Within **2.5 bp** at 2-5Y; 10Y about 5 bp below GSW, which is the on-the-run premium (CMT uses on-the-runs, GSW excludes them). |
| 3 PCA | How many factors? | Level/slope/curvature = 81.8 / 10.1 / 4.5% (**96.4%**). Rolling 2-year PCA explains 96.8% of the next month (worst 87.3%, Jul 2020). Shapes change: at zero rates the level factor's 3M loading falls to 0.01. |
| 4 Risk and hedging | Long 30Y, hedged daily 2008-2026 (4,734 days) | Variance removed: PC1-weighted 10Y hedge **85.8%**, DV01 10Y 85.0%, 2-factor 82.5%, 3-factor **66.5%** (22x gross notional; 79.9% even with hindsight loadings). Worst day: -7.39 unhedged, -3.30 PC1 hedge. |
| 5 Hull-White | Calibrate and price | Historical-vol calibration (2Y-30Y): a = 0.0185, sigma = 83 bp, RMSE 1.6 bp. Can't fit the humped vol curve: 3M vol 34 bp realised vs 83 bp model. Swaptions: analytic, tree and Monte Carlo agree within 0.5%. 1Yx5Y Bermudan 204 bp, 38% above the best European. |

![Treasury curve and interpolation](figures/stage1_curves_latest.png)

![Hedging backtest](figures/stage4_hedge_backtest.png)

## Stages
| Stage | Topic | Note | Script |
|---|---|---|---|
| 1 | Par to zero/forward curves, four interpolation methods, leave-one-out test; SOFR spreads | [notes/01](notes/01_bootstrapping.md) | `stage1_bootstrap.py`, `stage1_short_end.py` |
| 2 | Nelson-Siegel (fixed and free tau), Svensson, comparison with the Fed GSW curve | [notes/02](notes/02_nelson_siegel.md) | `stage2_nelson_siegel.py` |
| 3 | PCA of daily curve changes, regimes, out-of-sample, link to Nelson-Siegel | [notes/03](notes/03_pca.md) | `stage3_pca.py` |
| 4 | DV01, duration, convexity, key-rate DV01, bullet vs barbell, hedging backtest | [notes/04](notes/04_risk_and_hedging.md) | `stage4_risk_hedging.py` |
| 5 | Hull-White: calibration, caps, swaptions (Jamshidian), trinomial tree, Bermudans, LSM Monte Carlo; Vasicek on SOFR | [notes/05](notes/05_hull_white.md) | `stage5_hull_white.py` |

## Conventions and settings
- Zero rates continuously compounded. Tenors up to 1Y are zero-coupon bills (bond-equivalent quote); longer tenors are semi-annual par bonds. Day counts and settlement are ignored.
- Curve models are fitted to par yields, each tenor weighted equally. Leave-one-out tests hide 3Y, 7Y or 20Y (Stage 2 on every 5th day, to keep run time down).
- PCA on daily zero-rate changes (bp), 17 maturities 3M-30Y. Rolling window 504 days, re-estimated every 21 days. No look-ahead in the hedging backtest. The look-ahead version is reported only as a diagnostic.
- Hedging P&L = same cash flows repriced on the next day's curve (carry and roll-down excluded on purpose).
- Hull-White calibrated to the last year of realised zero-rate vol (2025-12-12 to 2026-12-11), 2Y-30Y.

## Limitations
- No market option data: Stage 5 prices use historical volatility, not market cap/swaption vols, and are not compared with market prices.
- CMT yields are smoothed constant-maturity yields, not individual bonds, so there's no bond-specific (CUSIP) richness/cheapness or repo specialness.
- One-factor Hull-White can't produce humped vol or imperfect correlation between rates.
- The hedge backtest excludes transaction and financing costs.
- SOFR covers only 2018-2026.

## Run it
```
pip install -r requirements.txt
python scripts/run_all.py      # about 5 minutes on 4 cores, rebuilds results/ and figures/
python -m pytest               # 25 tests
```
Code: `src/rates/` (`data.py`, `curve.py`, `nelson_siegel.py`, `pca.py`, `risk.py`, `hull_white.py`).
