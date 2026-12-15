# Stage 1: Bootstrapping the Treasury curve

**Data.** FRED H.15 constant-maturity Treasury (CMT) yields, 11 tenors (1M, 3M, 6M, 1Y, 2Y, 3Y, 5Y, 7Y, 10Y, 20Y, 30Y), downloaded 15 Dec 2026 with `scripts/fetch_rates.py`. **5,240 trading days, 2006-01-03 to 2026-12-11.** FRED lines the file up on a 7-day calendar, so 2,411 weekend/holiday rows with every tenor blank are removed. No trading day has a partial gap. Nothing else is changed. Log: `results/stage1_cleaning_log.csv`.

## From par yields to a zero curve
CMT yields are **par yields**: the coupon at which a bond of that maturity would price at 100. A 10Y par yield mixes discounting at 0.5, 1, ..., 10 years, so it is not the rate for money paid in 10 years. That rate is the **zero rate** z(T), with discount factor D(T) = exp(-z T). The **instantaneous forward** f(T) = d(zT)/dT is the rate for borrowing over a tiny period starting at T.

Conventions used (stated in `src/rates/curve.py`):
- Tenors up to 1Y are treated as zero-coupon bills: D(T) = (1 + y/2)^(-2T), because H.15 quotes bills on a bond-equivalent (semi-annual) basis.
- Tenors above 1Y are par bonds with semi-annual coupons: y/2 x sum D(k/2) + D(T) = 1.
- Day counts, settlement and accrued interest are ignored. CMT yields are already read off a fitted par curve, so this is the standard simplification.

**Bootstrapping** finds the 11 zero rates at the pillars so every instrument reprices exactly. Between pillars we need an **interpolation rule**, and for a 20Y bond the coupons at 10.5 to 19.5 years depend on it. I solve all 11 pillars together (needed for spline methods, where one pillar moves the whole curve). Every method reprices every instrument on every day to under 0.000001 bp.

## Four interpolation methods, 5,240 days each

| Method | Median worst 1-month forward jump | Days with a negative forward | Leave-one-out error, mean abs (3Y / 7Y / 20Y) |
|---|---|---|---|
| Linear in zero rate | 56 bp | 16 | 4.7 / 6.3 / 15.9 bp |
| Flat forwards (log-linear D) | 48 bp | 16 | 11.9 / 4.4 / 12.0 bp |
| Natural cubic spline in zero | 12 bp | 99 | 3.3 / 3.4 / 12.7 bp |
| **Monotone cubic (PCHIP) in zero** | 13 bp | 117 | **2.6** / 3.8 / **12.0** bp |

*Leave-one-out*: hide one tenor, bootstrap without it, predict its par yield, compare with the market. It is an honest out-of-sample test of the interpolation.

1. **Repricing is not a test.** All four methods hit the market exactly, yet their forward curves differ by more than 100 bp around 10-20Y (figure `stage1_curves_latest.png`). The forward curve shows the interpolation choice; the zero curve hides it.
2. **Linear zero and flat forward are rough.** Their forwards jump at every pillar (sawtooth or steps). That is bad for anything priced off forwards (FRAs, swaps, caps).
3. **Splines are smooth but can overshoot.** In 2008-09 the 20Y par yield sat far above the 30Y. The splines then bend the forward curve down to -1.7% at 30Y. That is an artefact, not a market rate. Linear zero and flat forwards never do this (their 16 negative-forward days are 1-13 bp at the very short end in 2008-2020, when bill yields were near 0).
4. **Choice: PCHIP.** Best or close to best out-of-sample, smooth forwards, and *local* (moving one pillar only changes the curve next to it). Locality matters in Stage 4 for key-rate DV01. Its weakness (long-end overshoot in 2008-09) is reported, not hidden.

**The 20Y anomaly.** The 20Y par yield was above the 30Y on 34% of days: all of 2006-07, most of 2008, and all of 2022-24 (and on 11 Dec 2026: 5.30% vs 5.26%). In 2006-08 the 30Y bond had just been relaunched after a 4-year gap and was in high demand; since 2020 the relaunched 20Y bond trades cheap. Either way it is supply and liquidity, not rate expectations. Any curve that fits it exactly bends, so forwards peak around 15-17Y. Expect Nelson-Siegel (Stage 2) to miss 20Y.

**History.** 2s10s (10Y minus 2Y par) ranged from +291 bp (Feb 2011) to -108 bp (3 Jul 2023) and was inverted on 779 days (figure `stage1_history.png`).

## Extra layer: SOFR (2018-04-03 to 2026-12-11 only)
SOFR (the secured overnight rate that replaced LIBOR) starts in April 2018, so it is a side analysis, not part of the 20-year work. Over 2,171 days SOFR minus fed funds averaged -0.1 bp (sd 8 bp), but the 17 Sep 2019 repo squeeze pushed it to +295 bp. SOFR minus the 1M bill (both on act/360) averaged +2.5 bp, but swung -80 bp to +319 bp; the 1M bill is moved by Treasury supply (the 2023 debt-ceiling fight). Figure `stage1_sofr.png`, table `results/stage1_short_end.csv`.
