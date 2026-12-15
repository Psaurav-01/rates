# Stage 5: Hull-White model

**Data.** Curve: the Stage 1 PCHIP zero curve on **11 Dec 2026**. Volatility: realised daily changes of zero rates (Stage 1, 17 maturities). Main calibration window: **2025-12-12 to 2026-12-11** (250 daily changes). Other windows are shown for comparison. SOFR (FRED, 2018-04-03 to 2026-12-11) for the short-rate check.

**Important limitation.** Real cap and swaption volatility quotes are not free (they come from brokers, Bloomberg or ICE). So this model is calibrated to **historical** volatility, not to option prices. The prices below are what the model says given recent realised vol. They are *not* market prices, and I have not compared them with any market price.

## The model
dr = (theta(t) - a r) dt + sigma dW

- **theta(t)** is set so the model reprices today's zero curve exactly (this is what "Hull-White" adds to Vasicek).
- **a** is mean reversion: shocks to long rates are damped by B(tau)/tau, where B(tau) = (1 - e^{-a tau})/a.
- **sigma** is the normal (bp) vol of the short rate. Rates can go negative.

This gives a clean calibration target. In HW the normal vol of a zero rate with maturity tau is **sigma x B(tau)/tau**, which *falls* with maturity. So I fit (a, sigma) to the realised vol curve.

## Calibration: the model can't fit the short end

| Fit to | a | sigma | RMSE (bp vol) | 3M vol: realised vs model |
|---|---|---|---|---|
| All 17 maturities | 0.0001 (at bound) | 70 bp | 13.3 | 34 vs 70 |
| **2Y-30Y only (used)** | **0.0185** | **83 bp** | **1.6** | 34 vs 83 |

Realised vol is **humped**: 34 bp at 3M, 82 bp at 3Y, 63 bp at 30Y. The short end is low because the Fed anchors it. One-factor HW can only produce a vol curve that falls with maturity, so it cannot match the hump. Fitted to all maturities, it collapses to a flat line (a = 0). I fit 2Y-30Y, where the model works (RMSE 1.6 bp), and accept that it **overstates short-dated vol by about 2x**. Caplets fixing in under a year will be overpriced. That's a known reason desks use two-factor models (G2++) or LMM with a humped vol.

**Calibration window matters as much as the model:**

| Window | a | sigma | 5Y ATM cap | 1Yx5Y swaption | 10Yx10Y swaption |
|---|---|---|---|---|---|
| Last 1y (used) | 0.019 | 83 bp | 201 bp | 135 bp | 413 bp |
| 2015-20 normalisation | 0.000 | 66 bp | 165 bp | 114 bp | 392 bp |
| 2022-26 hikes | 0.022 | 113 bp | 273 bp | 182 bp | 547 bp |

Same model, same curve: the 5Y cap price moves by 65% between windows. In 3 of 5 windows a hits its lower bound, because long-end vol doesn't fall with maturity there.

## Pricing (per 100 notional, in bp)
- **Caps (quarterly, at-the-money):** 1Y 17 bp, 2Y 52, 5Y 201, 10Y 495. Caplet implied normal vols go from 83 bp (3M) to 77 bp (9.75Y), decreasing as the model forces.
- **European swaptions (payer, ATM), three independent methods:**

| | Analytic (Jamshidian) | Tree | Monte Carlo | Implied normal vol |
|---|---|---|---|---|
| 1Y x 5Y | 134.7 | 134.4 | 134.4 | 80 bp |
| 2Y x 10Y | 305.9 | 306.3 | 304.7 | 76 bp |
| 5Y x 5Y | 239.3 | 239.4 | 238.3 | 78 bp |
| 10Y x 10Y | 413.4 | 413.7 | 415.2 | 71 bp |

- **Verification.** A zero-bond option (2y on a 7y bond): the trinomial tree converges to the analytic price, with error -1.0% at 6 steps/year and within 0.06% from 24 steps/year (figure `stage5_pricing.png`).
- **Bermudan swaptions** (exercisable on every coupon date) need the tree or Monte Carlo. 1Y x 5Y Bermudan: tree 204.2 bp, LSM Monte Carlo 203.6 bp (LSM is a lower bound, so the two agree). That's 52% above the 1Y European and 38% above the most valuable co-terminal European (2Y x 4Y, 147.8 bp). The premium is large because the forward curve slopes up and HW with almost no mean reversion keeps long-horizon vol high. For 5Y x 5Y and 10Y x 10Y the premium is 15-19%.

## Extra layer: Vasicek on SOFR
Fitting a Vasicek (AR(1)) model to monthly-average SOFR, 2018-2026 (105 months), gives a = 0.06 (half-life 11.6 years) and a long-run mean of **7.1%**. That's nonsense, and the lesson is why: 8 years of a policy rate with one cut-hike-cut cycle can't identify mean reversion. The overnight rate moves in Fed steps, not as a diffusion. Calibrating a short-rate model to the *short rate's* history is the wrong target; calibrate to the curve and to options (or, here, to the vol of term rates). The curve's own short rate on 11 Dec 2026 (4.24%) is 11 bp above SOFR (4.13%). The Treasury bill curve is not the SOFR curve.
