# Stage 2: Nelson-Siegel and Svensson

**Data.** Same Treasury par yields as Stage 1 (FRED H.15, 5,240 days, 2006-01-03 to 2026-12-11). Benchmark: the Fed's Gürkaynak-Sack-Wright (GSW) Svensson curve, `feds200628.csv`, 5,235 common days to 2026-12-04. Nothing is dropped or reweighted: every tenor counts equally on every day.

## The models
Nelson-Siegel writes the whole zero curve with 3 factors and one decay time tau:

z(t) = b0 + b1 L(t/tau) + b2 C(t/tau),  L(x) = (1 - e^-x)/x,  C(x) = L(x) - e^-x

- **b0 = level**: the rate as t goes to infinity.
- **b1 = slope**: L falls from 1 at t = 0 to 0, so b0 + b1 is the instant short rate and -b1 is "long minus short".
- **b2 = curvature**: C is 0 at both ends with a hump in the middle (peak near t = 1.8 tau).

**Svensson** adds a second hump b3 C(t/tau2), so 6 parameters. The GSW curve is a Svensson curve.

I fit to **par yields** (the quotes we have), using the same bond pricing as Stage 1. I ran three versions every day:
1. **NS, fixed tau = 1.37y** (Diebold-Li 2006). With tau fixed, only the three betas move.
2. **NS, free tau** (4 parameters).
3. **Svensson** (6 parameters, tau2 kept at least 0.5y above tau1, warm-started from the previous day plus 3 fixed starts, best kept).

## Results

| Model | Median daily RMSE | 90th pct | Leave-one-out mean abs error (3Y / 7Y / 20Y) |
|---|---|---|---|
| NS, fixed tau | 10.1 bp | 20.4 bp | 5.4 / 13.7 / 16.4 bp |
| NS, free tau | 4.4 bp | 8.9 bp | 4.6 / 4.7 / 12.0 bp |
| Svensson | **2.8 bp** | **4.6 bp** | 3.6 / 4.1 / 13.9 bp |
| PCHIP bootstrap (Stage 1) | 0 (exact) | 0 | **2.6 / 3.8 / 12.0 bp** |

1. **More parameters fit better in sample, not always out of sample.** Svensson halves the NS error in sample. But when 20Y is hidden it is worse than free-tau NS (13.9 vs 12.0 bp). Its extra hump bends to fit the remaining points and guesses the hidden one badly. That's overfitting, on a small scale.
2. **No smooth model beats the exact bootstrap at predicting a missing tenor.** Parametric curves are for smoothing, comparing and explaining. They don't reprice better.
3. **Where they miss.** NS free tau misses the 20Y by 7.6 bp on average (the 20Y anomaly from Stage 1) and the short end (1M, 6M, 1Y around 5 bp). Svensson keeps every tenor near 2-3 bp. Worst days are crisis days: NS 29.8 bp on 24 Sep 2008, Svensson 20.9 bp on 21 Dec 2007.
4. **Fit vs meaning: the trade-off.** With tau fixed, the factors are clean: correlation of b0 with the 30Y yield is 0.97, -b1 with 10Y-3M is 0.995, b2 with the butterfly 2x2Y-3M-10Y is 0.98. With tau free, the same correlations drop to 0.66, 0.78 and 0.43. Tau wanders (5%-95%: 0.3y to 9.6y, at a bound on 232 days), and the betas trade off against it. Svensson is worse: |b2| or |b3| above 20% on 1,352 days (26%), because two humps can cancel each other. Use fixed-tau NS to *explain* the curve (and in Stage 3 to compare with PCA), and Svensson to *fit* it.

## Against the Fed's curve (zero rates, ours minus GSW)

| | 2Y | 5Y | 10Y | 20Y | 30Y |
|---|---|---|---|---|---|
| Svensson (ours), mean abs | 2.5 | 2.5 | 6.3 | 6.9 | 10.6 bp |
| Svensson (ours), mean | -0.7 | -1.7 | **-5.4** | -5.9 | -0.2 bp |

We agree with the Fed to about 2.5 bp out to 5Y. At 10Y our curve is on average 5 bp *lower*. That's expected, not an error. CMT yields come from **on-the-run** bonds (the newest, most liquid issue), which trade rich (lower yield). GSW deliberately leaves on-the-runs out and fits off-the-run bonds. The gap is a measure of the **on-the-run premium**. Figure `stage2_fits.png` shows our Svensson and GSW par curves almost on top of each other on 4 Dec 2026.
