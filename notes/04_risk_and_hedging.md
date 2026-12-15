# Stage 4: DV01, duration, convexity and hedging

**Data.** The Stage 1 PCHIP curve, rebuilt every day from FRED CMT par yields. Instruments are *constant-maturity par bonds* (2Y, 5Y, 10Y, 30Y) priced off each day's curve. They are not specific CUSIPs, so there's no bond-level noise (on-the-run vs off-the-run, repo specials). Hedging backtest: **4,734 days, 2008-01-09 to 2026-12-11** (the first 2 years are used to estimate the first PCA). Daily P&L = the same cash flows repriced on the next day's curve. Carry and roll-down are deliberately left out, so the P&L is pure rate risk.

## Risk measures (11 Dec 2026, per 100 face)

| | Coupon | Mod. duration | DV01 | Convexity |
|---|---|---|---|---|
| 2Y | 4.74% | 1.93 | 0.019 | 3.8 |
| 10Y | 4.88% | 8.02 | 0.080 | 74 |
| 30Y | 5.26% | 15.20 | 0.152 | 340 |

- **DV01** is the price gain for a 1 bp fall in rates. For $1m of the 30Y it is $1,520 per bp. I compute it by bumping the zero curve both ways and fully repricing (effective DV01), not with a yield formula.
- **Duration** is DV01 divided by price (per unit of rate). **Convexity** is the curvature of price vs rate.
- **Convexity matters for big moves.** For the 30Y, duration alone misprices a 100 bp move by 1.6-1.9 (per 100). Adding convexity cuts that to 0.13-0.15. At 300 bp: 12-20 vs 3-5. Duration alone always understates the price (the error is negative on both sides). Being long convexity means gaining more when rates fall than you lose when they rise.

## Same DV01, different risk: bullet vs barbell
A 10Y bullet and a barbell (54% 2Y + 46% 30Y) cost the same and have the same DV01 (0.080).

| | Convexity | +100 bp | -100 bp | Steepener (2Y -50, 30Y +50) |
|---|---|---|---|---|
| Bullet 10Y | 74 | -7.66 | +8.40 | **+1.97** |
| Barbell 2Y+30Y | **158** | -7.29 | +8.89 | **-0.93** |

The barbell wins in parallel moves (more convexity) and loses when the curve steepens. DV01 says these are the same position; the **key-rate DV01** chart says they're not: the bullet's risk sits entirely on the 10Y input, while the barbell's is split 0.010 on 2Y and 0.069 on 30Y (figure `stage4_convexity_keyrate.png`). Key-rate DV01 = bump one par input by 1 bp, re-bootstrap, reprice. PCHIP is local, so a par bond loads only on its own tenor.

## Hedging backtest: long 30Y, hedged with shorter bonds
Hedge ratios are reset every day from that day's curve. PCA loadings come from the previous 2 years and are re-estimated monthly (no look-ahead).

| Strategy (instruments) | Variance removed | Daily sd | Worst day | Gross hedge notional |
|---|---|---|---|---|
| Unhedged | 0% | 1.06 | -7.39 | 0 |
| DV01 hedge (10Y) | 85.0% | 0.41 | -4.49 | 2.1x |
| PC1 hedge (10Y) | **85.8%** | 0.40 | **-3.30** | 2.0x |
| PC1+PC2 hedge (2Y+10Y) | 82.5% | 0.45 | -3.89 | 10.8x |
| PC1-3 hedge (2Y+5Y+10Y) | 66.5% | 0.62 | -6.23 | 22.5x |

**The result I expected was wrong.** Three factors explain 96% of curve moves (Stage 3), so a 3-factor hedge "should" win. It came last. Two reasons, separated by a look-ahead diagnostic that uses full-sample loadings (`results/stage4_lookahead_diagnostic.csv`):
1. **Estimation risk.** With perfect (future) loadings the PC1-3 hedge removes 79.9% instead of 66.5%, and PC1+PC2 removes 87.5% instead of 82.5%. Loadings estimated on the past drift, especially PC3 (Stage 3).
2. **Leverage on the leftovers.** Even with perfect loadings, PC1-3 needs about 17x gross notional in offsetting 2Y/5Y/10Y positions to hedge one 30Y. The 4% of variance outside 3 PCs is multiplied by that leverage. Hedging 30Y curvature with instruments that all mature by 10Y is an extrapolation.

**By regime** (figure `stage4_hedge_backtest.png`), the PC1-3 hedge removed only 48.5% in 2008-15, when PC3 changed shape. In 2022-26, with big slope and curvature moves, it removed 88.5% and PC1+PC2 removed 89.4%, both beating DV01 (81.6%). Multi-factor hedges pay off when the curve really twists and the loadings are stable, and cost you when they are not.

**Practical lesson:** use the simplest hedge that captures the main risk (PC1-weighted, which also cut the worst day from -4.49 to -3.30; the DV01 hedge's worst day was 18 Mar 2009, the Fed's QE announcement, when 10Y yields fell far more than 30Y). Add factors only with instruments that span the exposure (here a 20Y or 30Y hedge), and always check gross notional. Even the best hedge drifted +26 to +34 per 100 over 19 years: the 10s30s slope it leaves open.
