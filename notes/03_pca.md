# Stage 3: PCA of yield-curve moves

**Data.** Daily changes of the Stage 1 PCHIP zero curve at 17 maturities (3M to 30Y): 5,239 changes, 2006-01-04 to 2026-12-11, in bp. PCA is run on *changes*, not levels: levels trend and are close to non-stationary, so a PCA of levels mostly picks up the 20-year drift.

## What PCA does
Take the 17x17 covariance matrix of daily changes and find its eigenvectors. Each eigenvector is a curve shape (a *loading*). Its eigenvalue is how much variance moves in that shape. Every day's move is a mix of these shapes, and the first few usually explain almost all of it.

## Full sample

| | PC1 | PC2 | PC3 | Total |
|---|---|---|---|---|
| Share of variance | 81.8% | 10.1% | 4.5% | **96.4%** |

- **PC1 = level.** All maturities move the same way, about 20 bp per day for one standard deviation. It is *not* a parallel shift: the loading is 0.05 at 3M vs 0.28 at 10Y. For 9 of the 21 years the Fed held the short rate at zero, so the short end hardly moved.
- **PC2 = slope.** The short end goes one way and the long end the other, crossing zero near 8Y.
- **PC3 = curvature.** The 2-5Y belly moves against both wings.

**Honest caveat.** On the 11 raw par yields (no interpolation) three PCs explain 92.0%, not 96.4%. Part of the gap comes from interpolation: 17 points built from 11 quotes move together by construction. The rest is noise in the 1M bill. The headline number depends on what you feed in.

## Does the structure hold across regimes?

| Regime | Days | PC1 | PC1-3 | PC1 loading at 3M | PC3 shape vs full sample (\|cos\|) |
|---|---|---|---|---|---|
| 2006-08 pre-zero rates / GFC | 740 | 75.1% | 96.0% | 0.18 | 0.71 |
| 2008-15 zero rates | 1,753 | **89.5%** | 97.8% | **0.01** | **0.21** |
| 2015-20 normalisation | 1,059 | 86.1% | 96.2% | 0.05 | 0.97 |
| 2020-22 zero rates | 503 | 85.8% | 96.9% | 0.01 | 0.80 |
| 2022-26 hikes, high rates | 1,184 | 84.7% | 97.1% | 0.05 | 0.98 |

1. **"3 factors explain 96-98%" holds in every regime.** The *shapes* behind it do not hold.
2. **At zero rates the level factor loses its short end.** In 2008-15 the 3M loading of PC1 is 0.01: "level" means 5-30Y only. A hedge built on 2006-08 loadings (3M loading 0.18) would have been wrong for the next seven years.
3. **Curvature is the least stable.** PC3 in 2008-15 is almost unrelated to the full-sample PC3 (\|cos\| 0.21). PC1 never drops below 0.96.
4. **Out of sample it still works month to month.** I estimated PCA on the last 2 years and tested it on the next month, 225 times. 3 PCs explained a median 96.8% of next month's variance (in sample 97.1%). The 5th percentile was 92.8%, and the worst month was July 2020 at 87.3%, right after the COVID regime change.

## Link to Nelson-Siegel (Stage 2)
The fixed-tau NS loadings look like the PCs: flat vs PC1 \|cos\| 0.95, NS slope vs PC2 0.84, NS hump vs PC3 0.68. Daily changes in the NS betas correlate 0.87, 0.58 and 0.60 with the PC scores. So NS imposes level/slope/curvature shapes in advance, while PCA finds the shapes from the data. They agree on level, roughly on slope, and less on curvature.

**Why it matters for Stage 4.** If three factors drive 96% of moves, three hedge instruments should neutralise most of the risk of any bond portfolio. A one-instrument duration hedge only covers "level", and only if level really is parallel, which it is not.
