"""Load the raw FRED Treasury par-yield snapshot and the Fed GSW curve."""
from __future__ import annotations

import io
from pathlib import Path

import pandas as pd

RAW = Path(__file__).resolve().parents[2] / "data" / "raw"

# FRED series id -> maturity in years
TENORS = {"DGS1MO": 1 / 12, "DGS3MO": 0.25, "DGS6MO": 0.5, "DGS1": 1.0, "DGS2": 2.0,
          "DGS3": 3.0, "DGS5": 5.0, "DGS7": 7.0, "DGS10": 10.0, "DGS20": 20.0, "DGS30": 30.0}
LABELS = {"DGS1MO": "1M", "DGS3MO": "3M", "DGS6MO": "6M", "DGS1": "1Y", "DGS2": "2Y",
          "DGS3": "3Y", "DGS5": "5Y", "DGS7": "7Y", "DGS10": "10Y", "DGS20": "20Y", "DGS30": "30Y"}


def _latest(pattern: str) -> Path:
    files = sorted(RAW.glob(pattern))
    if not files:
        raise FileNotFoundError(f"no {pattern} in {RAW}")
    return files[-1]


def load_raw() -> pd.DataFrame:
    """The FRED file as saved: calendar days, % p.a., blanks kept."""
    return pd.read_csv(_latest("treasury_par_*.csv"), index_col=0, parse_dates=True)


def load_par(raw: pd.DataFrame | None = None) -> tuple[pd.DataFrame, pd.Series]:
    """Treasury par yields in decimals, one row per trading day, columns = FRED ids.

    Only rows where *every* tenor is blank are removed (weekends, holidays: FRED
    lines the series up on DFF's 7-day calendar). Rows with some tenors missing
    would be kept and reported, but there are none in this snapshot.
    Returns (par, dff) where dff is the effective fed funds rate on the same days.
    """
    raw = load_raw() if raw is None else raw
    cols = list(TENORS)
    keep = raw[cols].notna().any(axis=1)
    par = raw.loc[keep, cols] / 100.0
    partial = par.isna().any(axis=1).sum()
    if partial:
        print(f"warning: {partial} trading days have some tenors missing")
    return par, raw.loc[keep, "DFF"] / 100.0


def load_gsw() -> pd.DataFrame:
    """Fed GSW Svensson curve (feds200628.csv): parameters and fitted yields."""
    text = _latest("gsw_*.csv").read_text()
    lines = text.splitlines()
    hdr = next(i for i, l in enumerate(lines) if l.startswith("Date"))
    df = pd.read_csv(io.StringIO("\n".join(lines[hdr:])), na_values=["NA"])
    df["Date"] = pd.to_datetime(df["Date"])
    return df.set_index("Date").sort_index()


def load_short_rates() -> pd.DataFrame:
    """Overnight rates in decimals on their own publication days.

    DFF (effective fed funds) is published for every calendar day, so only
    business days with a Treasury quote are kept; SOFR starts 3 Apr 2018.
    """
    raw = load_raw()
    trading = raw[list(TENORS)].notna().any(axis=1)
    return raw.loc[trading, ["DFF", "SOFR"]] / 100.0
