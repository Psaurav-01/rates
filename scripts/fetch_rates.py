"""Download ~20 years of daily US Treasury yields for the Rates project.

Run on a machine that can reach FRED and federalreserve.gov:
    pip install pandas
    python scripts/fetch_rates.py

Sources
  1. FRED (St. Louis Fed), H.15 constant-maturity Treasury yields, DGS* series.
     These are par yields (bond-equivalent, % p.a.) read off the Treasury's
     own fitted par curve at fixed maturities: 1M 3M 6M 1Y 2Y 3Y 5Y 7Y 10Y 20Y 30Y.
     Also DFF (effective fed funds, from 2006) and SOFR (secured overnight
     financing rate, published only from 2 Apr 2018) as short-rate series.
  2. Federal Reserve, Gurkaynak-Sack-Wright (2006) fitted Svensson curve
     (feds200628.csv). Used only as a benchmark for our own fits in Stage 2.

Output, in data/raw/:
    treasury_par_<stamp>.csv  date + one column per FRED series (blank = no quote)
    gsw_<stamp>.csv           the Fed file exactly as downloaded (notes header kept)
    snapshot_<stamp>.json     sources, URLs, exact date ranges, row counts

No cleaning here: blanks (holidays, '.') stay blank so every filter is
visible in the analysis code.
"""

from __future__ import annotations

import io
import json
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

START = "2006-01-01"
FRED_SERIES = ["DGS1MO", "DGS3MO", "DGS6MO", "DGS1", "DGS2", "DGS3", "DGS5",
               "DGS7", "DGS10", "DGS20", "DGS30", "DFF", "SOFR"]
FRED_URL = "https://fred.stlouisfed.org/graph/fredgraph.csv?id={sid}&cosd={start}"
GSW_URL = "https://www.federalreserve.gov/data/yield-curve-tables/feds200628.csv"
HEADERS = {"User-Agent": "Mozilla/5.0 (rates-project data fetch)"}


def _get(url: str) -> str:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode("utf-8")


def fetch_fred() -> pd.DataFrame:
    cols = {}
    for sid in FRED_SERIES:
        text = _get(FRED_URL.format(sid=sid, start=START))
        s = pd.read_csv(io.StringIO(text), na_values=["."])
        s = s.set_index(s.columns[0])[sid]  # first column is the date
        s.index = pd.to_datetime(s.index)
        cols[sid] = s
        print(f"{sid}: {s.first_valid_index().date()} to {s.last_valid_index().date()}, "
              f"{s.notna().sum()} values")
    df = pd.DataFrame(cols)
    df.index.name = "date"
    return df[df.index >= START]


def main() -> None:
    out_dir = Path(__file__).resolve().parents[1] / "data" / "raw"
    out_dir.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    par = fetch_fred()
    par.to_csv(out_dir / f"treasury_par_{stamp}.csv")

    gsw_text = _get(GSW_URL)
    (out_dir / f"gsw_{stamp}.csv").write_text(gsw_text)
    lines = gsw_text.splitlines()
    hdr = next(i for i, l in enumerate(lines) if l.startswith("Date"))
    gsw = pd.read_csv(io.StringIO("\n".join(lines[hdr:])), na_values=["NA"])
    gsw_dates = pd.to_datetime(gsw["Date"])

    meta = {
        "taken_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "treasury_par": {
            "source": "FRED, Board of Governors H.15 constant-maturity Treasury yields (par, % p.a.)",
            "url_template": FRED_URL,
            "series": FRED_SERIES,
            "first_date": str(par.index.min().date()),
            "last_date": str(par.index.max().date()),
            "rows": int(len(par)),
            "missing_values_per_column": {c: int(par[c].isna().sum()) for c in par.columns},
        },
        "gsw": {
            "source": "Federal Reserve, Gurkaynak, Sack and Wright (2006) Svensson yield curve, feds200628.csv",
            "url": GSW_URL,
            "first_date": str(gsw_dates.min().date()),
            "last_date": str(gsw_dates.max().date()),
            "rows": int(len(gsw)),
        },
    }
    (out_dir / f"snapshot_{stamp}.json").write_text(json.dumps(meta, indent=2))
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
