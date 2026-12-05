#!/usr/bin/env python3
"""Replay the 442-observation subset in Mandt et al. (2024), Tables S7-S9."""
import argparse
import csv
from decimal import Decimal as D, getcontext
import hashlib
import io
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

getcontext().prec = 45
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11559612.1/sciadv.adp2191_data_s1.zip"
ZIP_SHA = "698e5301f73b8dd5258e45548ed49c26ea52cb9900dabb4683c680a1376a126c"
CSV_SHA = "f471f15598dbcac0e449543e34ded9b1ab2e2a78d27b1760579a830af7a6fcae"
FIELD = "Mass 18 measurement time"
# Published point, propagated mean error, granularity for each.
SPECS = (
    ("D/H", D("0.000259"), D("9.73e-7"), D("0.000001"), D("1e-9")),
    ("16O/17O", D("2214"), D("8"), D("1"), D("1")),
    ("16O/18O", D("392"), D("2"), D("1"), D("1")),
)

def sha256(b):
    return hashlib.sha256(b).hexdigest()

def minimum_sd(xs, es, mu, grid):
    """Min uncertainty under fixed row variances, even allowing signed weights."""
    s0 = sum(1/e**2 for e in es)
    center = sum(x/e**2 for x, e in zip(xs, es)) / s0
    c = sum((x-center)**2/e**2 for x, e in zip(xs, es))
    lo, hi = mu-grid/2, mu+grid/2
    closest = min(max(center, lo), hi)
    return (1/s0 + (closest-center)**2/c).sqrt()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("zip", nargs="?", type=Path, help="local copy of the archived ZIP")
    args = p.parse_args()
    z = args.zip.read_bytes() if args.zip else urlopen(URL, timeout=30).read()
    assert sha256(z) == ZIP_SHA, "source ZIP checksum changed"
    with ZipFile(io.BytesIO(z)) as f:
        b = f.read("adp2191_data_s1.csv")
    assert sha256(b) == CSV_SHA, "source CSV checksum changed"
    rows = list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
    post = [
        r for r in rows if r[FIELD] >= "2015-08-13" and D(r["distance"]) > 120
    ]
    assert len(rows) == 4236 and len(post) == 442
    print(f"Source rows {len(rows)}; matched subset {len(post)}")
    print(post[0][FIELD], "through", post[-1][FIELD])
    for k, value, table_error, value_grid, err_grid in SPECS:
        xs, es = [D(r[k]) for r in post], [D(r[k+" error"]) for r in post]
        n = len(xs)
        avg = sum(xs)/n
        scatter = (sum((x-avg)**2 for x in xs)/(n-1)).sqrt()
        error = sum(e**2 for e in es).sqrt()/n
        bound = minimum_sd(xs, es, value, value_grid)
        assert lohi(error, table_error, err_grid)
        assert not lohi(avg, value, value_grid)
        assert bound > table_error + err_grid/2
        print(f"{k:9s} mean={avg:.9g} SD={scatter:.9g} propagated_SE={error:.9g}"
              f" printed_mean={value} printed_SE={table_error}"
              f" min_SE_at_printed_mean_rounding={bound:.9g}")

def lohi(x, v, step):
    return (v-step/2) <= x < (v+step/2)

if __name__ == "__main__":
    main()
