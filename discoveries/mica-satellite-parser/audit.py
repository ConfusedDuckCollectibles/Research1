#!/usr/bin/env python3
"""Independent replay for MICA Zenodo record 22699291, GOSAT totals only."""
import argparse
import calendar
from collections import defaultdict
import csv
from hashlib import md5
from pathlib import Path
import re
from statistics import mean

import netCDF4
from scipy.stats import kendalltau, theilslopes

CHECKS = {
    "06_analysis.py": "a52fe824aa640d0160bd5ee268944389",
    "03_emis_exp2_NTFVAR.csv": "1609efc6241430348b900fefcb4396e7",
    "03_emis_exp2_CTECH4.csv": "7dfef796eb6425ef5f713d8815f48ac9",
    "03_emis_exp2_LMDZ_total.nc": "5dfe412f4a4dbad48a22a8c51ffa0470",
}
FOUR = ("China", "India", "Indonesia", "Japan")
YEARS = tuple(range(2010, 2022))
MONTHS = {n: i for i, n in enumerate(calendar.month_abbr) if i}
ALL = {(y, m) for y in YEARS for m in range(1, 13)}

def months(row, fmt):
    if fmt == "ISO":
        y, m = map(int, row.split("-"))
    else:
        m, y = row.split("-")
        y, m = 2000 + int(y), MONTHS[m]
    return y, m

def aggregate(rows):
    grouped = defaultdict(dict)
    for country, when, value in rows:
        country = country.strip()
        assert when in ALL and when not in grouped[country]
        grouped[country][when] = float(value)
    assert all(set(d) == ALL for d in grouped.values())
    return {k: [sum(d[y, m] for m in range(1, 13)) / 1000 for y in YEARS]
            for k, d in grouped.items()}

def load_csv(path, country, flux, fmt):
    with path.open(newline="") as f:
        return aggregate((r[country], months(r["time"], fmt), r[flux])
                         for r in csv.DictReader(f))

def load_nc(path):
    with netCDF4.Dataset(path) as ds:
        time = ds.variables["time"]
        dates = netCDF4.num2date(time[:], time.units,
                                getattr(time, "calendar", "standard"))
        return aggregate((str(c), (t.year, t.month), ds["post"][i, j])
                         for i, c in enumerate(ds["country"][:])
                         for j, t in enumerate(dates))

def repair(src, dest):
    dest.mkdir(parents=True, exist_ok=True)
    # Generate a local staged copy for the unmodified companion script.
    with src.open(newline="") as inp, (dest / src.name.removeprefix("03_")).open("x", newline="") as out:
        r, w = csv.DictReader(inp), None
        fields = ["post_agricultrue" if c == "post_agriculture" else c for c in r.fieldnames]
        w = csv.DictWriter(out, fieldnames=fields)
        w.writeheader()
        for row in r:
            m, y = row["time"].split("-")
            assert m in MONTHS and int(y)+2000 in YEARS
            row["time"] = f"{y}-{m}"
            row["post_agricultrue"] = row.pop("post_agriculture")
            w.writerow(row)

def run(path, staged):
    for name, sig in CHECKS.items():
        assert md5((path / name).read_bytes()).hexdigest() == sig, name
    n = path / "03_emis_exp2_NTFVAR.csv"
    with n.open(newline="") as f:
        records = list(csv.DictReader(f))
    assert len(records) == 3456
    assert all(re.fullmatch(r"[A-Z][a-z]{2}-\d\d", r["time"]) for r in records)
    released = (path / "06_analysis.py").read_text()
    reader = released.split("def read_ntfvar(", 1)[1].split("def read_ntfvar2(", 1)[0]
    assert 'format="%d-%y-%b"' in reader
    assert '"post": "post_agricultrue"' in released.split("NTFVAR_COLUMNS = {", 1)[1].split("NTFVAR2_COLUMNS", 1)[0]
    assert "post_agriculture" in records[0] and "post_agricultrue" not in records[0]
    # No date has the ordering the released reader expects after its day prefix.
    accepted = sum(bool(re.fullmatch(r"\d\d-[A-Z][a-z]{2}", row["time"])) for row in records)
    assert accepted == 0

    cte = load_csv(path / "03_emis_exp2_CTECH4.csv", "Country", "total_flux_post", "ISO")
    lmdz = load_nc(path / "03_emis_exp2_LMDZ_total.nc")
    ntf = load_csv(n, "country", "post_total", "mon-year")
    ntf_ag = load_csv(n, "country", "post_agriculture", "mon-year")
    assert len(ntf) == len(ntf_ag) == 24
    print(f"NTFVAR GOSAT: {len(records)} monthly rows; {accepted} pass released date layout.")
    print(f"Recovered {len(ntf)} countries or territories × {len(YEARS)} years per variable.")
    for country in FOUR:
        print(country)
        for tag, models in [("omit NTFVAR", (cte, lmdz)), ("restore NTFVAR", (cte, lmdz, ntf))]:
            fitted = [mean(z[country][i] for z in models) for i in range(len(YEARS))]
            xm, ym = mean(YEARS), mean(fitted)
            ols = sum((x-xm)*(y-ym) for x, y in zip(YEARS, fitted)) / sum((x-xm)**2 for x in YEARS)
            sen = theilslopes(fitted, YEARS).slope
            p = kendalltau(YEARS, fitted, method="exact").pvalue
            print(f"  {tag:15s} {len(models)} members: 2021 {fitted[-1]:.4f} Tg; "
                  f"OLS {ols:.4f}, Sen {sen:.4f} Tg/year/year; Kendall p={p:.5f}")
    if staged:
        repair(n, staged)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("--stage-normalized", type=Path)
    args = parser.parse_args()
    run(args.data, args.stage_normalized)
