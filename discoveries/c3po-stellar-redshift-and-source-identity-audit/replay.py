#!/usr/bin/env python3
"""Replay the 57-pair C3PO mass/radius check. Python standard library; curl for HTTP."""
import argparse
import csv
import decimal
import gzip
import hashlib
import io
import json
import math
import statistics
import subprocess
from pathlib import Path

CSV = ("https://raw.githubusercontent.com/seratsaad/wb3d-mond/"
       "677a87b522ea9ff2319b1ee195c74625bcc3dd90/data/c3po_wide_binaries.csv")
SHA = "a8e11e16ef33f01b90bd95bc6f323c03d57334d092d809811be3b10b8d46c64c"
API = "https://flathub.flatironinstitute.org/api/gaiadr3/data"
PREFIX = "astrophysical_parameters_"
FIELDS = ("mass_flame", "radius_flame", "gravredshift_flame",
          "mass_flame_lower", "mass_flame_upper",
          "radius_flame_lower", "radius_flame_upper")
G, SOLAR_MASS, SOLAR_RADIUS, LIGHT = 6.67430e-11, 1.98847e30, 695700000., 299792458.
GR = G * SOLAR_MASS / (SOLAR_RADIUS * LIGHT)
PARSEC = 3.085677581491367e16
PAIR59 = ("4235732073427592704", "4235731867269159680")
BULK = {
    "AstrophysicalParameters_481512-481686.csv.gz": PAIR59,
    "AstrophysicalParameters_005264-006601.csv.gz": ("55780840513067392", "55780840513308160"),
    "AstrophysicalParameters_425372-427563.csv.gz": ("3749791055416743552", "3749791158495959552"),
}

def fetch(url, payload=None):
    args = ["curl", "--fail", "--silent", "--show-error", "--location", "--max-time", "45"]
    if payload is not None:
        args += ["--header", "Content-Type: application/json",
                 "--data-binary", json.dumps(payload)]
    return subprocess.check_output(args + [url])

def unit(ra, dec):
    a, d = math.radians(ra), math.radians(dec)
    return math.cos(a) * math.cos(d), math.sin(a) * math.cos(d), math.sin(d)

def sky_cut(row):
    a = unit(float(row["ra_a"]), float(row["dec_a"]))
    b = unit(float(row["ra_b"]), float(row["dec_b"]))
    chord = math.dist(a, b)
    theta = 2. * math.asin(chord / 2.)
    theta2 = math.acos(max(-1., min(1., sum(x*y for x, y in zip(a, b)))))
    if abs(theta - theta2) > 1e-8:
        raise ValueError("angular methods disagree")
    distance = 2000. / (float(row["parallax_a"]) + float(row["parallax_b"]))
    dmu = math.hypot(*(float(row[key+"_a"]) - float(row[key+"_b"])
                       for key in ("pmra", "pmdec")))
    velocity = 4.74047 * dmu * distance
    circular = math.sqrt(G * SOLAR_MASS * float(row["mass_total_flame"]) /
                         (theta * distance * PARSEC))
    return velocity / circular

def load_flame(ids):
    result = json.loads(fetch(API, dict(source_id=sorted(map(int, ids)), count=len(ids),
                                        fields=["source_id"]+[PREFIX+x for x in FIELDS],
                                        object=True)), parse_float=decimal.Decimal)
    indexed = {str(row["source_id"]): row for row in result}
    if set(indexed) != ids or len(result) != len(ids):
        raise ValueError("unexpected source coverage from Gaia mirror")
    return indexed

def crosscheck_bulk(directory, flame):
    checked = 0
    for name, ids in BULK.items():
        remaining = set(ids)
        with gzip.open(directory / name, mode="rt") as stream:
            rows = csv.DictReader(line for line in stream if not line.startswith("#"))
            for row in rows:
                source = row["source_id"]
                if source in remaining:
                    for field in FIELDS:
                        if decimal.Decimal(row[field]) != flame[source][PREFIX+field]:
                            raise ValueError(f"different value in bulk table: {source} {field}")
                    remaining.remove(source)
                    checked += len(FIELDS)
                if not remaining:
                    break
        if remaining:
            raise ValueError(f"missing bulk rows: {remaining}")
    return checked

def evaluate(rows, indexed):
    out = []
    for row in rows:
        first, second = (indexed[row["gaia_"+k]] for k in "ab")
        mA, rA, mB, rB = (r[PREFIX+k] for r in (first, second)
                          for k in ("mass_flame", "radius_flame"))
        for label, mass in (("a",mA),("b",mB)):
            if abs(float(mass)-float(row["mass_flame_"+label])) > 1e-6:
                raise ValueError("Gaia join/mass mismatch")
        exact_ratio = mB/rB - mA/rA
        delta = GR * float(exact_ratio)
        other = (G * SOLAR_MASS * float(mB)/(LIGHT * SOLAR_RADIUS * float(rB)) -
                 G * SOLAR_MASS * float(mA)/(LIGHT * SOLAR_RADIUS * float(rA)))
        if not math.isclose(delta, other, abs_tol=1e-10):
            raise ValueError("SI and solar-unit computations differ")
        def bounds(r):
            return tuple(float(r[PREFIX+"mass_flame_"+m]/r[PREFIX+"radius_flame_"+s])*GR
                         for m,s in (("lower","upper"),("upper","lower")))
        a0,a1 = bounds(first)
        b0,b1 = bounds(second)
        out.append(dict(a=row["gaia_a"], b=row["gaia_b"], instrument=row["instrument"],
                        delta=delta, sigma=float(row["rv_sigma"])*1000.,
                        lo=b0-a1, hi=b1-a0,
                        gaia_grav=1000.*float(second[PREFIX+"gravredshift_flame"]-
                                               first[PREFIX+"gravredshift_flame"])))
    return out

def cross_identifications(rows):
    """Check an identical sky-coordinate triple against public Gaia by exact ID."""
    keys = ("ra", "dec", "parallax", "pmra", "pmdec")
    fields = ["source_id", *keys, "radial_velocity"]
    ids = ("6409419145097654016", "6463958151650359040", "6463958151650358784")
    records = json.loads(fetch(API, dict(source_id=list(map(int, ids)), fields=fields,
                                         count=3, object=True)))
    lookup = {str(x["source_id"]): x for x in records}
    if set(lookup) != set(ids):
        raise ValueError("Astrometric source coverage mismatch")
    a, b = ids[1:]
    group = []
    for row in rows:
        matches = []
        for side in "ab":
            vals = [float(row[k+"_"+side]) for k in keys]
            fits = [i for i, g in lookup.items()
                    if max(abs(q - float(g[k])) for q, k in zip(vals, keys)) < 1e-5]
            matches.append(fits[0] if len(fits) == 1 else None)
        if set(matches) == {a, b}:
            group.append(dict(catalog_labels=[row["gaia_a"], row["gaia_b"]],
                              astrometric_match=matches, rv_km_s=float(row["rv_diff"]),
                              formal_error_km_s=float(row["rv_sigma"])))
    if len(group) != 3:
        raise ValueError("Repeated astrometric configuration not reproduced")
    one = next(x for x in group if x["catalog_labels"] == [a,b])
    rev = next(x for x in group if x["catalog_labels"] == [b,a])
    return dict(rows=group,
                same_astrometry_row_disagreement_ms=1000.*abs(one["rv_km_s"]-rev["rv_km_s"]),
                same_id_orientation_disagreement_ms=1000.*abs(one["rv_km_s"]+rev["rv_km_s"]),
                gaia_b_minus_a_km_s=lookup[b]["radial_velocity"]-lookup[a]["radial_velocity"])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bulk-dir", type=Path, help="optionally check six IDs in three Gaia CSV shards")
    args = parser.parse_args()
    raw = fetch(CSV)
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("source file SHA mismatch")
    rows = [r for r in csv.DictReader(io.StringIO(raw.decode()))
            if r["mass_flame_a"] and r["mass_flame_b"] and sky_cut(r) < 2.5]
    if len(rows) != 57:
        raise ValueError("57-row sample not reproduced")
    ids = {r["gaia_"+k] for r in rows for k in "ab"}
    if len(ids) != 111:
        raise ValueError("unexpected source overlap")
    flame = load_flame(ids)
    out = evaluate(rows, flame)
    abs_delta = [abs(r["delta"]) for r in out]
    answer = dict(pairs=len(out), source_ids=len(ids), median_abs_ms=statistics.median(abs_delta),
                  above_1_ms=sum(x>1 for x in abs_delta),
                  above_15_ms=sum(x>15 for x in abs_delta),
                  above_40_ms=sum(x>40 for x in abs_delta),
                  above_formal_rv_error=sum(abs(r["delta"])>r["sigma"] for r in out),
                  max_abs_ms=max(abs_delta),
                  above_formal_even_at_rectangle_edges=sum(r["lo"]>r["sigma"] or
                                                           r["hi"]<-r["sigma"] for r in out),
                  max_pair=max(out,key=lambda r:abs(r["delta"])),
                  example_59=next(r for r in out if (r["a"],r["b"])==PAIR59))
    if (answer["above_1_ms"],answer["above_15_ms"],answer["above_formal_rv_error"]) != (57,38,39):
        raise ValueError("unexpected reproduction result")
    answer["astrometry_crossmatch"] = cross_identifications(rows)
    if args.bulk_dir:
        answer["bulk_value_crosschecks"] = crosscheck_bulk(args.bulk_dir, flame)
    print(json.dumps(answer, indent=2))

if __name__ == "__main__":
    main()
