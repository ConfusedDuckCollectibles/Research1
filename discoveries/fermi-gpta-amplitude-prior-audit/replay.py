#!/usr/bin/env python3
"""Reweight the published Fermi DR1 photon likelihood grids; Python standard library."""
import hashlib
import io
import math
import sys
import tarfile
import urllib.request

URL = "https://zenodo.org/api/records/6374291/files/code.tar.gz/content"
SHA256 = "e48257f644300902863b929374c96f9561d1add17f23079a00f8f9971f96e25e"
EXCLUDED = {"J1311-3430", "J1555-2908", "J2215+5135", "J2339-0533"}


def load(data):
    assert hashlib.sha256(data).hexdigest() == SHA256, "Unexpected upstream archive"
    rows = {}
    grid = None
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        for item in archive.getmembers():
            if not item.isfile() or not item.name.endswith("_unbinned_results.asc"):
                continue
            lines = archive.extractfile(item).read().decode("ascii").splitlines()
            if lines[0].strip() == "Failure":
                continue
            name, white_noise, *_ = lines[0].split()
            if name in EXCLUDED or float(white_noise) >= 500:
                continue
            a = list(map(float, lines[1].split()))
            y = list(map(float, lines[3].split()))
            if grid is None:
                grid = a
            assert a == grid and len(y) == len(grid)
            assert name not in rows
            rows[name] = y
    assert len(rows) == 35 and (grid[0], grid[-1]) == (1e-20, 1e-10)
    return grid, [math.fsum(v) for v in zip(*rows.values())]


def node_limit(a, log_l, log_prior):
    # The tabular integration is done in the measure of the chosen prior.
    x = list(map(math.log10, a)) if log_prior else a
    pdf = [math.exp(y) for y in log_l]
    w = [(b-c)*(d+e)/2 for b,c,d,e in zip(x[1:],x,pdf,pdf[1:])]
    mass = .95*math.fsum(w)
    lx = list(map(math.log10, a))
    for i, t in enumerate(w):
        if t > 0 and mass <= t:
            return 10**(lx[i] + mass/t*(lx[i+1]-lx[i])+15)
        mass -= t
    raise ArithmeticError("Quantile not reached")


def segment_limit(a, log_l, log_prior):
    # Separate rule: use exponential integrals of interpolated log likelihood.
    xs = [math.log10(v)+15 for v in a]
    y = [ll + (0 if log_prior else x*math.log(10)) for ll,x in zip(log_l,xs)]
    dy = [v-u for u,v in zip(y,y[1:])]
    w = [(v-u)*math.exp(ll)*(math.expm1(d)/d if abs(d)>1e-12 else 1.)
         for u,v,ll,d in zip(xs,xs[1:],y,dy)]
    mass = .95*math.fsum(w)
    for i, t in enumerate(w):
        if t > 0 and mass <= t:
            d = dy[i]
            frac = math.log1p(mass/t*math.expm1(d))/d if abs(d)>1e-12 else mass/t
            return 10**(xs[i]+frac*(xs[i+1]-xs[i]))
        mass -= t
    raise ArithmeticError("Quantile not reached")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with open(sys.argv[1], "rb") as fp:
            payload = fp.read()
    else:
        with urllib.request.urlopen(URL, timeout=60) as fp:
            payload = fp.read()
    a, log_l = load(payload)
    print("35 pulsars. All bounds in units of 1e-15.")
    print("prior              nodes     segment integrals")
    bounds = []
    for label, log_prior in (("uniform amplitude", False), ("uniform log", True)):
        v = node_limit(a, log_l, log_prior), segment_limit(a, log_l, log_prior)
        bounds.append(v)
        print(f"{label:17} {v[0]:8.5f}   {v[1]:8.5f}")
    assert 10.3 < bounds[0][1] < bounds[0][0] < 10.6
    assert all(3.13 < v < 3.16 for v in bounds[1])
