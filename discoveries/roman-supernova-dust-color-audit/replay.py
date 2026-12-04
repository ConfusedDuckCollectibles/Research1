#!/usr/bin/env python3
"""Replay published Roman/DES color curves; never modifies the source archive."""
import argparse
import hashlib
import io
import math
import tarfile
from pathlib import Path

from pypdf import PdfReader

FIGURES = {
    "Roman": ("ROMAN_all_compare_c_vs_z.pdf",
              "1a5d828925debafc5f510e773298b30bafd0b99d85877423f8ac4997ba66e623",
              19, 0.25, 2688.0, (5.5, 18.3, 8.1, 5.5)),
    "DES": ("DES_mult_compare_c_vs_z.pdf",
            "d3713d09b66bb0006c5deb857a5b2b1f7f56facc08ef1b3ddab807cf8b531e64",
            7, 0.15, 2376.0, (1.8, 2.2, 8.5)),
}
COLORS = {(31,119,180): "data", (255,127,14): "none", (44,160,44): "max",
          (214,39,40): "second", (148,103,189): "min"}

def extract(pdf, n, first_z, units):
    """Parse PDF color and straight vertical lines, not chart pixels."""
    page = PdfReader(io.BytesIO(pdf)).pages[0]
    bars = {v: {} for v in COLORS.values()}
    color, move = None, None
    for args, op in page.get_contents().operations:
        if op == b"RG":
            color = COLORS.get(tuple(round(255 * float(a)) for a in args))
        elif op == b"m":
            move = tuple(map(float, args))
        elif op == b"l" and color and move is not None:
            x, y = map(float, args)
            if abs(x - move[0]) < 1e-5 and abs(y - move[1]) > 1:
                bars[color].setdefault(round(x, 4),
                    ((y + move[1]) / (2 * units), abs(y - move[1]) / (2 * units)))
    common = sorted(bars["data"])
    if len(common) != n or any(abs((common[j] - common[0]) /
            (common[-1] - common[0]) - j / (n - 1)) > 1e-5 for j in range(n)):
        raise ValueError("Unexpected plotting coordinates")
    curves = {k: [positions[x][0] for x in common] for k, positions in bars.items()
              if all(x in positions for x in common)}
    return [first_z + 0.1*j for j in range(n)], curves, [bars["data"][x][1] for x in common]

def profile(y, model, z, sigma, slope_prior=0):
    """Profile an intercept, and optionally a linear slope with Gaussian prior."""
    w = [1 / s**2 for s in sigma]
    mean = lambda values: math.fsum(a*b for a,b in zip(values,w)) / math.fsum(w)
    r = [a - b for a,b in zip(y,model)]
    dx, dr = mean(z), mean(r)
    x, residual = [v-dx for v in z], [v-dr for v in r]
    d = math.fsum(q*v*v for q,v in zip(w,residual))
    f = math.fsum(q*v*v for q,v in zip(w,x))
    b = math.fsum(q*u*v for q,u,v in zip(w,x,residual))
    penalty = 0 if math.isinf(slope_prior) else 1/slope_prior**2 if slope_prior else math.inf
    return d-b*b/(f+penalty), b/f, d, f, b

def read_asset(source, name):
    if source.is_dir():
        return (source / name).read_bytes()
    with tarfile.open(source, "r:*") as archive:
        member = next(x for x in archive.getmembers()
                      if x.isfile() and Path(x.name).name == name)
        return archive.extractfile(member).read()

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path, help="arXiv v1 source archive or directory")
    args = parser.parse_args()
    for label, (name, sha, n, first, units, stated) in FIGURES.items():
        pdf = read_asset(args.source, name)
        if sha and hashlib.sha256(pdf).hexdigest() != sha:
            raise ValueError("Unexpected figure checksum")
        z, curves, sigma = extract(pdf,n,first,units)
        print(f"{label}: {n} bins")
        for (key, m), reference in zip(
                ((k,v) for k,v in curves.items() if k != "data"), stated, strict=True):
            a = profile(curves["data"],m,z,sigma)[0]
            if round(a,1) != reference:
                raise ValueError((label,key,a,reference))
            b = profile(curves["data"],m,z,sigma,math.inf)[0]
            s0 = profile(m,curves["none"],z,sigma)[0]
            s1, slope, d, f, b1 = profile(m,curves["none"],z,sigma,math.inf)
            print(f"{key:6} chi2 constant {a:9.5f}  chi2 linear {b:9.5f}"
                  f"  expected separation squared {s0:8.5f} / {s1:8.5f}")
            if label == "Roman" and key == "max":
                assert abs(s0-13.15235)<3e-4 and abs(s1-0.50435)<3e-4
                print(f"  matching color slope: {slope:.8f} per unit z")
                print(f"  largest centered slope prior for 3-sigma: "
                      f"{(b1*b1/(d-9)-f)**(-0.5):.8f} per unit z")
                for s in (0, .002, .003, .005, .010, math.inf):
                    s2 = profile(m,curves["none"],z,sigma,s)[0]
                    print(f"  prior width {s:6}: expected sigma {math.sqrt(s2):.5f}")

if __name__ == "__main__":
    main()
