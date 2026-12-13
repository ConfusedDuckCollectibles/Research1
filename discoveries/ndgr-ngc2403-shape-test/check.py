#!/usr/bin/env python3
"""Replay exact necessary conditions using nominal SPARC rotation-curve data.
Usage: python check.py MassModels_Lelli2016c.mrt Rotmod_LTG.zip
"""
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
from zipfile import ZipFile
import sys

def read_inputs(mass, archive):
    table = defaultdict(dict)
    for line in Path(mass).read_text().splitlines()[25:]:
        name, _, *cols = line.split()
        r, *row = map(Q, cols[:6])
        assert r not in table[name]
        table[name][r] = tuple(row)
    other = {}
    with ZipFile(archive) as z:
        for file in z.namelist():
            rows = {}
            for line in z.read(file).decode().splitlines():
                if not line.strip() or line.lstrip().startswith("#"):
                    continue
                r, *row = map(Q, line.split()[:6])
                assert r not in rows
                rows[r] = tuple(row)
            other[Path(file).name.removesuffix("_rotmod.dat")] = rows
    assert table == other and len(table) == 175
    assert sum(map(len, table.values())) == 3391
    return table

def gas_upper(d):
    return max(Q(4,5)*d, Q(6,5)*d)

def vel_lower(d):
    return min(Q(9,10)**2*d, Q(11,10)**2*d)

def signed_square(v):
    return v*abs(v)

def interior(rows, keys, widths):
    r1,r2,r3 = keys
    w = (r3-r2)/(r3-r1)
    a,b,c = [rows[k] for k in keys]
    contrast = lambda x,y,z: y - w*x - (1-w)*z
    raw = contrast((a[0]+widths*a[1])**2,
                   max(Q(0),b[0]-widths*b[1])**2,
                   (c[0]+widths*c[1])**2)
    g,d,b = (contrast(*(signed_square(x[i]) for x in (a,b,c)))
             for i in (2,3,4))
    assert d <= 0 and b <= 0  # stellar terms cannot help for any nonnegative coefficients
    return vel_lower(raw)-gas_upper(g)

def exterior(rows, radii, widths):
    a,b = radii
    x,y = rows[a],rows[b]
    raw = b*max(Q(0),y[0]-widths*y[1])**2-a*(x[0]+widths*x[1])**2
    g,d,h = (b*signed_square(y[i])-a*signed_square(x[i]) for i in (2,3,4))
    assert d<=0 and h<=0
    return vel_lower(raw), vel_lower(raw)-gas_upper(g)

def main():
    inputs = read_inputs(*sys.argv[1:])
    tests = [
        ("NGC2403", ("2.37","6.46","10.93"), 10, Q(19315640361,42800000)),
        ("NGC3198", ("5.78","12.05","36.12"), 3, Q(3700242418497,3034000000)),
        ("DDO154", ("0.99","2.96","5.92"), 5, Q(62512377,6162500)),
    ]
    for name,rs,widths,expected in tests:
        gap = interior(inputs[name], tuple(map(Q,rs)), widths)
        assert gap == expected and gap>0
        print(name, "inner convexity gap", f"{float(gap):.6f}", gap)
    ext = exterior(inputs["NGC2403"], tuple(map(Q,("11.43","15.90"))), 10)
    assert ext == (Q(20593467783,1000000), Q(55442467683,5000000))
    assert all(x>0 for x in ext)
    print("NGC2403 exterior total/extra gaps:", *(f"{float(x):.6f}" for x in ext))

if __name__ == "__main__":
    main()
