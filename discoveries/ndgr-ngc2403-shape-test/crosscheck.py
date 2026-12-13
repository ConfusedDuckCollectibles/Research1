#!/usr/bin/env python3
"""Check the NGC2403 incompatibility with integer inequalities; input is official SPARC ZIP."""
from decimal import Decimal
from itertools import product
from zipfile import ZipFile
import sys

with ZipFile(sys.argv[1]) as archive:
    fname, = [p for p in archive.namelist() if p.endswith('/NGC2403_rotmod.dat') or p=='NGC2403_rotmod.dat']
    rows = {}
    for line in archive.read(fname).decode().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        z = [Decimal(x)*100 for x in line.split()[:6]]
        assert all(v==int(v) for v in z)
        r,*record = map(int,z)
        rows[r] = record

weights = (-447,856,-409)    # middle-minus-chord, with radius in 0.01 kpc
inner = [rows[r] for r in (237,646,1093)]
outer = [rows[r] for r in (1143,1590)]
def form(w,y):
    return sum(a*b for a,b in zip(w,y))
def square(v):
    return v*abs(v)
def sv(rows, w, c):
    return form(w,[square(y[c]) for y in rows])
assert sv(inner,weights,3)<0 and sv(inner,weights,4)==0
assert sv(outer,(-1143,1590),3)<0 and sv(outer,(-1143,1590),4)==0
wbox = lambda data, sides: [(v+10*e*s)**2 for (v,e,*_),s in zip(data,sides)]
vinner = form(weights,wbox(inner,(1,-1,1)))
vouter = form((-1143,1590),wbox(outer,(1,-1)))
ginner = sv(inner,weights,2)
gouter = sv(outer,(-1143,1590),2)
for V,G in product((81,121),(80,120)):
    assert V*vinner-G*ginner>450*856*10**6
    assert V*vouter-G*gouter>11000*10**8
    assert V*vouter>20000*10**8
print("NGC2403 integer corner check passed for both interior and exterior.")
