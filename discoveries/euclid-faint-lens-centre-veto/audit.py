#!/usr/bin/env python3
"""Euclid DR1 position-veto stress test and a few printed-count checks."""
from collections import Counter
import csv
from fractions import Fraction
from hashlib import md5
from io import TextIOWrapper
from pathlib import Path
import re
import sys
from zipfile import ZipFile
import numpy as np
from scipy.spatial import cKDTree

path=Path(sys.argv[1]) if len(sys.argv)>1 else Path("ECLIPSE_object_catalogue.zip")
assert md5(path.read_bytes()).hexdigest()=="56433fecbdc459046ffe9eca44bb4dcf"
with ZipFile(path) as z:
    name=next(n for n in z.namelist() if n.endswith("/ECLIPSE_object_catalogue.csv"))
    source=list(csv.DictReader(TextIOWrapper(z.open(name),encoding="utf-8")))

def centre(row):
    return float(row["RA_obj"]), float(row["DEC_obj"])

def cutout(row):
    m=re.fullmatch(r"(?:15arcsec_near_RADEC_)?Tile\d+RA(\d{13})DEC(POS|NEG)?(\d{13})",row["id_str_for_cutout"])
    assert m,row["id_str_for_cutout"]
    return int(m[1])/1e10, int(m[3])/1e10*(-1 if m[2]=="NEG" else 1)

def unit(angles):
    a,d=np.radians(angles).T
    return np.column_stack((np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)))

def arc(chord):
    return np.degrees(2*np.arcsin(np.clip(chord/2,0,1)))*3600

def haversine(a,b):
    p,q=np.radians(a).T
    r,s=np.radians(b).T
    h=np.sin((s-q)/2)**2+np.cos(q)*np.cos(s)*np.sin((r-p)/2)**2
    return np.degrees(2*np.arcsin(np.sqrt(np.clip(h,0,1))))*3600

grades=Counter(r["Expert_Grade"] for r in source)
assert grades=={"A":6073,"B":8999,"C":9010,"X":2580}
rows=[r for r in source if r["Expert_Grade"] in ("A","B")]
xy=np.array([centre(r) for r in rows])
point=np.array([cutout(r) for r in rows])
assert np.all((0<=point[:,0])&(point[:,0]<360)&(np.abs(point[:,1])<=90))
u,v=unit(xy),unit(point)
own=arc(np.linalg.norm(u-v,axis=1))
nearest,which=cKDTree(u).query(v,k=1)
near=arc(nearest)
printed=np.array([float(r["cutout_offset_arcsec"]) if r["cutout_offset_arcsec"] else np.nan for r in rows])
valid=np.isfinite(printed)
count_agree=int(np.sum(np.abs(printed[valid]-own[valid])<=.0050001))
print("Known A+B catalogue rows:",len(rows))
print("Decoded offsets agreeing with published rounded offset:",count_agree,"of",int(sum(valid)))
assert count_agree==sum(valid)
lost=np.flatnonzero(near>5)
inside=lost[own[lost]<=10]
for j in lost:
    # Check a second angular distance formula against every reference center.
    ds=haversine(point[j],xy)
    assert abs(min(ds)-near[j])<1e-7 and abs(ds[j]-own[j])<1e-7
assert len(lost)==24 and len(inside)==23
assert all(which[j]==j for j in lost)
assert len({tuple(point[j]) for j in lost})==len(lost)
print("Recorded centers that pass 5 arcsec exclusion despite their known system:",len(lost))
print("Among those, system within nominal 20.1 arcsec cutout inscribed circle:",len(inside))
print("Grades inside:",sorted(Counter(rows[j]["Expert_Grade"] for j in inside).items()))
print("Large-system flag inside:",sum(rows[j]["large_system_warning"]=="True" for j in inside))
print("Largest case inside:",f"{max(own[inside]):.6f}")
print("Offset of case outside 10 arcsec:",f"{max(own[lost]):.6f}")
if len(sys.argv)>2:
    with open(sys.argv[2],"w",newline="") as f:
        out=csv.writer(f,lineterminator="\n")
        out.writerow(("ECLIPSE_id","grade","offset_arcsec","within_10_arcsec","large_system_warning"))
        for j in sorted(lost,key=lambda i:rows[i]["Unique_Identifier"]):
            out.writerow((rows[j]["Unique_Identifier"],rows[j]["Expert_Grade"],f"{own[j]:.6f}",int(j in inside),rows[j]["large_system_warning"]))

# Stress test the printed inspection yield under all allocations of 239 removals.
n=(8976,18384,19464)
k=(1847,1549,1036)
removed=239
bounds=[(Fraction(a,b),Fraction(a+removed,b)) for a,b in zip(k,n)]
assert bounds[0][0]>bounds[1][1] and bounds[1][0]>bounds[2][1]
print("Pre-dedup shortlist yield bounds (%) by brightness interval:")
for lo,hi in bounds:print(f"  {float(lo*100):.4f} to {float(hi*100):.4f}")

# Unknown PHZ rows can be assigned either class; this addresses missingness only.
r=(513,894,980)
s=(850,5477,6073)
a,b=[(Fraction(h,total),Fraction(h+total-nvalid,total)) for h,nvalid,total in (r,s)]
assert a[0]>b[1]
print(f"Usable/missing PHZ assignment bounds, faint-search probable: {float(a[0]*100):.4f} to {float(a[1]*100):.4f}%")
print(f"Usable/missing PHZ assignment bounds, prior grade A: {float(b[0]*100):.4f} to {float(b[1]*100):.4f}%")
print(f"Minimum gap: {float((a[0]-b[1])*100):.4f} percentage points")
