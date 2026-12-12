"""Replay arXiv:2612.17311v1 Fig. 2, 7, 8 vector-derived diagnostics.

Usage: extract the arXiv source archive into a directory, then python check.py DIR.
Optional --poppler runs an independent PDF-to-SVG extraction of Fig. 2.
"""
import argparse
from collections import defaultdict
from pathlib import Path
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET

import fitz
import numpy as np

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("source", type=Path)
ap.add_argument("--poppler", action="store_true")
args = ap.parse_args()
dates = ("2016-05-04", "2016-12-03", "2016-12-29", "2017-01-09",
         "2017-01-10", "2017-12-10", "2018-07-19", "2019-09-24", "2020-07-20")
m2 = args.source / "figures/stellarSpectra_perEpoch.pdf"
f = fitz.open(m2)[0]
D = defaultdict(list)
for d in f.get_drawings():
    color, items = d["color"], d["items"]
    if color and .95 < color[0] < .98 and len(items) == 1:
        kind, a, b = items[0]
        if kind == "l" and a.x == b.x:
            D[color].append((a.x, (a.y+b.y)/2))
A = [np.array(l).reshape(-1, 117, 2) for _,l in sorted(D.items(), reverse=True)]
assert [len(a) for a in A] == [57,76,63,65,40,42,39,38,38]
if args.poppler:
    with tempfile.TemporaryDirectory() as td:
        out = Path(td)/"figure.svg"
        subprocess.run(["pdftocairo", "-svg", str(m2), str(out)], check=True)
        E = defaultdict(list)
        for elem in ET.parse(out).getroot().iter("{http://www.w3.org/2000/svg}path"):
            stroke = elem.get("stroke", "")
            m = re.fullmatch(r"rgb\(([\d.]+)%, ([\d.]+)%, ([\d.]+)%\)", stroke)
            if not m or not 95<float(m[1])<98:continue
            l = elem.get("d","").split()
            if len(l)==6 and l[0]=="M" and l[3]=="L" and l[1]==l[4]:
                E[tuple(map(float,m.groups()))].append((float(l[1]), f.rect.height-.5*(float(l[2])+float(l[5]))))
    for a,(_,l) in zip(A,sorted(E.items(),reverse=True),strict=True):
        p=np.array(l).reshape(a.shape)
        assert np.max(abs(p-a)) < .004 # Cairo path coordinate quantization, PDF points
    print("Independent Poppler Fig. 2 vector extraction matched all 53,586 samples.")
# x=1.1 and x=1.7 tick spacing; y=0 and interval between ticks in the PDF.
wave = (A[0][0,:,0]-66.843521)/560.88455+1.1
X = [(265.287048 - a[:,:,1])/24.58084 + i for i,a in enumerate(A)]
assert all(np.max(abs(a[:,:,0]-A[0][0,:,0]))<.001 for a in A)
Q = []
p7 = fitz.open(args.source/"FPaB-to-Fcont_ratio_example.pdf")[0]
dots = {}
for d in p7.get_drawings():
    c,r,it=d["color"],d["rect"],d["items"]
    if c and abs(c[2]-.70588)<.001 and r.x0>75 and len(it)==1 and it[0][0]=="l" and it[0][1].x==it[0][2].x and r.y0>75:
        Q.append((r.x0,(r.y0+r.y1)/2))
    if d["fill"] and len(it) in (8,10) and 130<r.x0<440 and 75<r.y0<125:
        a=d["fill"]
        if len(it)==8 and a==(0,0,1):dots["blue"]=(r.y0+r.y1)/2
        if len(it)==8 and a==(1,0,0):dots["red"]=(r.y0+r.y1)/2
        if len(it)==10 and abs(a[0]-.502)<.002:dots["star"]=np.mean([j[1].y for j in it])
q=np.array(Q)
w7=1.3+(q[:,0]-358.354797)/2790.7666
convert=lambda y:10+(14.035919-y)/85.21377
s7=convert(q[:,1])
assert np.max(np.min(abs(wave[:,None]-w7[None,:]),axis=0))<.00003
j=np.argmin(abs(wave[:,None]-w7[None,:]),axis=0)
offset=np.median(s7-X[0].mean(axis=0)[j])
assert abs(offset-.3)<.0006 and np.std(s7-X[0].mean(axis=0)[j])<.0004
X=[a+.3 for a in X] # common vertical offset inferred from first-epoch cross-display match
windows=((1.220,1.240),(1.272,1.292),(1.300,1.325))
def band(w,x,b,mode):
    lo,hi=b
    ii=(w>=lo)&(w<=hi)
    if mode=="pixel": return x[:,ii].mean(axis=1)
    if mode=="interior":
        t=w[ii];return np.trapezoid(x[:,ii],t,axis=1)/(t[-1]-t[0])
    t=np.r_[lo,w[ii],hi]
    return np.array([np.trapezoid(np.interp(t,w,row),t)/(hi-lo) for row in x])
def ratio(w,x,selector):
    bl,pa,re=[band(w,x,b,m) for b,m in zip(windows,selector)]
    return pa/(bl+(re-bl)*(.052/.0825))
for kind,k in (("blue",0),("star",1),("red",2)):
    pixel=float(band(w7,s7[None,:],windows[k],"pixel")[0])
    linear=float(band(w7,s7[None,:],windows[k],"linear")[0])
    print(kind,"marker",convert(dots[kind]),"pixel mean",pixel,"band integral",linear)
    if kind!="star":
        assert abs(convert(dots[kind])-pixel)<1e-5 and abs(convert(dots[kind])-linear)>.018
p8=fitz.open(args.source/"PaB_and_normalized_flux_long_term_v3.pdf")[0]
points=[(d["color"],(d["rect"].x0+d["rect"].x1)/2,(d["rect"].y0+d["rect"].y1)/2,len(d["items"])) for d in p8.get_drawings()]
ys=[]
for z,k in ((.1215686,8),(.8392157,3)):
    q=sorted((x,y) for c,x,y,m in points if c and abs(c[0]-z)<1e-5 and m==k and 100<x<510 and not 215<x<224)
    assert len(q)==9
    ys.append(np.array(q))
assert np.max(abs(ys[0][:,0]-ys[1][:,0]))<.01
published=1.005+(302.2266540527-ys[0][:,1])*.005/85.3666667
brightness=-ys[1][:,1] # correlation invariant to scale and origin
def corr(a,b):
    return np.corrcoef(a,b)[0,1]
assert abs(corr(published,brightness)-.70416457)<1e-6
hybrid=("pixel","interior","pixel")
M=np.stack([a.mean(axis=0) for a in X])
z=ratio(wave,M,hybrid)
linear=ratio(wave,M,("linear",)*3)
for i,(date,a,p,l) in enumerate(zip(dates,z,published,linear)):
    rr=ratio(wave,X[i],hybrid)
    print(f"{date}  Fig8 {p:.8f}  replay {a:.8f}  delta {(a-p)*1e6:+8.1f} ppm  full integral {l:.8f}  single exposure {rr.min():.8f}–{rr.max():.8f}")
    if i==8:assert rr.min()-p>.00046
flag=set(np.where(abs(z-published)>.0014)[0])
assert flag=={6,8} and np.max(abs(np.delete(z-published,[6,8])))<9e-5
print("Correlation: Fig.8, Fig.7-matched, all-full-integral",*[round(corr(r,brightness),6) for r in (published,z,linear)])
# Stress test the common visual offset by allowing different additive offsets
# so that all Fig. 2 epoch means match Fig. 8 relative broad-band flux within
# the overlapping plotted band. This is not the authors' calibration.
brightness_physical=1.0+(127.2250061035+brightness)*.005/64.0249938965
for lo,hi in ((wave[0],wave[-1]),(1.15,1.60)):
    avg=band(wave,M,(lo,hi),"linear")
    alt=(avg[0]*brightness_physical/brightness_physical[0])-avg
    alt_replay=ratio(wave,M+alt[:,None],hybrid)
    alt_min=ratio(wave,X[-1]+alt[-1],hybrid).min()
    print("Offset stress test",round(lo,5),round(hi,5),"max offset",round(np.max(abs(alt)),5),
          "two discrepancies ppm",np.round((alt_replay-published)[[6,8]]*1e6,1),
          "2020 gap to lowest exposure ppm",round((alt_min-published[-1])*1e6,1))
    assert min((alt_replay-published)[[6,8]])>.0014 and alt_min-published[-1]>.00046
