from fractions import Fraction as F
from itertools import product
from math import hypot
import sys
from pathlib import Path
import hashlib

for observed, missing, rand in [(46,5,88),(45,12,89)]:
    lo = F(observed,rand)-F(46,91)
    hi = F(observed+missing,rand)-F(36,91)
    differences = [F(observed+a,rand)-F(36+b,91)
                   for a,b in product(range(missing+1), range(11))]
    assert (lo,hi)==(min(differences),max(differences))
    print(f'Observed {observed}, randomized {rand}, ITT bounds (pp): {100*lo:.5f}, {100*hi:.5f}')
assert sum([13,15,8])==36
print('Minimum differing participants in 44-person group:', 44-sum([13,15,8]))

# 3.65 L at y=646 and 2.45 L at y=1272.
px_per_l = (1272-646)/1.2
def report(initial, end):
    # y0, y1 for each of the drug and placebo marginal 95% bands
    start = [(b-a)/2/px_per_l*1000 for a,b in initial]
    stop  = [(b-a)/2/px_per_l*1000 for a,b in end]
    lower = hypot(*(abs(v-u) for u,v in zip(start,stop)))
    # ±2 px per band edge plus an intentionally widened axis calibration.
    conservative = hypot(*(max(0, ((d-c)-(b-a)-8)/2)/530*1000
                           for (a,b),(c,d) in zip(initial,end)))
    assert lower > 150 and conservative > 140
    print('arm half-widths, start then end (mL):',
          [round(x,1) for x in start], [round(x,1) for x in stop])
    print(f'Independent-arm half-width lower bound: {lower:.1f}; with edge/scale tolerance: {conservative:.1f}')
report([(1024,1119),(1044,1126)], [(979,1198),(1070,1258)])

if len(sys.argv)>1:
    from PIL import Image
    import numpy as np
    image=Path(sys.argv[1])
    assert hashlib.sha256(image.read_bytes()).hexdigest()==(
        '657e8a3ed3227912a4b7221018a57fd932f8f48937f76c7fc6e354ebbc79a0c6')
    rgb=np.array(Image.open(image))
    colors=np.array([[214,215,207],[167,173,163],[199,203,202],[253,252,248]],dtype=int)
    def extract(x0,x1):
        average=rgb[965:1280,x0:x1,:].mean(axis=1)
        classified=((average[:,None,:]-colors)**2).sum(-1).argmin(-1)
        def blocks(k,minimum):
            ar=np.where(classified==k)[0]+965
            return [(int(s[0]),int(s[-1])+1) for s in
                    np.split(ar,np.where(np.diff(ar)>1)[0]+1) if len(s)>=minimum]
        drug=blocks(0,8)[0]
        overlap=blocks(1,50)[-1] # mean curves can interrupt early pixels
        # Continuous consensus overlap at follow-up, with starter color at y~1044.
        placebo_top=drug[1]
        placebo_bottom=blocks(3,15)[-1][0]
        return [(drug[0],overlap[1]),(placebo_top,placebo_bottom)]
    for initial, end in [((1615,1620),(2739,2744)),((1621,1627),(2746,2751))]:
        report(extract(*initial),extract(*end))
