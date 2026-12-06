"""Replay Figure 3/Equation 2, arXiv:2612.06265v1.
Usage: python replay.py paper.pdf [output-directory].
Requires Poppler (pdfimages/pdftoppm) and Pillow, not satellite retrievals.
"""
from fractions import Fraction as Q
from pathlib import Path
from statistics import mean, median
import csv
import subprocess
import sys
from PIL import Image

pdf = sys.argv[1]
output = Path(sys.argv[2]) if len(sys.argv)>2 else Path('out')
output.mkdir(parents=True, exist_ok=True)
subprocess.run(['pdfimages','-f','6','-l','6','-png',pdf,str(output/'native')],check=True)
subprocess.run(['pdftoppm','-f','6','-l','6','-scale-to','1400','-png',pdf,str(output/'page')],check=True)
centers = [i+0.5 for i in range(-21,0)]


def native(threshold):
    im = Image.open(output/'native-000.png').convert('RGB')
    assert im.size == (2855,1681)
    px = im.load()
    # Tick-center calibration: x=-20 at 478.5, x=0 at 2169.5;
    # y=0 at 1441.5 and y=.08 at 55.5.
    result = []
    for x in centers:
        col = round(2169.5 + 84.55*x)
        rows = [y for c in range(col-1,col+2) for y in range(60,1439)
                if max(px[c,y]) < threshold]
        assert rows
        result.append(.08*(1441.5-median(rows))/1386)
    return result


def rendered():
    im = Image.open(output/'page-06.png').convert('RGB')
    assert im.size == (990,1400)
    px = im.load()
    result=[]
    # Independent whole-page calibration and vertical-stroke midpoint.
    for x in centers:
        c = round(631.5+(631.5-320)*x/20)
        rows = [y for y in range(133,383) if max(px[c,y])<100]
        assert rows and max(rows)-min(rows)<20
        result.append(.08*(385.5-(min(rows)+max(rows))/2)/256)
    return result


a, b = native(50), rendered()
assert max(abs(x-y) for x,y in zip(a,b))<0.0009
assert max(abs(x-y) for x,y in zip(native(32),native(72)))<.00035
assert sum(x>.03 for x in a)==sum(x>.03 for x in b)==4
with (output/'figure3.csv').open('w',newline='') as out:
    csv.writer(out).writerows([('longitude_bin_center_deg','native_black_curve','whole_page_black_curve'),
                                *zip(centers,a,b)])

C = Q(400)*Q(7,10)*Q(77,1000)
p = Q(3,100)
d = Q(1,3)
delta = Q(24,100)
back = Q(4,100)


def row(label,f):
    val=float(C*d*delta)*f
    lo=1+float(C*d*Q(235,1000)/Q(45,1000))*f
    hi=1+float(C*d*Q(245,1000)/Q(35,1000))*f
    print(f'{label}: f={f:.7f}, extra={val:.6f} W/m², factor={1+val/float(back):.6f}, rounding interval [{lo:.4f},{hi:.4f}]')


row('paper fraction',float(p))
row('21 equal bins native',mean(a))
row('21 equal bins whole page',mean(b))
row('five nearest bins native',mean(a[-5:]))
row('five nearest bins whole page',mean(b[-5:]))
print('4/21 bins above 3%; forcing equality under product at fraction',float(back/(C*d*delta)))
# Independence assumption concerning the population of control trajectories.
overlap_bounds=(max(Q(0),p+d-1),min(p,d))
for h in overlap_bounds:
    parts=[h,p-h,d-h,1-p-d+h]
    assert sum(parts)==1 and min(parts)>=0
    assert parts[0]+parts[1]==p and parts[0]+parts[2]==d
assert overlap_bounds==(0,p)
print('extra forcing overlap bounds, fixed modeled response',*(float(C*delta*h) for h in overlap_bounds))
print('required share of plume exposures in susceptible class to match background',float(back/(C*delta*p)))
