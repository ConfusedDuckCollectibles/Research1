#!/usr/bin/env python3
"""Verify published-code bounds; no measured profile or archive data needed."""
import argparse, hashlib, math, re, urllib.request
from pathlib import Path
BASE='https://zenodo.org/records/19957898/files/'
SRC='global_means_interpolated_fields_trends_accels.m'
SHA='602869c1d1da4de7a6c7201526aeb809d9e3e92124e33fa27d282deb162439a5'
parser=argparse.ArgumentParser()
parser.add_argument('--source',type=Path)
args=parser.parse_args()
data=args.source.read_bytes() if args.source else urllib.request.urlopen(BASE+SRC+'?download=1',timeout=30).read()
assert hashlib.sha256(data).hexdigest()==SHA
text=data.decode('windows-1252')
def line(var):
    return next((i,l) for i,l in enumerate(text.splitlines(),1) if l.startswith(var+'='))
def trap(var):
    i,l=line(var)
    a,b,c,d=(int(x) for group in re.findall(r'\((?::,)?(\d+)(?::(\d+))?\)',l) for x in group if x)
    assert a+1==b and c+1==d
    return (i,10*a,10*d)
names=['hc_trend_natural_abyssal','hc_accel_natural_abyssal','hc_accel_nofill_abyssal','global_hc_accel_unc_4000_6000']
for n in names: print(n,trap(n))
assert [trap(n)[1:] for n in names]==[(4000,6000),(3500,6000),(4000,6000),(4000,6000)]
for n,dep in [('global_hc_accel_4000_6000','hc_accel_natural_abyssal'),('g_hc_4000_6000','global_hc_accel_4000_6000')]:
    assert dep in line(n)[1]
    print('output link',line(n)[0],n,dep)
for mode in [350,400]:
    out=sum((0.5 if i in [mode,600] else 1)*int(350<=i<400) for i in range(mode,601))
    print('synthetic shelf-only integral',mode*10,out)
    assert out == (49.5 if mode==350 else 0)
y0,y1=1988-2005,2018-2005
reported=(20.2-5.4)/(y1-y0)
w0,w1,wc=4.9,3.9,1.9
# As used by the released script: two endpoint uncertainty widths and
# the common slope term, independent of the reference-year term.
u=[math.sqrt(w*w-wc*wc)/abs(t) for w,t in [(w0,y0),(w1,y1)]]
print(f'published slope {reported:.6f} TW/year; two rounded slope half-widths {u[0]:.6f}, {u[1]:.6f}')
print(f'conditional extra-layer slope for lower end to reach zero: about {reported-sum(u)/2:.3f} TW/year')
