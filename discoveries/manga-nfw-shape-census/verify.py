"""Witnesses for cusp compatibility, with analytic certificates for failures."""
from collections import Counter
from hashlib import sha256
from math import log10, log1p
from pathlib import Path
from urllib.request import urlopen
import re
import sys

URL=("https://static-content.springer.com/esm/art%3A10.1038%2Fs41550-026-03017-y/"
     "MediaObjects/41550_2026_3017_MOESM3_ESM.txt")
SHA="39c41a12c98ca344fe741c5ec99157659ab89f7397efb45232de38fc5f5b0440"
raw=Path(sys.argv[1]).read_bytes() if len(sys.argv)==2 else urlopen(URL,timeout=20).read()
assert sha256(raw).hexdigest()==SHA
rows=[l.split() for l in raw.decode().splitlines() if l.strip() and not l.startswith('#')]
names=rows.pop(0)
data=[dict(zip(names,r,strict=True)) for r in rows]
assert len(data)==len({r['name'] for r in data})==136

def interval(s):
    m,l,h=map(float,re.fullmatch(r'([\d.]+)\[([\d.]+),([\d.]+)\]',s).groups())
    assert l<=m<=h
    return l,h

def curve(r,s):
    x=r/s
    return log10(log1p(x)-x/(1+x))

# For the positive cases it is enough to exhibit a finite witness, not to
# optimize the scale radius. For negatives see the analytic slope/ratio checks.
R=(2,5,10,20)
grid=[]
for i in range(35001):
    s=.002*(10000/.002)**(i/35000)
    f=tuple(curve(r,s) for r in R)
    grid.append((s,f,3-(f[3]-f[1])/log10(4)))
mass_bad=[]; shape_bad=[]; shape_pass=0; capped=Counter()
for d in data:
    label=d['name']
    g=interval(d['gamma_dm_5_20'])
    b=[interval(d[f'logMDM_{r}kpc']) for r in R]
    reff=float(d['Re_kpc'])
    ext=interval(d['logMDM_Re'])
    lo5,hi5=b[1];lo20,hi20=b[-1]
    impossible=lo20-b[0][1]>2
    if impossible: mass_bad.append(label)
    mass_ok=shape_ok=False
    for s,f,gm in grid:
        lo=max(l-x for (l,h),x in zip(b,f,strict=True))
        hi=min(h-x for (l,h),x in zip(b,f,strict=True))
        if lo>hi:continue
        mass_ok=True
        if not g[0]<=gm<=g[1]:
            if mass_ok and g[1]<1: break
            continue
        y=curve(reff,s)
        z,w=max(lo,ext[0]-y),min(hi,ext[1]-y)
        if z>w:continue
        # Choose one normalization and directly verify all five masses.
        amp=(z+w)/2
        assert all(l-1e-10<=amp+x<=h+1e-10 for (l,h),x in zip(b,f,strict=True))
        assert ext[0]-1e-10<=amp+y<=ext[1]+1e-10
        shape_ok=True
        capped['scale <= 100 kpc']+=s<=100
        break
    assert mass_ok != impossible
    if shape_ok:
        assert g[1]>=1
        shape_pass+=1
    else:
        # For NFW all positive finite scales have M20/M5 < 16 and gamma > 1.
        # The rejections below hold even after allowing table rounding.
        assert g[1]+.005<1
        mhilo=10**float(d['logMHI'])
        need=max(10**lo20*(1-4**(g[1]-1)),10**lo20-16*10**hi5)
        need_wide=max(10**(lo20-.005)*(1-4**(g[1]+.005-1)),
                      10**(lo20-.005)-16*10**(hi5+.005))
        enough_wide=need_wide<=1.4*mhilo*10**.005
        shape_bad.append((label,g[1],need/1e9,need/mhilo,enough_wide))

assert len(mass_bad)==1 and shape_pass==128 and len(shape_bad)==8
assert {z[0] for z in shape_bad if not z[-1]}=={'8244-12703','8453-12705'}
print(f'Mass intervals alone: {len(data)-len(mass_bad)}/{len(data)} compatible; excluded {mass_bad[0]}')
print(f'Four masses, effective-radius mass and 5–20 kpc slope: {shape_pass}/{len(data)} compatible')
print(f'Witness found with scale <=100 kpc: {capped["scale <= 100 kpc"]}/{len(data)} (illustrative cutoff)')
print('Excluded galaxy | upper slope | min gas-only subtraction, 1e9 solar masses | min / measured HI')
for n,g,m,r,_ in shape_bad:
    print(f'{n:11s} | {g:.2f} | {m:.3f} | {r:.3f}')
print('Even 1.4 × all measured HI is insufficient after allowing printed rounding: 8244-12703, 8453-12705')
