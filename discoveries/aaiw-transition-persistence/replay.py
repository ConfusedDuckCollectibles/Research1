"""Reproduce the sensitivity check from public figures, not raw field data.

Python 3, NumPy, SciPy, and Pillow. Run from a writable working directory.
Downloads the paper's three figure rasters and authors' two archived notebooks
into inputs/ on first use. Redistributes none of those files.
"""
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
import base64
import io
import json
import numpy as np
from PIL import Image
from scipy.stats import theilslopes, t

CACHE=Path("inputs")
CACHE.mkdir(exist_ok=True)
DOI="10.1038/s41558-026-02758-y"
PIN="2fa965bfd737553926bb71619e5b8e6913dfc098"
REPO=f"https://raw.githubusercontent.com/caskaus/AAIW_sea_ice_work/{PIN}/"
FIGBASE=("https://media.springernature.com/full/springer-static/image/"
         "art%3A10.1038%2Fs41558-026-02758-y/MediaObjects/41558_2026_2758_Fig")
SOURCES={
  "pub2.png":(FIGBASE+"2_HTML.png","797ad7a9b34df7b92447989ca639072981bacd6475ec48bad2effcbb7d2385dd"),
  "pub3.png":(FIGBASE+"3_HTML.png","f58cc93213923b32e833c215cc4c55e053509eb99a7f333ffd7d5a8ef08aac25"),
  "pub5.png":(FIGBASE+"5_HTML.png","48c3b72343afc9c36b1683b335c03a5c0151534ff252c6435b788430fa53345a"),
  "WW_AAIW_core_salt.ipynb":(REPO+"WW_AAIW_core_salt.ipynb","d72e8f50874c239f599fbff7bfce973d946255c17480b78dc97f0a8cd7730a81"),
  "AAIW_depth_dens_maps.ipynb":(REPO+"AAIW_depth_dens_maps.ipynb","310d2c9fd38a5a692c7c6754bb3e3d5b3324055bf577fc3e9d033164545f6a0d"),
}

def read(k):
    path=CACHE/k
    url, expected=SOURCES[k]
    b=path.read_bytes() if path.exists() else urlopen(url,timeout=75).read()
    assert sha256(b).hexdigest()==expected,f"unexpected source revision: {k}"
    if not path.exists():
        path.write_bytes(b)
    return b

def img(b):
    return np.asarray(Image.open(io.BytesIO(b)).convert("RGB"))

def notebook(k,i,j):
    cell=json.loads(read(k))["cells"][i]
    return img(base64.b64decode("".join(cell["outputs"][j]["data"]["image/png"])))

# Each row holds year tick x coordinates (2004, 2024), one labeled
# y coordinate and calibration difference (dy, dv), plus a trace crop.
# Published-figure coordinates were measured on an 850-pixel-wide rendering.
NOTE={
  "AAIW salinity":("WW_AAIW_core_salt.ipynb",7,0,268,2284,129,.010,205,.010,70,454),
  "Winter Water salinity":("WW_AAIW_core_salt.ipynb",3,1,251,2283,101,.060,321,.120,86,455),
  "AAIW depth":("AAIW_depth_dens_maps.ipynb",3,0,216,2282,62,40.,254,40.,79,462),
  "AAIW density":("AAIW_depth_dens_maps.ipynb",6,0,251,2283,114,.040,281,.060,82,445),
}
PUB={
  "AAIW salinity":(3,95.5,775.5,999.6,0,59.6,.010,930,1038),
  "Winter Water salinity":(3,95.5,775.5,429.8,0,48,.060,380,485),
  "AAIW depth":(5,89.7,775.5,1013.7,0,75.1,40.,973,1043),
  "AAIW density":(5,89.7,775.5,450.6,0,56.5,.04,405,482),
}
DATES=np.arange(240)/12+2004
WINDOWS=((2004,2016),(2016,2024),(2018,2024))

def digitize(a,layout,offset=.5,cutoff=70,use_mean=False):
    x0,x1,y0,v0,dy,dv,ymin,ymax=layout
    xs=x0+(np.arange(240)+offset)*(x1-x0)/240
    # Exclude the colored regression stroke. Require a nearly black pixel.
    # Use a second position estimator in the sensitivity pass.
    q=a.mean(2) if use_mean else a.max(2)
    est=np.mean if use_mean else np.median
    vals=[]
    for x in xs:
        cols=q[int(ymin):int(ymax),int(x)-1:int(x)+2]
        yy=np.where(cols<cutoff)[0]
        vals.append(v0-(est(yy)+int(ymin)-y0)*dv/dy if len(yy) else np.nan)
    y=np.array(vals)
    ix=np.flatnonzero(np.isfinite(y))
    assert len(ix)>=235
    return np.interp(np.arange(240),ix,y[ix])

def stats(x,y,lag):
    """OLS, Sen, and 95% Bartlett/Newey-West interval from digitized series."""
    X=np.column_stack([np.ones(len(x)),x-x.mean()])
    H=np.linalg.inv(X.T@X)
    b=H@X.T@y
    r=y-X@b
    w=X*r[:,None]
    meat=w.T@w
    for k in range(1,lag+1):
        term=w[k:].T@w[:-k]
        meat+=(1-k/(lag+1))*(term+term.T)
    se=np.sqrt((H@meat@H)[1,1]*len(x)/(len(x)-2))
    delta=t.ppf(.975,len(x)-2)*se
    return 10*theilslopes(y,x).slope,10*b[1],10*(b[1]-delta),10*(b[1]+delta)

def scaled(row, s):
    x0,x1,y0,v0,dy,dv,ymin,ymax=row
    return x0*s,x1*s,y0*s,v0,dy*s,dv,ymin*s,ymax*s

def output(k, y):
    print(k)
    for a,b in WINDOWS:
        m=(DATES>=a)&(DATES<b)
        print(f"  {a}–{b-1}: Sen, OLS, HAC12 lo and hi: "+", ".join(f"{v:.6g}" for v in stats(DATES[m],y[m],12)))

print("All slopes per decade. Monthly runs use HAC12 for OLS, conditional on digitization.")
for label,(file,i,j,*nlayout) in NOTE.items():
    aa=notebook(file,i,j)
    fig,*playout=PUB[label]
    pp=img(read(f"pub{fig}.png"))
    pl=scaled(playout,pp.shape[1]/850)
    n=digitize(aa,nlayout)
    p=digitize(pp,pl)
    output(label+" (author notebook)",n)
    output(label+" (publisher figure)",p)
    vols=[]
    for a,l in ((aa,nlayout),(pp,pl)):
        for off in (.3,.5,.7):
            for ch in (False,True):
                z=digitize(a,l,off,70+12*ch,ch)
                vols.append([stats(DATES[m],z[m],12)
                             for x,y in WINDOWS for m in [(DATES>=x)&(DATES<y)]])
    v=np.asarray(vols)
    print("  OLS digitization ranges:",[(round(float(min(v[:,i,1])),6),round(float(max(v[:,i,1])),6)) for i in range(len(WINDOWS))])

a=img(read("pub2.png"))
s=a.shape[1]/850
mask=(a[:,:,0]>155)&(a[:,:,1]<100)&(a[:,:,2]<95)
x=np.arange(1994,2025)
ys=[]
for w in (3,4,5):
    yy=[]
    for year in x:
        c=round((114.1+(year-1995)*24.10)*s)
        zz=np.where(mask[round(527*s):round(625*s),c-w:c+w+1])[0]
        assert len(zz)>0
        yy.append(100-(np.median(zz)+round(527*s)-592.5*s)*20/(23.2*s))
    ys.append(np.array(yy))
print("Red annual meltwater-transport model ensemble (mSv/decade; no HAC for these illustrative small windows)")
for l,r in ((1994,2015),(2016,2024),(2018,2024),(2016,2023),(2018,2023)):
    m=(x>=l)&(x<=r)
    vv=[stats(x[m],y[m],0) for y in ys]
    print(f"  {l}–{r}: Sen {vv[1][0]:+.2f}, OLS {vv[1][1]:+.2f}, OLS across extraction widths {min(z[1] for z in vv):+.2f} to {max(z[1] for z in vv):+.2f}")

print("Meltwater magnitude averages (mSv): 1994–2016 %.2f; 2018–2024 %.2f" % (ys[1][x<=2016].mean(),ys[1][x>=2018].mean()))
