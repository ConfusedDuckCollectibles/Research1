"""Reproduce aggregate published-vector diagnostics, without digitized inputs."""
import argparse
import io
from pathlib import Path
import tarfile
from collections import Counter
import fitz
import numpy as np
import pandas as pd
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import linear_sum_assignment

p=argparse.ArgumentParser()
p.add_argument("arxiv_source",type=Path)
p.add_argument("vizier_tsv",type=Path)
args=p.parse_args()
with tarfile.open(args.arxiv_source) as a:
    raw={k:a.extractfile(f"figs/{k.upper()}_binned_residuals_final.pdf").read() for k in ('l20','d24')}
lines=[x for x in args.vizier_tsv.read_text().splitlines(True) if x.strip() and not x.startswith('#')]
cat=pd.read_csv(io.StringIO(''.join(lines[:1]+lines[3:])),sep='\t')
assert len(cat)==2421
Z=cat.z.to_numpy()
buckets={float(z):np.flatnonzero(Z==z) for z in np.unique(Z)}
print("VizieR group counts:", sorted(Counter(cat.Group).items()))

grid=np.linspace(0,8,40001)
integral=cumulative_trapezoid(1/np.sqrt(.3*(1+grid)**3+.7),grid,initial=0)
q=np.log10((1+Z)*299792.458/70*np.interp(Z,grid,integral)*3.085677581491367e24)
u=cat.logFUV.to_numpy(); x=cat.logFX.to_numpy(); l=np.log10(1+Z)
X=np.column_stack((x-u,np.ones(len(Z)),l))
fixed=u/(-2)-.5*np.log10(4*np.pi)-q
def fitted(A):
    g=1+1/(2*A[0]); b=-A[1]/A[0]; alpha=-A[2]/A[0]
    return g,b,alpha

def measurements(g):
    return (cat.e_logFX.to_numpy()**2+(g*cat.e_logFUV.to_numpy())**2)/(4*(1-g)**2)
setup={'l20':(68.188,39.1889,263.11658,208,322,36),'d24':(80.594,91.732,246.96759,206,312,34)}
output={}
for tag,(zx,sy,y0,ymin,ymax,nb) in setup.items():
    doc=fitz.open(stream=raw[tag],filetype='pdf')
    draws=doc[0].get_drawings()
    for kind in ('std','evo'):
        pts=[]
        for a in draws:
            c=a['fill']; b=a['rect']
            if c and len(a['items'])==8 and .19<a['fill_opacity']<.21 and ((c[0]>.5)==(kind=='evo')):
                pts.append((((b.x0+b.x1)/2-zx)/47.1425,(y0-(b.y0+b.y1)/2)/sy))
        zs,rs=np.array(pts).T
        assert len(zs)==(2421 if tag=='l20' else 1253)
        rounded=np.round(zs,4)
        rows=[buckets[z] for z in rounded]
        singles=np.array([i for i,a in enumerate(rows) if len(a)==1])
        idx=[rows[i][0] for i in singles]
        A=np.linalg.lstsq(X[idx],rs[singles]-fixed[idx],rcond=None)[0]
        pred=X@A+fixed
        matched=np.full(len(zs),-1,dtype=int)
        for z in np.unique(rounded):
            j=np.flatnonzero(rounded==z); c=buckets[z]
            a,b=linear_sum_assignment(np.abs(rs[j,None]-pred[c][None,:]))
            assert len(a)==len(j)
            matched[j[a]]=c[b]
        assert len(np.unique(matched))==len(zs)
        A=np.linalg.lstsq(X[matched],rs-fixed[matched],rcond=None)[0]
        g,b,alpha=fitted(A)
        rmse=np.sqrt(np.mean((X[matched]@A+fixed[matched]-rs)**2))
        assert rmse<.001
        print(f"{tag} {kind}: {len(rs)} markers, {len(singles)} unique z matches; reconstructed gamma,beta,alpha = {g:.6f},{b:.6f},{alpha:.6f}; RMS match {rmse:.6f} dex")
        output[tag,kind]=(g,rs,matched)
    bars=[]
    for a in draws:
        c=a['color']; r=a['rect']
        if a['type']=='s' and c and .62<c[0]<.64 and ymin<r.y0<ymax and .5<r.height and r.width<.001 and abs(r.height-11)>1e-4:
            bars.append(((r.x0-zx)/47.1425,(y0-(r.y0+r.y1)/2)/sy,r.height/2/sy))
    assert len(bars)==nb
    print(f"{tag} largest evolution-corrected local amplitudes (excluding z<.2):")
    for z,r,s in sorted((b for b in bars if b[0]>=.2),key=lambda b:abs(b[1]/b[2]),reverse=True)[:2]:
        print(f"  z={z:.6f}: residual={r:.6f} dex, displayed SE={s:.6f}, local={r/s:.6f}")

g,r,matched=output['l20','evo'];delta=.232
ms=np.mean(r*r)
v=measurements(g)[matched]
assert abs(ms/delta**2-1.51)<.005
print(f"L20 intrinsic-only: RMS={ms**.5:.6f}, implied SD at chi2=1.51 {np.sqrt(ms/1.51):.6f} dex")
print(f"L20 chi2/N: measurement-only replay {np.mean(r*r/v):.6f}; Eq. 38 {ms/delta**2:.6f}; conditional Eq. 38 {np.mean(r*r/(v+delta**2)):.6f}; converted conditional {np.mean(r*r/(v+delta**2/(4*(1-g)**2))):.6f}")
# Conservative envelope: smallest displayed delta, smallest gamma, largest
# gamma sd, with one last-place half unit allowed for Table 4 rounding.
low=.2315/(2*np.hypot(1-.5845,.0145))
assert low>.278
print(f"Model-independent lower bound on propagated L20 intrinsic SD: {low:.6f} dex; upper bound on intrinsic-only chi2/N: {ms/low**2:.6f}")
print("D24 illustration: gamma=.600 implies distance-scatter multiplier 1.25; amplitude factor .800 to 1.000 for a fixed linear bin estimator, not a refit.")
