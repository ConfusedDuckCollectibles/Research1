"""Slide-photo integration of published group curves, not patient reconstruction."""
from PIL import Image
from scipy.ndimage import median_filter
import numpy as np
im=np.array(Image.open("HSDmorTbkAAkxpg.jpg").convert('RGB'),dtype=float)
assert im.shape[:2]==(1156,2048)
# Axes read from the public slide: y=511 at 100%; y=871 at 0%.
# x=305 at time zero, and x=716 at month 12. The 21-month tick is at 1025.
SCALE=(1025-305)/21
X=np.arange(305,305+int(18*SCALE)+1)
T=(X-305)/SCALE
ys=np.arange(503,851)
M=im[ys[:,None],X[None,:],:]
r,g,b=np.moveaxis(M,2,0)
# Wide guardrails only reject text/legend, not set the tracing height.
anchors=np.array([0,3,6,9,12,15,18])
prior=[np.array([100,97,86,79,64.5,56.5,51.5]),np.array([100,92,74,57,43.3,35.5,25])]
curves=[]
for c in (0,1):
 out=[]
 for threshold in (15,28,37):
    hue=((g-r>threshold)&(b-r>threshold*.7)&(b>g-44)) if c==0 else ((r-g>threshold)&(r-b>threshold))
    for band in (13,17):
        path=[]
        expected=871-np.interp(T,anchors,prior[c])*3.60
        for j in range(len(X)):
            ok=hue[:,j]&(abs(ys-expected[j])<band)
            path.append(np.median(ys[ok]) if np.any(ok) else np.nan)
        good=np.isfinite(path)
        assert good.sum()>.84*len(X),(c,threshold,band,good.sum())
        a=np.interp(T,T[good],np.array(path)[good])
        S=np.clip((871-median_filter(a,size=5))/360,0,1)
        out.append(S)
 curves.append(out)
m=np.median(curves,axis=1)
assert np.all(np.abs(np.array([np.interp(12,T,s) for s in m])-[.645,.433])<.013)
for tm in (3,6,9,12,15,18):
    t=np.r_[T[T<tm],tm]
    rec=[[np.trapezoid(np.interp(t,T,s),t) for s in k] for k in curves]
    mS=[np.interp(tm,T,s) for s in m]
    dif=[u-v for u in rec[0] for v in rec[1]]
    print(f"month {tm:2d} proportions approx {mS[0]:.3f}/{mS[1]:.3f}; areas {np.median(rec[0]):.3f}/{np.median(rec[1]):.3f}; diff {np.median(dif):.3f} [{min(dif):.3f},{max(dif):.3f}]")
