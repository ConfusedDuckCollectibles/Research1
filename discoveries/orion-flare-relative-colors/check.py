"""Replay on the public GO 8155 rev6 CSV bundle; NumPy is the only dependency."""
import hashlib
import io
import itertools
import pathlib
import sys
import zipfile

import numpy as np

p=pathlib.Path(sys.argv[1])
if hashlib.sha256(p.read_bytes()).hexdigest() != "ff41d919764c50a02f0c0fc6f6095e38b2c100d76fb5a4ad9ddd99a7d1f83fc1":
    raise ValueError("unexpected archive version")
config={55:(943.077,37.8,40.6,3.41,8.19),
        65:(943.125,117.13,65.14,3.86,8.73),
        80:(943.374,49.30,10.50,9.46,9.55)}
def calc(t,y,h,pad,deg):
    x=t/(2*(h+pad))
    on=abs(t)<=h
    off=(abs(t)>h)&(abs(t)<=h+pad)
    assert on.sum()>=20 and off.sum()>=20
    X=np.column_stack([x**j for j in range(deg+1)])
    baseline=X@np.linalg.lstsq(X[off],y[off],rcond=None)[0]
    assert np.all(baseline[on]>0)
    excess=y/baseline-1
    both=np.trapezoid(excess[on],t[on],axis=0)
    peak=(abs(t)<=5)
    return both,np.trapezoid(excess[peak],t[peak],axis=0)
with zipfile.ZipFile(p) as z:
    for i,(center,Eb,Er,EDb,EDr) in config.items():
        a=np.loadtxt(io.BytesIO(z.read(f"rev6csv/F162F250STORM{i:03}rev6.csv")),delimiter=",",skiprows=1)
        t=(a[:,0]-center)*1440
        need=abs(t)<=135
        t=t[need]
        y=a[need,1:]
        assert len(t)>100 and np.isfinite(y).all() and max(np.diff(t))<1.2
        ed,pk=zip(*(calc(t,y,h,pad,k) for h,pad,k in
              itertools.product((25,35,45,55,65),(45,55,70),(0,1,2))))
        ed=np.array(ed);pk=np.array(pk)
        valid=(ed>0).all(axis=1)
        ratio=ed[valid,1]/ed[valid,0]
        rr=ratio*(Er/EDr)/(Eb/EDb)
        peak=pk[:,1]/pk[:,0]
        label=(int(valid.sum()),int((ratio>1).sum()),int((rr>1).sum()))
        assert label=={55:(45,45,39),65:(45,45,0),80:(44,2,0)}[i]
        def rng(x):
            return np.round([min(x),np.median(x),max(x)],6).tolist()
        print(i,*label,'fractional ratio',rng(ratio),'inferred energy ratio',rng(rr),
              'central ten-minute fractional ratio',rng(peak))
