#!/usr/bin/env python3
"""Weighted sinusoid and sampling-window audit of the public OGLE light curve."""
import argparse
import hashlib
from pathlib import Path
import numpy as np

p=argparse.ArgumentParser()
p.add_argument("--sim",type=int,default=499)
args=p.parse_args()
here=Path(__file__).parent
raw=(here/'table1.txt').read_bytes()
assert hashlib.md5(raw).hexdigest()=='f1fa7bd2f089a7ba16865b001f4d6c4f'
rec=np.loadtxt(raw.decode().splitlines(),dtype=[('jd',float),('band','U1'),('mag',float),('err',float)],usecols=(0,5,6,7))
e=np.genfromtxt(here/'ephemeris.csv',delimiter=',',names=True)
assert len(rec)==102 and np.max(np.abs(rec['jd']-e['jd_utc']))<1e-8
mag=rec['mag']-5*np.log10(e['r_au']*e['delta_au'])
sig=rec['err'];s=e['alpha_deg'];t=rec['jd']
I=rec['band']=='I'
assert sum(I)==91
X=np.column_stack((I,~I,s)).astype(float)
B=X/sig[:,None]
m=np.linalg.lstsq(B,mag/sig,rcond=None)[0]
print("Joint phase fit H_I,H_V,beta:",*[f"{v:.5f}" for v in m])
f1,f2=1/1.18077,1/.54066
sidereal=86400/86164.0905
span=np.ptp(t[I])
print(f"I epochs {sum(I)} span {span:.3f} d; alias separation {f2-f1:.8f} cycles/d")
print(f"Difference from sidereal alias {abs((f2-f1)-sidereal):.8f}; from solar alias {abs((f2-f1)-1):.8f}; 1/span {1/span:.8f}")
assert abs((f2-f1)-sidereal)<1/span and abs((f2-f1)-1)>1/span
tw=t[I]-t[I].mean()
ww=sig[I]**-2
window=[abs(np.exp(2j*np.pi*f*tw)@ww)/sum(ww) for f in (1,sidereal,f2-f1)]
print("Normalized weighted window (solar, sidereal, measured separation):",*[f"{v:.4f}" for v in window])
keep=I.copy()
fs=np.arange(.2,4+1e-10,1/(6*span))
rng=np.random.default_rng(651893)
def setup(sel,light):
    jd=t[sel]
    tt=jd-(e['light_min'][sel]/1440 if light else 0)
    tt-=np.mean(tt)
    ss=sig[sel]
    Q=np.linalg.qr(np.column_stack((np.ones(len(tt)),s[sel]))/ss[:,None])[0]
    y=mag[sel]/ss
    y-=Q@(Q.T@y)
    return jd,tt,ss,Q,y

def basis(F,t,w,Q):
    u=2*np.pi*F[:,None]*t
    a,b=np.sin(u)/w,np.cos(u)/w
    a-=(a@Q)@Q.T
    b-=(b@Q)@Q.T
    a/=np.sqrt(np.sum(a*a,axis=1))[:,None]
    b-=np.sum(a*b,axis=1)[:,None]*a
    b/=np.sqrt(np.sum(b*b,axis=1))[:,None]
    return a,b

def at(F,sel,light):
    jd,tt,ss,Q,y=setup(sel,light)
    a,b=basis(np.asarray(F),tt,ss,Q)
    return (a@y)**2+(b@y)**2

for light in (False,True):
    jd,tt,ss,Q,y=setup(keep,light)
    aa,bb=basis(np.array([f1,f2]),tt,ss,Q)
    local=(aa@y)**2+(bb@y)**2
    r=np.linalg.svd(np.vstack((aa[0],bb[0]))@np.vstack((aa[1],bb[1])).T,compute_uv=False)
    fixed=at([f1,f2],keep,light)
    assert np.allclose(fixed,local)
    for f,c in zip([f1,f2],local):
        raw=mag[keep]/ss
        D=np.column_stack([np.ones(len(tt)),s[keep],np.sin(2*np.pi*f*tt),np.cos(2*np.pi*f*tt)])/ss[:,None]
        res=raw-D@np.linalg.lstsq(D,raw,rcond=None)[0]
        assert abs((np.dot(y,y)-np.dot(res,res))-c)<1e-9
    print(f"Reported periods, light-time={light}: delta chi² {local[0]:.4f}, {local[1]:.4f}; subspace correlations {r[0]:.4f}, {r[1]:.4f}")
    night=np.floor(jd-4/24).astype(int)
    # Stability at the two pre-reported frequencies, not a selection-corrected test.
    report=[]
    for n in np.unique(night):
        sub=keep & (np.floor(t-4/24).astype(int)!=n)
        report.append(np.diff(at([f2,f1],sub,light))[0])
    print(f"Leave-one-night short alias stronger {sum(np.array(report)<0)} of {len(report)}; long-minus-short delta-chi² range {min(report):+.4f} to {max(report):+.4f}")
    if light:continue
    # Use same predeclared frequency grid for every noise draw and the observed curve.
    gaussian=rng.standard_normal((len(jd),args.sim))
    _,inv=np.unique(night,return_inverse=True)
    signs=rng.choice([-1,1],size=(int(max(inv))+1,args.sim))
    wild=y[:,None]*signs[inv]
    matrix=np.ascontiguousarray(np.column_stack((y,gaussian,wild)))
    top=np.full(matrix.shape[1],-np.inf)
    narrow=top.copy()
    resmat=matrix-Q@(Q.T@matrix)
    power=np.sum(resmat**2,axis=0)
    best=0.; best_narrow=0.
    for j in range(0,len(fs),1800):
        ff=fs[j:j+1800]
        a,b=basis(ff,tt,ss,Q)
        g=(a@matrix)**2+(b@matrix)**2
        i=np.argmax(g[:,0])
        if g[i,0]>top[0]:best=ff[i]
        top=np.maximum(top,g.max(axis=0))
        if np.any(ff<=2):
            low=g[ff<=2]; k=np.argmax(low[:,0])
            if low[k,0]>narrow[0]:best_narrow=ff[k]
            narrow=np.maximum(narrow,low.max(axis=0))
    print(f"I-band null chi²/dof {np.dot(y,y):.4f}/{len(jd)-Q.shape[1]}; scan 0.2 to 4 cycles/d at {len(fs)} frequencies")
    for limit,pk,arr in [(4,best,top),(2,best_narrow,narrow)]:
        print(f"Scan max {limit} cycles/d: best period {1/pk:.7f} d; maximum delta chi² {arr[0]:.4f}")
        g,wild=np.split(arr[1:],2)
        scale=np.sum(y*y)
        b=(g, g/power[1:1+args.sim]*scale, wild)
        names=("quoted Gaussian errors","Gaussian with unknown common scale","night-block residual sign flips")
        for name,sim in zip(names,b):
            larger=int(sum(sim>=arr[0]))
            print(f"{name}: {larger} of {args.sim} null maxima at least observed; p={(larger+1)/(args.sim+1):.4f}")
