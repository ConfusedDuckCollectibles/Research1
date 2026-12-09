"""Reproduce the measured turn classification for saved integrations."""
import numpy as np
from pathlib import Path
from scipy.ndimage import uniform_filter1d
from scipy.signal import find_peaks
from scipy.stats import binomtest
def read(name,limit):
    r=np.load(name)
    t=r["time"];keep=np.abs(t)<=limit
    theta=np.rad2deg(np.unwrap(r["rows"][keep,:,0],axis=0))
    return t[keep],theta,r["rows"][keep,:,:]
def phase_rate(t,x):
    # At least a 30-degree net rise and fall measured on adjacent 50-yr blocks
    # is a stronger diagnostic than a range below one turn alone.
    sign=np.sign(t[-1])
    ii=np.argmin(abs(t-sign*np.arange(0,abs(t[-1])+1,50)[:,None]),axis=1)
    d=np.diff(x[ii],axis=0)
    return (np.max(d,axis=0)>30)&(np.min(d,axis=0)<-30)
def show(stem,thresholds):
    print(stem)
    for cut in thresholds:
        parsed=[read(stem+f'-{d}.npz',cut) for d in (-1,1)]
        if min(abs(p[0][-1]) for p in parsed)<cut: continue
        res=[]
        for t,x,_ in parsed:
            a=np.ptp(x,axis=0)
            small=a<360
            k=int(sum(small[1:]));n=len(small)-1
            turn=small & phase_rate(t,x)
            c=binomtest(k,n).proportion_ci()
            res.append((k,n,round(float(a[0]),2),int(sum(turn[1:])),round(c.low*100,2),round(c.high*100,2)))
        b=np.vstack([parsed[0][1][::-1], parsed[1][1][1:]])
        small=np.ptp(b,axis=0)<360
        print(f'  {cut:4} years | past (k,n,nominal range,also turns, CI %) {res[0]} | future {res[1]} | joint {sum(small[1:])}')
def lo4():
    for stem in ('lo4-m4','lo4-w2'):
        for d in (-1,1):
            t,x,r=read(stem+f'-{d}.npz',1000.)
            z=uniform_filter1d(x[:,0],size=round(10/abs(t[1]-t[0])))
            q=find_peaks(z,distance=round(150/abs(t[1]-t[0])))[0]
            l=find_peaks(-z,distance=round(150/abs(t[1]-t[0])))[0]
            print(stem,d,'period max/min',np.round(abs(np.diff(t[q])),2).tolist(),
                  np.round(abs(np.diff(t[l])),2).tolist(),'min Mercury/Earth radial gaps',r[:,:,3:].min(axis=(0,1)).tolist(),
                  'angle near-Epoch',round(x[0,0],5))
if __name__=='__main__':
    for stem in ('ym5-m4','ym5-m2','ym5-trace','ym5-ias','lo4-m4','lo4-w2','2026EO-m4'):
        if all(Path(stem+f'-{d}.npz').exists() for d in (-1,1)):
            show(stem,(250,500,800,1000,1200))
    lo4()
