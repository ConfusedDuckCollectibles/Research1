from pathlib import Path
import re
from xml.etree import ElementTree as E
import subprocess
import numpy as np
from scipy.optimize import brentq
from scipy.ndimage import maximum_filter1d
from scipy.integrate import trapezoid

# Native PDF horizontal axis limits 50 and 140 microarcseconds. Areas and
# profile ratios are invariant to the constant vertical scale of the figure.
D0,D1=50.,140.
left,right=40.383175,503.533832
base=31.27841
GRID=np.arange(50,140.00001,.01)
mods=['thin ring','uniform disk']

def extract(path):
    parts=E.fromstring(subprocess.check_output(['pdftocairo','-svg',str(path),'-']))
    P=[]
    for e in parts.iter():
        d=e.get('d','')
        if e.tag.rsplit('}',1)[-1]!='path' or 'matrix' not in e.get('transform',''):
            continue
        if len(d)<200 or not re.fullmatch(r'[ML0-9.\s-]+',d):
            continue
        v=np.asarray([float(r) for r in re.findall(r'-?\d+(?:\.\d+)?',d)]).reshape(-1,2)
        if abs(v[0,0]-left)>.015 or abs(v[-1,0]-right)>.02:
            continue
        d=D0+(D1-D0)*(v[:,0]-left)/(right-left)
        y=np.clip(v[:,1]-base,0,None)
        d[0]=D0;d[-1]=D1
        assert np.all(np.diff(d)>0)
        P.append((d,y))
    assert len(P)==12,len(P)
    return [P[:5],P[5:10]], P[10:]

def exact_max(P):
    # Inputs are piecewise linear by construction. On each common knot
    # interval log(product) is concave. Check endpoints plus a stationary root.
    grid=np.unique(np.concatenate([x for x,y in P]))
    Y=np.array([np.interp(grid,x,y) for x,y in P])
    prod=np.prod(Y,axis=0)
    best=(prod.max(),grid[prod.argmax()])
    for i in range(len(grid)-1):
        a,b=Y[:,i],Y[:,i+1]
        if (a==0).any() or (b==0).any():
            # Use adjacent floating-point points for logs at zero endpoints.
            l,r=1e-12,1-1e-12
        else:l,r=0,1
        delta=b-a
        if np.all((a==0)&(b==0)) or ((a==0)&(b==0)).any():continue
        deriv=lambda u:np.sum(delta/(a+u*delta))
        if deriv(l)>0>deriv(r):
            u=brentq(deriv,l,r,xtol=1e-14);t=grid[i]+u*(grid[i+1]-grid[i])
            best=max(best,(np.prod((1-u)*a+u*b),t))
    return best

def get_stat(P):
    best,x=exact_max(P)
    return -2*np.log(best/np.prod([y.max() for _,y in P])),x

def quantify(path):
    groups,J=extract(path)
    print(Path(path).name)
    for label, group, joint in zip(mods,groups,J):
        print(label,get_stat(group),'black peak',joint[0][joint[1].argmax()])
        print('Peaks:', *(round(x[y.argmax()],3) for x,y in group))
        print('split 2018 from other epochs',get_stat(group[:3]+group[4:]))
        if 'synth' in Path(path).name:
            continue
        for n in range(5):
            print('Drop',n,get_stat(group[:n]+group[n+1:]))
        ix=mods.index(label)
        # Tabulated best-fit values after short-baseline filtering. For
        # dispersion only, each row can be shifted by its own additive mean.
        fid=([68.9,69.5,72.9,68.8,67.8],[109.2,109.6,110.9,109.6,104.0])[ix]
        broad=([68.9,69.2,72.9,68.4,67.7],[108.7,109.6,110.9,108.4,103.9])[ix]
        cres=([68.7,68.4,72.9,66.7,65.9],[108.3,108.9,110.9,106.2,103.4])[ix]
        for scenario, shifts in zip(['fiducial','broader jet','crescent'],[fid,broad,cres]):
            ref=66 if ix==0 else 105.2
            Y=[]
            for (x,y),s in zip(group,shifts):
                x=x-s+ref
                dg=np.unique(np.r_[GRID[0],x[(x>GRID[0])&(x<GRID[-1])],GRID[-1]])
                Y.append((dg,np.interp(dg,x,y,left=0,right=0)))
            print(scenario,get_stat(Y))
        for B in [0.5,1,2,3,5]:
            ys=np.array([np.interp(GRID,x,y) for x,y in group])
            rr=int(round(B/.01))
            envelope=np.array([maximum_filter1d(y, 2*rr+1, mode='constant', cval=0.0) for y in ys])
            rr=-2*np.log(np.prod(envelope,axis=0).max()/np.prod(ys.max(axis=1)))
            print('unshared halfwidth',B,'score difference',rr)
if __name__=='__main__':
    import sys
    for f in sys.argv[1:]:quantify(f)
