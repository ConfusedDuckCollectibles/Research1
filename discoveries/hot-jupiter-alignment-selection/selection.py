"""Summary-likelihood sensitivity check for Espinoza-Retamal et al. 2612.06423v1."""
from pathlib import Path
import csv
import json
import numpy as np
from scipy.optimize import brentq
from scipy.special import i0e, logsumexp, roots_legendre
from scipy.integrate import trapezoid

HERE=Path(__file__).parent
TABLE=json.loads((HERE/'input.json').read_text())
ARCH={row['pl_name'].removesuffix(' b'): row for row in csv.DictReader((HERE/'tap.csv').open())}
KS=np.r_[0,np.geomspace(.1,1e4,501)]
LOGK=np.log(KS[1:])

def run(x, w, use_archive=True, divide_jacobian=True):
    s=np.sqrt(1-x*x)
    angles=np.degrees(np.arccos(x))
    rows=[]
    for name,outer,lo,hi,_,_ in TABLE:
        y=np.cos(np.radians(float(ARCH[name]['pl_orbincl']))) if use_archive else 0.
        dev=(angles-outer)/np.where(angles<outer,lo,hi)
        ll=-.5*dev**2 - (np.log(s) if divide_jacobian else 0.)
        logB=KS[:,None]*np.sqrt(1-y*y)*s
        logH=KS[:,None]*y*x
        logP=logB+np.log(i0e(logB))+np.logaddexp(logH,-logH)-np.log(2)
        rows.append((ll,logP))
    def calc(a):
        agg=np.zeros(KS.shape)
        weighted=np.log(w)+a*np.log(s)
        for ll,lp in rows:
            density=lp+weighted
            agg+=logsumexp(density+ll,axis=1)-logsumexp(density,axis=1)
        z=agg[1:]-agg[0]
        z0=z.max()
        return z0+np.log(trapezoid(np.exp(z-z0),LOGK)/(LOGK[-1]-LOGK[0]))
    return calc

if __name__=='__main__':
    for mode in ['legendre','midpoint']:
        if mode=='legendre':
            x,w=roots_legendre(700)
        else:
            n=2048
            x=(np.arange(n)+.5)*2/n-1
            w=np.full(n,2/n)
        f=run(x,w)
        result={str(a):float(f(a)) for a in [0,.31,1,2,3,4,5]}
        result['equal_evidence_a']=brentq(f,3,5,xtol=.0001)
        print(mode,json.dumps(result),flush=True)
