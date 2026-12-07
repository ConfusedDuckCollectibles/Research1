"""Cross-check two priors on their common support using released samples."""
from pathlib import Path
import math
import argparse
import numpy as np
p=argparse.ArgumentParser()
p.add_argument('--package',type=Path,default=Path(__file__).resolve().parent/'cip')
args=p.parse_args()
z={}
for tag in ('cippos','prod'):
    p=args.package/'data'/'chains'/f'chain_mp_lumw1c_{tag}_q140_fog.npz'
    with np.load(p) as D:
        f=D['derived'] if tag=='prod' else D['samples']
        q=np.sum(f[:,2:4]**2,axis=1)
        b=f[:,4]
        v=q*b
        w=D['weights']
        w=w/w.sum()
        if tag=='prod':
            assert np.allclose(v[w>0], D['samples'][w>0,4])
            assert np.allclose(f[:,:4],D['samples'][:,:4])
        z[tag]=q,b,v,w,float(D['logz'])
        print(tag,'max b/v',*(f'{x[w>0].max():.10f}' for x in (b,v)))
q,b,v,w,lnB=z['cippos']
Q,B,V,W,lnV=z['prod']
b_cap,v_cap=.30,.05
assert np.all((b[w>0]>=0)&(b[w>0]<=b_cap))
assert np.all((B[W>0]>=0)&(B[W>0]<=b_cap))
assert np.all((V[W>0]>=0)&(V[W>0]<=v_cap))
inside=v<=v_cap
wb=w*q*inside
wv=np.divide(W,Q,where=Q>0,out=np.zeros_like(W))
def sum_exact(v):
    return math.fsum(map(float,v))
def log_ratio(num,den):
    return math.log(float(num)/float(den))
ratio_chain=lnV-lnB
ratio_forward=log_ratio((b_cap/v_cap)*sum_exact(wb),1)
ratio_backward=log_ratio(sum_exact(w*inside),(v_cap/b_cap)*sum_exact(wv))
print(f'P_B(V support)={sum_exact(w*inside):.9f}')
print(f'ln(Z_V/Z_B): released {ratio_chain:.9f}, B->V {ratio_forward:.9f}, V->B {ratio_backward:.9f}')
for key,vals,weights in [('B->V',b,wb),('V direct',B,W),('B restricted',b,w*inside),('V->B',B,wv)]:
    i=np.argsort(vals)
    c=np.cumsum(weights[i]); q95=np.interp(.95*c[-1],c,vals[i])
    ess=sum_exact(weights)**2/sum_exact(weights**2)
    high=sum_exact(weights*(vals>.01))/sum_exact(weights)
    print(f'{key:14s} P(B_CIP>0.01)={high:.9f}, B_CIP95={q95:.9f}, ESS={ess:.1f}')
# Reproduce the authors' posterior-interval expansion under the same
# 12 parameters, 104 measurements and 400 jackknife regions.
cal=np.load(args.package/'data'/'ezmock'/'jk_covtest.npz')
r=cal['par_hart_ratio'][:,list(cal['names']).index('BLD')].mean()
ni,pdim,ndim=400,104,12
d1,d4,d2=ni-pdim-1,ni-pdim-4,ni-pdim-2
As,Bs=2/(d1*d4),d2/(d1*d4)
fac=r*np.sqrt((1+Bs*(pdim-ndim))/(1+As+Bs*(ndim+1))/float(cal['percival_m1']))
for tag,weights in [('cippos',w),('B->V',wb),('prod',W)]:
    chain='cippos' if tag!='prod' else 'prod'
    d=np.load(args.package/'data'/'chains'/f'chain_mp_lumw1c_{chain}_q140_fog.npz')
    tm=d['derived'] if chain=='prod' else d['samples']
    x=tm[:,3]**2*tm[:,4]
    i=np.argsort(x)
    c=np.cumsum(weights[i])
    med,q95=np.interp(np.array([.5,.95])*c[-1],c,x[i])
    print(f'{tag:7s} X95 raw={q95:.9f} interval expansion={fac:.9f} reported convention={med+fac*(q95-med):.9f}')
