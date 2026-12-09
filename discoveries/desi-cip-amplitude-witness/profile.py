"""Optional numerical profile of the released DESI DR1 likelihood."""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares, minimize
from scipy.linalg import cholesky
root=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root/'scripts'))
from likelihood import Likelihood
from model import model_fog
L=Likelihood(cip_positive=True)
U=cholesky(L.cinv)
lo,hi=L.lo,L.hi
chain=np.load(root/'data/chains/chain_mp_lumw1c_prod_q140_fog.npz')
z=chain['derived'].astype(float)
ids=np.argsort(chain['weights'])[-600:]
base=np.median(z[ids],axis=0)
rng=np.random.default_rng(6407)
As=(0.,150.,200.,215.,250.,300.,360.,400.,500.,650.,1000.,2000.,2690.,3500.)
factor=2*np.pi**2*2.1e-9
def go(fixed,mode='least',bounds=None):
    low,high=(lo.copy(),hi.copy()) if bounds is None else bounds
    ix=np.array([i for i in range(12) if i not in fixed])
    ran=(high-low)[ix]
    def expand(x):
        t=low.copy();t[ix]+=x*ran
        for i,v in fixed.items():t[i]=v
        return t
    def res(x):
        return U@(L.y-model_fog(expand(x),L.tpl,L.s0,L.s2,L.xi_cip))
    def obj(x):
        rr=res(x);return rr@rr
    vals=[]
    extras=[np.r_[base[:2],n,l,base[4:]] for n,l in ((0.,0.),(-.9,1.),(-.2,1.),(2.,4.),(4.,6.),(-1.,-1.),(-6.,-4.))]
    for t in [base,*z[rng.choice(ids,3,replace=False)],*extras]:
        xx=np.clip((t[ix]-low[ix])/ran,1e-7,1-1e-7)
        if mode=='least':
            a=least_squares(res,xx,bounds=(0,1),xtol=1e-9,ftol=1e-9,gtol=1e-7,max_nfev=200)
        else:
            a=minimize(obj,xx,method='L-BFGS-B',bounds=[(0,1)]*len(xx),options={'maxiter':500,'ftol':1e-11,'gtol':1e-6})
        vals.append((obj(a.x),expand(a.x)))
    return min(vals,key=lambda p:p[0])
if __name__=='__main__':
    mode=sys.argv[2]
    for fixed in ({},{2:0.,3:0.,4:0.},{3:2.6}):
        v,u=go(fixed,mode);print('fit',fixed,v,u.tolist(),flush=True)
    for a in As:
        p,t=go({4:factor*a*a},mode)
        q,u=go({3:2.6,4:factor*a*a},mode)
        print(a,p,q,t[2],t[3],u[2],flush=True)
