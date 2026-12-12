#!/usr/bin/env python3
"""Approximate the effect of the supernova distance-shape covariance."""
import numpy as np
from scipy.stats import qmc,norm
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import RegularGridInterpolator
from scipy.linalg import cholesky
from scipy.special import logsumexp
from lens_floor import ArrayOnlyUnpickler,Path,shape_pp,lenses,assess

def run(allct=8):
    coeff,cov=shape_pp(True)
    def fn(z):return np.polynomial.polynomial.polyval(np.log1p(z),coeff)
    v,L=lenses(fn,nd=2300)
    zl,zs=[],[]
    for p in sorted(Path('lens').glob('*_const_processed.pkl')):
        with p.open('rb') as f:d=ArrayOnlyUnpickler(f).load()
        zl.append(d['z_lens']);zs.append(d['z_source'])
    C=coeff[2:]+norm.ppf(qmc.Sobol(4,scramble=True,seed=705).random_base2(allct))@cholesky(cov,lower=True).T
    def dist(z):
        x=np.log1p(z)
        return x+C@(x[:,None]**np.arange(2,6)).T
    A,B=dist(zl),dist(zs)
    G=A*B/(B-A)
    r=G/(fn(np.array(zl))*fn(np.array(zs))/(fn(np.array(zs))-fn(np.array(zl))))
    s=np.geomspace(.001,.5,80)
    lam=np.linspace(.5,1.5,601)
    logc=np.zeros((len(r),len(s),len(lam)))
    for i in range(7):
        g=r[:,i]
        assert np.all(g>0) and np.all(g<1.4)
        sg=np.geomspace(.0005,.75,140)
        ff=np.array([gaussian_filter1d(L[i],t/(v[1]-v[0]),mode='constant',truncate=5) for t in sg])
        f=RegularGridInterpolator((np.log(sg),v),ff,bounds_error=False,fill_value=0)
        vq,sp=np.broadcast_arrays(lam[None,None,:]*g[:,None,None],np.log(g[:,None,None]*s[None,:,None]))
        zz=f((sp,vq))
        logc+=np.log(np.maximum(zz,1e-200))
    w=np.ones(len(s));w[[0,-1]]=.5
    a=logsumexp(logsumexp(logc,b=w[None,:,None],axis=1),axis=0)
    post=np.exp(a-np.max(a))
    np.savetxt(f'lens-marg{allct}.csv',np.c_[lam,post],delimiter=',',header='lambda_at_H_75p82,conditional_shape',comments='')
    print('SN distance shape propagated',len(r),assess(lam,post),'fractional lens-factor scatter per lens',np.std(r,axis=0))
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]) if len(sys.argv)>1 else 8)
