#!/usr/bin/env python3
"""Independent fixed-shape, no-kinematics lens likelihood calculation."""
from pathlib import Path
import sys,pickle,warnings
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import least_squares
from scipy.linalg import cholesky, solve_triangular
from scipy.ndimage import gaussian_filter1d
from scipy.integrate import quad,cumulative_trapezoid
from scipy.interpolate import PchipInterpolator

class ArrayOnlyUnpickler(pickle.Unpickler):
    def find_class(self,m,n):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",DeprecationWarning)
            allow={('numpy','ndarray'):np.ndarray,('numpy','dtype'):np.dtype,
            ('numpy.core.multiarray','_reconstruct'):np.core.multiarray._reconstruct,
            ('numpy.core.multiarray','scalar'):np.core.multiarray.scalar}
        if (m,n) not in allow:raise pickle.UnpicklingError(f"Not an allowed array primitive: {m}.{n}")
        return allow[m,n]

def shape_pp(return_fit=False):
    sn=np.genfromtxt('pp.dat',names=True,usecols=('zHD','zHEL','m_b_corr'))
    C=np.loadtxt('pp.cov')
    n=int(C[0]);assert n==len(sn)
    C=C[1:].reshape(n,n)
    keep=sn['zHD']>.01
    z=sn['zHD'][keep]; zh=sn['zHEL'][keep]; m=sn['m_b_corr'][keep]
    assert len(z)==1590
    L=cholesky(C[keep,:][:,keep],lower=True)
    w1=solve_triangular(L,np.ones(len(z)),lower=True)
    x=np.log1p(z)
    xx=x[:,None]**np.arange(2,6)
    def errs(c):
        dz=x+xx@c
        if np.any(dz<=0):return np.ones(len(z))*1e6
        wr=solve_triangular(L,m-5*np.log10((1+zh)*dz),lower=True)
        return wr-w1*(wr@w1)/(w1@w1)
    res=least_squares(errs,[.2,-.2,0,0],xtol=1e-10,ftol=1e-10,gtol=1e-9)
    assert res.success
    c=np.r_[0.,1.,res.x]
    if return_fit:return c,np.linalg.inv(res.jac.T@res.jac)
    print('unanchored Pantheon+',len(z),'quintic',res.x,'chi2',np.sum(res.fun**2),file=sys.stderr)
    return lambda z:np.polynomial.polynomial.polyval(np.log1p(z),c)
def flat(z,om=.315):
    return quad(lambda x:1/np.sqrt(om*(1+x)**3+1-om),0,z,epsabs=1e-11)[0]

def lenses(dz,nd=2800,direct=False,gamma_sign=1):
    v=np.linspace(-.2,2.5,nd+1)
    L=[]
    for path in sorted(Path('lens').glob('*_const_processed.pkl')):
        with path.open('rb') as f:a=ArrayOnlyUnpickler(f).load()
        assert a['likelihood_type']=='DdtHistKin'
        s, l=dz(a['z_source']), dz(a['z_lens'])
        G=299792.458/75.82*l*s/(s-l)
        assert G>0
        D=a['ddt_samples']; w=a['ddt_weights']
        if w is None:w=np.ones_like(D)
        assert np.all(D>0) and np.all(w>=0) and len(D)==len(w)
        nb=a['nbins_hist'] if not direct else 600
        sh,e=np.histogram(D,nb,weights=w)
        dm=(e[:-1]+e[1:])/2
        b=a['bandwidth']
        gh=a.get('gamma_pl_ddt_slope',0.)
        if gh and gamma_sign:
            # This sensitivity uses the released independent marginal slope prior
            # and either sign convention; only one of the seven lenses is affected.
            gp=[z for z in a['prior_list'] if z[0]=='gamma_pl'][0]
            dm+=gamma_sign*gh*(gp[1]-a['gamma_pl_pivot'])
            b=np.hypot(b, gh*gp[2])
        # KDE on histogram bin centers, weighted as in the public hierarchy.
        grid=np.linspace(-1000,18000,30000)
        dens=np.exp(-0.5*((grid[:,None]-dm)/b)**2)@sh/b
        kb=a['kappa_bin_edges']
        kw=a['kappa_pdf']*np.diff(kb);assert np.all(kw>=0)
        kc=(kb[:-1]+kb[1:])/2
        # Quadrature on the released external convergence histogram.
        if direct:
            # Two midpoint subnodes in each bin, preserving probability.
            kc=(kc[:,None]+np.diff(kb)[:,None]*np.array([-.25,.25])).ravel()
            kw=np.repeat(kw/2,2)
        out=np.interp(v[:,None]*G*(1-kc),grid,dens,left=0,right=0)@(kw/kw.sum())
        L.append(out/out.max())
    assert len(L)==7
    return v,np.array(L)

def quantiles(x,d,p=(.16,.5,.84)):
    cdf=cumulative_trapezoid(d,x,initial=0)
    return np.interp(p,cdf/cdf[-1],x)
def posterior(v,L,clip=(.5,1.5),sclip=(.001,.5),order=100):
    ds=v[1]-v[0]
    sig=np.geomspace(*sclip,order)
    loges=[]
    for s in sig:
        zz=np.array([gaussian_filter1d(l,s/ds,mode='constant',truncate=6.) for l in L])
        loges.append(np.log(np.maximum(zz,1e-200)).sum(axis=0))
    w=np.ones(order);w[[0,-1]]=.5
    post=np.exp(logsumexp(loges,axis=0,b=w[:,None])-np.max(logsumexp(loges,axis=0,b=w[:,None])))
    at=(v>=clip[0])&(v<=clip[1])
    return np.where(at,post,0)

def assess(v,p):
    q=quantiles(v,p)
    return q,100*(q[2]-q[0])/(2*q[1])

if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'pp'
    z=shape_pp() if mode in ('pp','refined') else lambda z:flat(z,.3065 if mode=='flat3065' else .315)
    v,L=lenses(z,nd=(3600 if mode=='refined' else 2600),direct=mode=='refined',gamma_sign=-1 if mode=='refined' else 1)
    k=posterior(v,L,order=(140 if mode=='refined' else 110))
    print(mode,*assess(v,k))
    np.savetxt(f'lens-{mode}.csv',np.c_[v,k],delimiter=',',header='lambda_at_H_75p82,conditional_shape',comments='')
    if mode=='pp':
        for a in (.03,.08,.12):
            p=np.prod(np.array([gaussian_filter1d(l,a/(v[1]-v[0]),mode='constant',truncate=6.) for l in L]),axis=0)
            print('fixed scatter',a,*assess(v,p))
