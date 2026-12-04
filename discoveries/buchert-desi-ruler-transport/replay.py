"""DESI DR2 Buchert ruler stress test. Run with numpy and scipy."""
import numpy as np
from math import exp,sqrt
from scipy.integrate import solve_ivp,quad
from scipy.optimize import minimize
from pathlib import Path
from urllib.request import urlopen
from hashlib import sha256
BASE = ('https://raw.githubusercontent.com/CobayaSampler/bao_data/'
        'bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2/'
        'desi_gaussian_bao_ALL_GCcomb_')
def data(which, digest):
    path = Path(which + '.txt')
    if not path.exists():
        path.write_bytes(urlopen(BASE + which + '.txt', timeout=20).read())
    assert sha256(path.read_bytes()).hexdigest() == digest, path
    return path
mean = data('mean','9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585')
cov = data('cov','252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509')
z,y=np.loadtxt(mean,usecols=(0,1)).T
za,iz=np.unique(z,return_inverse=True); uu=np.log1p(za); C=np.loadtxt(cov); P=np.linalg.inv(C)
kind=np.loadtxt(mean,usecols=(2,),dtype=str,skiprows=1)
def pack(r,h):
    return np.where(kind=='DV_over_rs',(z*h[iz]*r[iz]**2)**(1/3),np.where(kind=='DM_over_rs',r[iz],h[iz]))
def theory(m,n,pres,anchor=0,independent=False):
    K=1. if pres=='I' else (n+6)*(1-m)/4.
    def dyn(s,r):
        a=exp(-s)
        E=sqrt(m*a**-3+(1-m)*a**n)
        k=-K*a**(n+2.); t=1-k*r*r
        F=1+(n+2)*k*r*r/(2*t)
        return a,E,sqrt(t),F
    if independent:
        from scipy.optimize import brentq
        def f(s,Y):
            a,E,t,F=dyn(s,Y[0])
            return [t/(a*E),F]
        cc=solve_ivp(f,[0.,2.5],[0.,0.],dense_output=True,atol=1e-12,rtol=1e-11,method='DOP853')
        sa=np.array([brentq(lambda s:cc.sol(s)[1]-u,0,2.5) for u in uu])
        rr=cc.sol(sa)[0]
    else:
        def f(u,Y):
            a,E,t,F=dyn(*Y)
            return [1/F,t/(a*E*F)]
        sa,rr=solve_ivp(f,[0.,uu[-1]],[0.,0.],t_eval=uu,atol=1e-10,rtol=1e-9,method='DOP853').y
    hd=np.array([t**anchor/(E*F*exp(u-s)) for u,s,r in zip(uu,sa,rr) for a,E,t,F in (dyn(s,r),)])
    return pack(rr,hd)
def objective(sh):
    norm=(sh @ P @ y)/(sh @ P @ sh)
    d=sh*norm-y
    return d @ P @ d,norm
def flrw(m,k=0):
    def E(z): return sqrt(m*(1+z)**3+k*(1+z)**2+1-m-k)
    X=np.array([quad(lambda x:1/E(x),0,t)[0] for t in za])
    if k>0:X=np.sinh(sqrt(k)*X)/sqrt(k)
    if k<0:X=np.sin(sqrt(-k)*X)/sqrt(-k)
    return pack(X,np.array([1/E(t) for t in za]))
def fit(pres,anchor,independent=False,start=None):
    fn=lambda v:objective(theory(*v,pres,anchor,independent))[0]
    starts=[start] if start is not None else [[.3,0.],[.48,-.75],[.3,-1.8],[.2,.7],[.6,-.8]]
    fits=[minimize(fn, x, bounds=[(.1,.8),(-2.9,2.)], method='Nelder-Mead',options={'xatol':3e-9,'fatol':1e-10}) for x in starts]
    p=min(fits,key=lambda s:s.fun)
    x=p.x
    h=1e-4; ee=np.eye(2)*h
    H=np.array([[(fn(x+a+b)+fn(x-a-b)-fn(x+a-b)-fn(x-a+b))/(4*h*h) for a in ee] for b in ee])
    er=np.sqrt(np.diag(2*np.linalg.inv(H)))
    norm=objective(theory(*x,pres,anchor,independent))[1]
    return p.fun,x,er,299792.458/norm

from scipy.optimize import differential_evolution

def robust(m,n,pres,gamma,drag=None):
    # Follow the first redshift branch starting at the observer in scale-factor time.
    K=1. if pres=='I' else (n+6)*(1-m)/4.
    def dyn(s,r):
        a=exp(-s); E=sqrt(m*a**-3+(1-m)*a**n)
        k=-K*a**(n+2.); t=1-k*r*r
        f=1+(n+2)*k*r*r/(2*t)
        return a,E,sqrt(t),f
    def fn(s,Y):
        a,E,q,f=dyn(s,Y[0]); return [q/(a*E),f]
    def stop(s,Y):
        return Y[1]-uu[-1]
    stop.terminal=True
    stop.direction=1
    w=solve_ivp(fn,[0.,6.],[0.,0.],events=stop,dense_output=True,max_step=.125,rtol=3e-9,atol=1e-10,method='DOP853')
    if len(w.t_events[0])!=1:return None
    from scipy.optimize import brentq
    if min(dyn(s,r)[-1] for s,r in zip(w.t,w.y[0]))<=0: return None
    sa=np.array([brentq(lambda s:w.sol(s)[1]-u,0,w.t[-1],xtol=1e-12) for u in uu[:-1]]+[w.t[-1]])
    rr=w.sol(sa)[0]
    h=np.array([q**gamma/(e*f*exp(u-s)) for u,s,r in zip(uu,sa,rr) for a,e,q,f in (dyn(s,r),)])
    if drag is not None:
        h=h/np.sqrt(1+K*drag**(n+2)*rr**2)
    return pack(rr,h)
def mask_obj(pres,anchor,drop=None,global_=False):
    sel=(z!=drop) if drop else np.ones_like(z,dtype=bool)
    yp=y[sel]; Pp=np.linalg.inv(C[np.ix_(sel,sel)])
    def f(v):
        shape=robust(*v[:2],pres,v[2] if anchor is None else anchor)
        if shape is None:return 1e12
        q=shape[sel]; scale=np.clip((q @ Pp @ yp)/(q @ Pp @ q),299792.458/20000,299792.458/4000)
        d=q*scale-yp
        return d @ Pp @ d
    bounds=[(.01,.99),(-3,3)]
    if anchor is None:bounds.append((0.,2.))
    start={'I':[.46,-.70],'II':[.43,-.72]}[pres]
    if anchor is None:start.append(1.)
    if global_: return differential_evolution(f,bounds,seed=761,popsize=8,tol=1e-7,polish=True)
    return minimize(f,start,bounds=bounds,method='Nelder-Mead',options={'xatol':1e-7})

def apfit(pres,gamma):
    bins=[np.where(z==t)[0] for t in za[1:]]
    Ys=[y[j] for j in bins]
    Ps=[np.linalg.inv(C[np.ix_(j,j)]) for j in bins]
    def loss(v):
        pred=robust(*v,pres,gamma)
        if pred is None:return 1e12
        return sum(objective_bin(pred[j],yy,pp) for j,yy,pp in zip(bins,Ys,Ps))
    return differential_evolution(loss,[(.01,.99),(-3,3)],seed=543,popsize=8,tol=1e-7)
def objective_bin(q,yp,pp):
    d=q*((q @ pp @ yp)/(q @ pp @ q))-yp
    return d @ pp @ d


if __name__ == '__main__':
    f = minimize(lambda x: objective(flrw(x[0]))[0],[.3],bounds=[(.1,.8)],method='Nelder-Mead')
    assert abs(f.fun-10.27105)<1e-3
    print('Flat LCDM',f.fun,f.x)
    for pres in ('I','II'):
        full = {}
        for g in (0.,1.,None):
            p = mask_obj(pres,g,global_=True)
            full[g]=p
            print('Full',pres,g,p.fun,p.x,flush=True)
            if g is not None:
                fst=fit(pres,g,False,p.x); snd=fit(pres,g,True,p.x)
                assert abs(fst[0]-snd[0])<1e-5 and abs(p.fun-snd[0])<1e-5
                assert np.max(abs(fst[1]-snd[1]))<1e-5
        assert full[0.].fun-full[1.].fun > {'I':46,'II':30}[pres]
        for drop in za:
            c=mask_obj(pres,1.,drop); p=mask_obj(pres,0.,drop)
            print('Leave-one-bin-out',pres,drop,p.fun-c.fun,flush=True)
            assert p.fun-c.fun > {'I':26,'II':19}[pres]
        for g in (0.,1.):
            p=apfit(pres,g)
            print('Radial/transverse only',pres,g,p.fun,p.x,flush=True)
    for m in (.2,.3,.4,.5):
        a=robust(m,-2,'II',0)
        b=robust(m,-2,'II',1)
        ref=flrw(m,1-m)
        assert np.max(abs(a/ref-1))<1e-8
        print('Open FLRW:',m,max(abs(a/ref-1)),b[-2]/ref[-2])

    for pres in ('I','II'):
        def fn(v):
            q=robust(*v[:2],pres,0)
            if q is None:return 1e12
            return objective(q*(1+z)**(-v[2]))[0]
        p=differential_evolution(fn,[(.01,.99),(-3,3),(-1,1)],seed=317,popsize=8,tol=1e-7)
        print('smooth equiv',pres,p.fun,p.x,'ratio at 2.33',3.33**p.x[2],flush=True)

    for pres in ('I','II'):
        a_drag=1/1060
        def f(v):
            q=robust(*v,pres,1,drag=a_drag)
            return objective(q)[0] if q is not None else 1e12
        p=differential_evolution(f,[(.01,.99),(-3,3)],seed=321,popsize=8,tol=1e-7)
        m,n=p.x
        cord=robust(m,n,pres,1)
        drag=robust(m,n,pres,1,drag=a_drag)
        print('drag',pres,p.fun,p.x,'highest-z radial ratio (coordinate/drag):',cord[-2]/drag[-2],flush=True)
    for n in [-2,-1.99,-1.9,-1.5,-1,-.74]:
        q=robust(.3,n,'II',1); a=robust(.3,n,'II',1,drag=1/1060)
        print('drag ratio at z=2.33',n,q[-2]/a[-2],flush=True)
    assert np.max(np.abs(robust(.3,-2,'II',1,drag=1/1060)/flrw(.3,.7)-1))<1e-8
