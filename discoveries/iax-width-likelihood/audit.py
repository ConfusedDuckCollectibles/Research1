#!/usr/bin/env python3
"""Normalize response-split densities and check prediction of held-out rows."""
import csv
from itertools import permutations
from pathlib import Path
from math import log
import numpy as np
from scipy.optimize import minimize
from scipy.special import log_ndtr
from scipy.stats import pearsonr
LOG2PI=log(2*np.pi)
PARAM=[(-25,25),(-35,5),(-9,2.5)]
VJM={'r':(-13.53,.10,.58,.13),'B':(-12.68,.10,1.85,.05)}
CUT={'r':-15.,'B':-15.5}

def read(b):
    with Path(f'Iax_{b}_band.csv').open() as f:
        data=[(r['Name'],float(r['M_'+b]),float(r['M_'+b+'_err']),
               float(r['dm15_'+b]),float(r['dm15_'+b+'_err'])) for r in csv.DictReader(f)]
    data.append(('2024vjm',*VJM[b]))
    y,sy,x,sx=np.array([r[1:] for r in data]).T
    return [r[0] for r in data],x-1,y,np.maximum(sx,.005),np.maximum(sy,.01)

def gauss(p,x,sx,sy):
    a,b,s=p
    return a*x+b, np.sqrt(sy**2+(a*sx)**2+np.exp(2*s))

def evaluate(p,x,y,sx,sy,cut,normalize=True):
    if len(p)==3:
        mu,s=gauss(p,x,sx,sy)
        return -0.5*((y-mu)/s)**2-np.log(s)-.5*LOG2PI
    ml,sl=gauss(p[:3],x,sx,sy)
    mh,sh=gauss(p[3:],x,sx,sy)
    hi=y>cut
    mu=np.where(hi,mh,ml)
    s=np.where(hi,sh,sl)
    z=np.logaddexp(log_ndtr((cut-ml)/sl),log_ndtr((mh-cut)/sh))
    return evaluate_gauss(mu,s,y)-(z if normalize else 0)

def evaluate_gauss(mu,s,y):
    return -.5*((y-mu)/s)**2-np.log(s)-.5*LOG2PI

def fit(x,y,sx,sy,cut,split=False,normalize=True,seed=None):
    slices=[np.ones(len(y),bool)] if not split else [y<=cut,y>cut]
    starts=[]
    for m in slices:
        a,b=np.polyfit(x[m],y[m],1)
        scale=max(np.std(y[m]-a*x[m]-b),.04)
        starts += [a,b,log(scale)]
    seeds=[np.array(starts)]
    seeds += [seeds[0]+np.tile([0.,0.,s],len(slices)) for s in (-3.,1.5)]
    seeds += [np.array([t for m in slices for t in (0.,y[m].mean(),log(max(np.std(y[m]),.04)))])]
    if seed is not None:
        seeds.append(seed)
        for r in (1.,2.):
            seeds.append(seed+np.array([r,-r,.0,-r,r,.0]) if split else seed+np.array([r,-r,0.]))
    bounds=PARAM*len(slices)
    def obj(p):
        return -sum(evaluate(p,x,y,sx,sy,cut,normalize))
    results=[minimize(obj,np.clip(st,*np.array(bounds).T),method='L-BFGS-B',bounds=bounds,
                      options={'ftol':1e-12,'gtol':1e-7,'maxiter':1600}) for st in seeds]
    best=min(results,key=lambda r:r.fun)
    assert np.isfinite(best.fun)
    return best.x,-best.fun

def ic(ll,k,n): return 2*k-2*ll+2*k*(k+1)/(n-k-1), k*log(n)-2*ll

def corr(x,y):
    if not len(x): return
    x,y=x-x.mean(),y-y.mean()
    return (x@y)/np.sqrt((x@x)*(y@y))

def run(b,floor=.005):
    names,x,y,sx,sy=read(b)
    sx=np.maximum(sx,floor)
    cut=CUT[b];d=(x,y,sx,sy)
    m,ll=fit(*d,cut)
    naive,l0=fit(*d,cut,True,False)
    norm,l1=fit(*d,cut,True,seed=naive)
    n=len(x)
    print(b,'n',n,'cut',cut,'n faint',sum(y>cut),'width-error floor',floor)
    print('  log likelihoods single, raw split, proper split',ll,l0,l1)
    print('  AICc/BIC split minus single, raw:',np.subtract(ic(l0,6,n),ic(ll,3,n)),
          '; normalized:',np.subtract(ic(l1,6,n),ic(ll,3,n)))
    print('  slopes single/raw(bright,faint)/proper(bright,faint)',m[0],naive[::3],norm[::3])
    mb,sb=gauss(naive[:3],x,sx,sy)
    mf,sf=gauss(naive[3:],x,sx,sy)
    z=np.exp(np.logaddexp(log_ndtr((cut-mb)/sb),log_ndtr((mf-cut)/sf)))
    print('  raw split density mass over y min,max',min(z),max(z),'log-mass correction',sum(np.log(z)))
    score=[]
    for i in range(n):
        keep=np.arange(n)!=i
        red=[ar[keep] for ar in d]
        left=[ar[~keep] for ar in d]
        p0,_=fit(*red,cut,seed=m)
        p1,_=fit(*red,cut,True,seed=norm)
        score.append(float(evaluate(p1,*left,cut)[0]-evaluate(p0,*left,cut)[0]))
    print('  LOO split-minus-single total',sum(score),'range',min(score),max(score),
          'number improved',sum(v>0 for v in score),'most negative',names[np.argmin(score)])
    # Purely descriptive fixed-sample association; no measurement-error model here.
    f=y>cut
    r=corr(x[f],y[f])
    draws=[corr(x[f],np.asarray(yy)) for yy in permutations(y[f])]
    print('  faint Pearson and default t p',pearsonr(x[f],y[f]),
          'exact permutation two-sided p',np.mean(np.abs(draws)>=abs(r)-1e-12))
    print('  faint leave-one-out r',(list(zip(np.array(names)[f],
          [round(corr(np.delete(x[f],i),np.delete(y[f],i)),4) for i in range(sum(f))]))))

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--floor',type=float,default=.005)
    args=parser.parse_args()
    for band in ('r','B'):
        run(band,args.floor)
