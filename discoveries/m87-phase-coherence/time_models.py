"""Conditional forecasts for M87 from Cui et al. Figure 2b source data."""
from pathlib import Path
from itertools import product
from functools import lru_cache
from scipy.special import logsumexp, ndtr
import argparse
import openpyxl
import numpy as np

PARSER=argparse.ArgumentParser()
PARSER.add_argument('--source',type=Path,default=Path('cui-source.xlsx'))
PARSER.add_argument('--fast',action='store_true')
ARGS=PARSER.parse_args()
WBOOK=openpyxl.load_workbook(ARGS.source,data_only=True,read_only=True)
def read_sheet(name):
    return np.asarray(sorted([(r[1],r[2]-288.,r[3],int(r[4]=='K'))
                              for r in WBOOK[name].values
                              if isinstance(r[0],int)]))
R=read_sheet('Fig2b')
def rebin(rows):
    grouped={}
    for t,pa,se,k in rows:
        grouped.setdefault((int(t),k),[]).append((t,pa,se))
    out=[]
    for (yr,k),samples in sorted(grouped.items()):
        t,y,e=np.asarray(samples).T
        weights=1/e**2
        pa=(weights@y)/weights.sum()
        varfac=max(1.,(weights@((y-pa)**2))/max(1,len(y)-1))
        sd=max(.7,np.sqrt(varfac/weights.sum()))
        out.append(((weights@t)/weights.sum(),pa,sd,k))
    return np.asarray(sorted(out))
PER=np.geomspace(5.,25.,41 if not ARGS.fast else 23)
VARS=[(2000,False,'OU',1.,1.),(2006,False,'OU',1.,1.),
      (2006,True,'OU',1.,1.),(2006,False,'M32',1.,1.),
      (2006,False,'M32',2.,1.5),(2006,True,'M32',2.,1.5)]
CHOICES=('R','P','Q')
FUTURE=np.arange(2023.5,2033.6,1)
CUTS=(2013.,2016.,2018.)
GRID=np.linspace(-45,45,601)
N=100.
def regular_kernel(dt,s,l,kind):
    scaled=dt/l
    if kind=='OU':return s*s*np.exp(-scaled)
    scaled*=np.sqrt(3)
    return s*s*(1+scaled)*np.exp(-scaled)
def chis(K,y):
    L=np.linalg.cholesky(K)
    h=np.linalg.solve(L,np.broadcast_to(y,(len(K),len(y)))[...,None])[...,0]
    return -.5*((h*h).sum(axis=1)+2*np.log(np.diagonal(L,axis1=-2,axis2=-1)).sum(axis=1)+len(y)*np.log(2*np.pi)),L,h
def piece_log(vals):
    out=logsumexp(vals)-np.log(len(vals))
    return float(out)
def score(start,qonly,noise,scale,annual_sys,which='stacked'):
    data=R if which=='stacked' else rebin(read_sheet('Fig2a'))
    r=data[(data[:,0]>=start)&((data[:,3]==0) if qonly else True)]
    t,y,e,k=r.T
    n=len(t)
    dt=np.abs(t[:,None]-t[None,:])
    df=np.abs(t[:,None]-FUTURE[None,:])
    Kprior=12**2+(2*k[:,None]*k[None,:])
    yr=np.floor(t).astype(int)
    Kprior+=annual_sys**2*(yr[:,None]==yr[None,:])
    E=np.diag((e*scale)**2)
    # The future test is one independent Q-band annual estimate with a 1.5-degree formal error.
    future_error=1.5*scale
    null_parameters=list(product((.3,.8,1.6,2.8,4.5,7.0),(0.5,1,2,4,8,16,32),(.25,.7,1.4)))
    null=np.stack([Kprior+E+regular_kernel(dt,s,ell,noise)+jitter**2*np.eye(n) for s,ell,jitter in null_parameters])
    null_x=np.stack([12**2+regular_kernel(df,s,ell,noise) for s,ell,jitter in null_parameters])
    null_var=np.asarray([12**2+s*s+jitter**2+annual_sys**2+future_error**2 for s,ell,jitter in null_parameters])
    fit={}
    for label in CHOICES:
        vals=[]; trains=[[] for c in CUTS]; means=[]; sds=[]; period_scores=[]
        if label=='R':
            opts=[(0.,1.,np.inf)]
        else:
            opts=list(product((1.5,3.,5.,8.),PER,([np.inf] if label=='P' else [.5,1,2])))
        for amp,per,coh in opts:
            W=np.exp(-dt/(coh*per))*np.cos(2*np.pi*dt/per)*amp**2
            WX=np.exp(-df/(coh*per))*np.cos(2*np.pi*df/per)*amp**2
            K=null+W
            val,L,h=chis(K,y)
            near=np.linalg.solve(L,null_x+WX)
            pred=np.einsum('bn,bnm->bm',h,near)
            pv=null_var[:,None]+amp**2-(near**2).sum(axis=1)
            assert pv.min()>0
            vals.extend(val)
            means.append(pred)
            sds.append(np.sqrt(pv))
            period_scores.append((per,float(logsumexp(val))))
            for cut,coll in zip(CUTS,trains):
                nn=np.searchsorted(t,cut)
                lp,_,_=chis(K[:,:nn,:nn],y[:nn])
                coll.extend(lp)
        p=np.exp(vals-logsumexp(vals))
        mu=np.vstack(means);sd=np.vstack(sds)
        total=piece_log(vals)
        full=total
        out=[full-piece_log(v) for v in trains]
        M=[]
        for j in range(len(FUTURE)):
            # Direct finite Gaussian mixtures, no maximum-likelihood forecast.
            means_at=mu[:,j,None]; sds_at=sd[:,j,None]
            F=p@ndtr((GRID-means_at)/sds_at)
            q=np.interp([.05,.5,.95],F,GRID)
            z=(GRID-means_at)/sds_at
            den=p@(np.exp(-.5*z*z)/(np.sqrt(2*np.pi)*sds_at))
            M.append((tuple(288+q),den))
        if label!='R':
            pp={}
            for a,b in period_scores:pp.setdefault(a,[]).append(b)
            kP=np.asarray(sorted(pp))
            pP=np.asarray([logsumexp(pp[x]) for x in kP])
            qP=np.interp([.05,.5,.95],np.cumsum(np.exp(pP-logsumexp(pP))),kP)
        else:qP=None
        fit[label]=(full,out,M,qP)
    print('CONFIG',start,qonly,noise,scale,annual_sys,which,'N',n,flush=True)
    for label,(full,out,M,qP) in fit.items():
        qs='none' if qP is None else ','.join(f'{q:.2f}' for q in qP)
        print(label,'full',f'{full:.4f}','heldout',*[f'{v:.4f}' for v in out],'periods',qs,flush=True)
    for label in ('R','Q'):
        U=[]
        for j,t_ in enumerate(FUTURE):
            p=fit['P'][2][j][1]
            q=fit[label][2][j][1]
            m=(p+q)/2
            p=p/np.trapezoid(p,x=GRID); q=q/np.trapezoid(q,x=GRID)
            m=(p+q)/2
            def ent(x):
                return x*np.log(np.maximum(x,1e-250)/np.maximum(m,1e-250))
            js=.5*np.trapezoid(ent(p)+ent(q),x=GRID)
            U.append(js)
        u=np.argmax(U)
        s1=','.join(f'{q:.2f}' for q in fit['P'][2][u][0])
        s2=','.join(f'{q:.2f}' for q in fit[label][2][u][0])
        print('BEST_ARCH_OR_FUTURE',label,FUTURE[u],f'{U[u]:.4f}',s1,s2,flush=True)
        u=max((j for j,t_ in enumerate(FUTURE) if t_>=2027.5),key=lambda j:U[j])
        s1=','.join(f'{q:.2f}' for q in fit['P'][2][u][0])
        s2=','.join(f'{q:.2f}' for q in fit[label][2][u][0])
        print('BEST_FUTURE',label,FUTURE[u],f'{U[u]:.4f}',s1,s2,flush=True)
    for t_ in (2025.5,2027.5,2028.5,2030.5):
        j=np.searchsorted(FUTURE,t_)
        print('PRED',t_,*(label+':'+','.join(f'{q:.2f}' for q in fit[label][2][j][0]) for label in CHOICES),flush=True)
print('years and bands',len(R),{int(k):int(sum(R[:,3]==k)) for k in (0,1)},'cuts',CUTS,flush=True)
for cfg in VARS+[(2006,False,'OU',1.,1.,'rebin'),(2006,True,'M32',1.,1.,'rebin')]:score(*cfg)
