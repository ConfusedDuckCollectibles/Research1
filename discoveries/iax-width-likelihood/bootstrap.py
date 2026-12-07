#!/usr/bin/env python3
"""Compare raw and normalized statistics using matched null simulations."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import beta
from audit import read,fit,gauss,CUT

def band(b):
    _,x,y,sx,sy=read(b)
    d=x,y,sx,sy
    cut=CUT[b]
    single,s=fit(*d,cut)
    raw,r=fit(*d,cut,True,False)
    norm,n=fit(*d,cut,True,True,seed=raw)
    return d,cut,single,raw,norm,np.array([r-s,n-s])*2

def block(b,start,num,seed):
    (x,y,sx,sy),cut,single,raw,norm,obs=band(b)
    mu,sd=gauss(single,x,sx,sy)
    rng=np.random.default_rng(seed)
    hits=np.zeros(2,int)
    good=0
    for i in range(num):
        yy=mu+sd*rng.normal(size=len(x))
        n=sum(yy>cut)
        if not 3<=n<=len(x)-3:
            continue
        d=x,yy,sx,sy
        _,s=fit(*d,cut,seed=single)
        pr,r=fit(*d,cut,True,False,seed=raw)
        _,v=fit(*d,cut,True,True,seed=pr)
        hits+=((np.array([r-s,v-s])*2)>=obs)
        good+=1
    return good,hits

def main():
    flags=argparse.ArgumentParser()
    flags.add_argument('--draws',type=int,default=512)
    flags.add_argument('--workers',type=int,default=8)
    args=flags.parse_args()
    if args.draws <= 0 or args.workers <= 0 or args.draws % args.workers:
        flags.error("draws and workers must be positive, and draws divisible by workers")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs={}
        for b in ('r','B'):
            jobs[b]=[pool.submit(block,b,j,args.draws//args.workers,20261207+1231*j+(123473 if b=='B' else 0)) for j in range(args.workers)]
        for b,subset in jobs.items():
            rows=[f.result() for f in subset]
            n=sum(row[0] for row in rows)
            h=sum(row[1] for row in rows)
            print(b,'eligible',n,'out of',args.draws,'observed raw and normalized improvements',band(b)[-1],flush=True)
            for label,k in zip(('raw','normalized'),h):
                interval=(beta.ppf(.025,k,n-k+1) if k else 0,beta.ppf(.975,k+1,n-k) if k<n else 1)
                print(label,'tail',k,'p add-one',(k+1)/(n+1),'binomial 95%',interval,flush=True)

if __name__=='__main__':
    main()
