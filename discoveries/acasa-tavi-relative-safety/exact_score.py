"""Exact-unconditional (finite binomial sample space) RR noninferiority score test."""
import numpy as np
from scipy.stats import hypergeom, binom
import heapq
from scipy.optimize import minimize_scalar

def solve(n,m,x,y,r):
    Y,X=np.meshgrid(np.arange(m+1),np.arange(n+1))
    s=X+Y
    B=r*Y+X+r*n+m
    p=2*s/(B+np.sqrt(np.maximum(0,B*B-4*r*(n+m)*s)))
    v= r*p*(1-r*p)/n+r*r*p*(1-p)/m
    z=np.divide(X/n-r*Y/m,np.sqrt(np.maximum(0,v)),out=np.zeros_like(p,dtype=float),where=v>0)
    reject=z <= z[x,y]+1e-12
    assert np.all(reject[:-1,:]>=reject[1:,:]) and np.all(reject[:,:-1]<=reject[:,1:])
    # At the least favorable boundary, construct independent latent Bernoulli(q) indicators.
    # Each comparator success is independently kept with probability 1/r.
    # Conditional on T=q-indicator count, treated indicators have a hypergeometric law.
    N=n+m
    k=np.arange(n+1)
    least_Y=np.where(reject.any(1),reject.argmax(1),m+1)
    coeff=np.empty(N+1)
    for t in range(N+1):
        j=k[(k<=t)&(k>=t-m)]
        coeff[t]=hypergeom.pmf(j,N,n,t) @ binom.sf(least_Y[j]-1,t-j,1/r)
    def split(vec):
        left=[vec[0]]
        right=[vec[-1]]
        while len(vec)>1:
            vec=(vec[:-1]+vec[1:])/2
            left.append(vec[0]);right.append(vec[-1])
        return np.array(left),np.array(right[::-1])
    best=max(coeff[0],coeff[-1])
    h=[(-max(coeff),0,0.,1.,coeff)]
    count=0
    while h and -h[0][0]>best+1e-9:
        _,_,a,b,v=heapq.heappop(h)
        l,rr=split(v); c=(a+b)/2
        best=max(best,l[-1])
        for x1,y1,w in [(a,c,l),(c,b,rr)]:
            count+=1
            if max(w)>best+1e-9:heapq.heappush(h,(-max(w),count,x1,y1,w))
    assert count<2000
    # Independent dense evaluation over the Bernoulli(q) law and scalar maximization near its highest grid point.
    q=np.linspace(0,1,2001)
    k=np.arange(N+1)
    probs=binom.pmf(k[None,:],N,q[:,None])@coeff
    idx=np.argmax(probs)
    fun=lambda v:-float(binom.pmf(k,N,v)@coeff)
    direct=minimize_scalar(fun,bounds=(q[max(0,idx-2)],q[min(len(q)-1,idx+2)]),method='bounded',options={'xatol':1e-12})
    assert abs(best+direct.fun)<2e-8
    return dict(n=n,m=m,x=x,y=y,RR_null=r,z=z[x,y],p_lower=float(best),p_upper=float(best+1e-9),baseline_p=float(direct.x/r))
if __name__=='__main__':
 import json
 print(json.dumps([solve(n,180,x,19,1.35) for n,x in [(174,13),(180,13),(180,14)]],indent=2))
