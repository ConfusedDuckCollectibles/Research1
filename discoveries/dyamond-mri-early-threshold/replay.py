"""Exact aggregate replay of the DYAMOND two-stage diagnostic yield design."""
from math import comb
from scipy.stats import binom
from scipy.optimize import brentq

P0, P1, N1 = .004, .011, 381
def direct_pmf(n,k,p):
    return comb(n,k)*p**k*(1-p)**(n-k)
def direct_sf(n,k,p):
    if k<=0: return 1.
    return sum(direct_pmf(n,j,p) for j in range(k,n+1))
def trial(n,p,use_scipy=False):
    pmf=(lambda a,b,c: binom.pmf(b,a,c)) if use_scipy else direct_pmf
    sf=(lambda a,b,c: binom.sf(b-1,a,c)) if use_scipy else direct_sf
    early=sf(N1,5,p)
    late=sum(pmf(N1,x,p)*sf(n-N1,8-x,p) for x in [2,3,4])
    return early,late,early+late
def selective_tail(p):
    return binom.sf(7,N1,p)/binom.sf(4,N1,p)
def main():
    for n in [959,960,971,972,1000]:
        a,b=trial(n,P0),trial(n,P1)
        a2,b2=trial(n,P0,True),trial(n,P1,True)
        assert max(abs(x-y) for x,y in zip((*a,*b),(*a2,*b2)))<1e-12
        print("two-stage",n,"type I",a,"power",b)
    for k in [4,5,8]:
        p=direct_sf(N1,k,P0)
        assert abs(p-binom.sf(k-1,N1,P0))<1e-12
        print("count",k,"yield per 1000",1000*k/N1,"fixed-stage exact tail",p)
    cutoff=next(n for n in range(959,1001) if trial(n,P0)[-1]>.05)
    assert cutoff==972
    print("early-success conditional tail at null",selective_tail(P0))
    print("early-success conditional one-sided 95% lower yield (per 1000)",
          1000*brentq(lambda p:selective_tail(p)-.05,1e-6,.1))
    print("among MRI scans: recall, biopsy, scheduled repeat or recall, minimum biopsied without current cancer",
          tuple(x/N1 for x in [44,37,74,29]))
    print("preference among scanned, worst/best nonresponder assignments",207/N1,(207+381-256)/N1)
if __name__=="__main__":
    main()
