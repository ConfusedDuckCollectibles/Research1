"""Reconstruct published safety margins and bound descriptive comparisons."""
from fractions import Fraction as F
from itertools import product
from json import loads
from math import comb, log, sqrt
from pathlib import Path
from statistics import NormalDist


def options(n, pct_tenths):
    # If percentage rounded half up to one decimal, |1000*k/n - pct_tenths|
    # is at most 0.5 with an open upper endpoint.
    lo = ((2*pct_tenths-1)*n + 1999)//2000
    hi = ((2*pct_tenths+1)*n - 1)//2000
    return list(range(max(0,lo), min(n,hi)+1))


def fit(randomized, columns):
    p = {k:int(F(str(v))*10) for k,v in columns.items()}
    return [n for n in range(1,randomized+1) if all(options(n,v) for v in p.values())]


def coarse_extrema(n, analyzed, k34, k5, combine):
    """No assumptions on grade category overlap or omitted safety cases."""
    k5 = k5 if combine else 0
    return F(max(k34,k5),n), F(min(analyzed,k34+k5)+n-analyzed,n)


def brute_extrema(n, analyzed, k34, k5, combine):
    if not combine:
        k5=0
    possible={F(k34+k5-overlap+omitted,n)
              for overlap,omitted in product(range(max(0,k34+k5-analyzed),min(k34,k5)+1),
                                             range(n-analyzed+1))}
    return min(possible),max(possible)


def bound_contrast(A,B):
    return A[0]-B[1],A[1]-B[0]


def contrast(table_a,table_b):
    a,l,u=table_a
    b,m,v=table_b
    # Worst outcomes if each marginal interval covers. No covariance assumption.
    worst=(l-v,u-m)
    # Secondary approximation assuming the printed survival CIs used log-log.
    z=NormalDist().inv_cdf(.975)
    def se(r,lo,hi):
        y=lambda f:log(-log(f/100))
        return abs(r*log(r/100))*(y(lo)-y(hi))/(2*z)
    spread=z*sqrt(se(*table_a)**2+se(*table_b)**2)
    return (a-b,worst,(a-b-spread,a-b+spread))


def fisher_2s(a,n,b,m):
    total=a+b
    possible=[comb(n,k)*comb(m,total-k)
              for k in range(max(0,total-m), min(n,total)+1)]
    observed=comb(n,a)*comb(m,b)
    return F(sum(x for x in possible if x<=observed),comb(n+m,total))


def main():
    arms=loads(Path(__file__).with_name("counts.json").read_text())["arms"]
    nums={}
    for key,row in arms.items():
        n=row["randomized"]; cols=row["safety_pct"]
        fits=fit(n,cols)
        assert len(fits)==1
        m=fits[0]
        assert all([u for u in fit(n,{k:v for k,v in cols.items() if k!=skip}) if u>=n-35]==fits for skip in cols)
        cc=[options(m,int(F(str(cols[k]))*10)) for k in ("infection34","infection5")]
        assert all(len(r)==1 for r in cc)
        nums[key]=(n,m,cc[0][0],cc[1][0])
        print(f"{key}: randomized={n}, inferred safety={m}, infections grades 3/4={cc[0][0]}, grade 5={cc[1][0]}")
        for combine in [False,True]:
            assert coarse_extrema(*nums[key],combine)==brute_extrema(*nums[key],combine)
    for comparator in ("Tal+Pom","EPd/PVd"):
        a,b="Tec+Tal",comparator
        print(f"\n{a} compared with {b}")
        _,ma,ka,_=nums[a]; _,mb,kb,_=nums[b]
        print(f" grades 3/4: exploratory treated-count Fisher p={float(fisher_2s(ka,ma,kb,mb)):.4f}")
        for mode in [False,True]:
            dl,du=bound_contrast(coarse_extrema(*nums[a],mode),coarse_extrema(*nums[b],mode))
            print(f" grades {'3–5' if mode else '3/4'}: randomized completion difference {100*float(dl):+.2f} to {100*float(du):+.2f} pp")
        for endpoint in ("pfs_12_pct","os_12_pct"):
            point,wb,z=contrast(arms[a][endpoint],arms[b][endpoint])
            print(f" {endpoint}: {point:+.1f} pp; marginal-limit range [{wb[0]:+.2f},{wb[1]:+.2f}]; exploratory log-log [{z[0]:+.2f},{z[1]:+.2f}]")


if __name__=="__main__":
    main()
