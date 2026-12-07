"""Reproduce HIBISCUS marginal-data bounds with Python 3 (stdlib only)."""
from fractions import Fraction as Q
from math import comb

def rounded_count(n, tenths_of_pct):
    counts = [a for a in range(n+1) if abs(1000*Q(a,n)-tenths_of_pct) < Q(1,2)]
    assert len(counts)==1
    return counts[0]

def sharp_formula(n,h,s,l):
    return max(0,h-s-l), min(h,n-max(s,l))

def sharp_tables(n,h,s,l):
    # Independently split each adverse-event count by response status.
    # The overlap within responders runs through its full 2x2-table range.
    possible = set()
    for sr in range(max(0,s-(n-h)),min(s,h)+1):
        for lr in range(max(0,l-(n-h)),min(l,h)+1):
            for both in range(max(0,sr+lr-h),min(sr,lr)+1):
                possible.add(h-sr-lr+both)
    assert possible == set(range(min(possible), max(possible)+1))
    return min(possible),max(possible)

def binom_tail(n,k,p):
    return sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k,n+1))

def cp_lower(n,k,alpha=.025):
    if k==0: return 0.
    a,b=0.,1.
    for _ in range(70):
        m=(a+b)/2
        if binom_tail(n,k,m)<alpha: a=m
        else: b=m
    return (a+b)/2

def cp_upper(n,k,alpha=.025):
    return 1-cp_lower(n,n-k,alpha)

def main():
    s1,s0=rounded_count(191,136),rounded_count(193,202)
    assert (s1,s0)==(26,39)
    # Conservative completion of the missing safety record in placebo.
    for label, t, cs in [
        ("No serious", (93,s1,0), [(14,s0+i,0) for i in range(2)]),
        ("No hepatic", (93,0,25), [(14,0,22+i) for i in range(2)]),
        ("Neither serious nor hepatic", (93,s1,25),
         [(14,s0+i,22+j) for i in range(2) for j in range(2)]),
        ("No recorded treatment-emergent event of any kind", (93,173,0),
         [(14,178+i,0) for i in range(2)]),
    ]:
        def check(n,m):
            b=sharp_formula(n,*m)
            assert b==sharp_tables(n,*m)
            return b
        a,b=check(191,t)
        controls=[check(194,c) for c in cs]
        c,d=min(x[0] for x in controls),max(x[1] for x in controls)
        ld,ud=Q(a,191)-Q(d,194),Q(b,191)-Q(c,194)
        # Confidence interval valid for the actual composite under IID
        # sampling, whichever feasible cross-tab is hidden in the abstract.
        l=cp_lower(191,a,.0125)-cp_upper(194,d,.0125)
        u=cp_upper(191,b,.0125)-cp_lower(194,c,.0125)
        print(f"{label}: observed {a}..{b} vs {c}..{d}, "
              f"RD {100*float(ld):.4f} to {100*float(ud):.4f} pp, "
              f"conservative 95% interval {100*l:.4f} to {100*u:.4f} pp")
        if label=="Neither serious nor hepatic":
            assert (a,b,c,d)==(42,93,0,14)
            assert l>0
            lower=cp_lower(191,a)-cp_upper(194,d)
            print(f"One-sided 95% lower bound: {100*lower:.4f} pp")

if __name__=="__main__":
    main()
