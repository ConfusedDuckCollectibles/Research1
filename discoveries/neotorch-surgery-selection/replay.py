"""Aggregate, sharp binary surgical-selection calculations for Neotorch."""
from fractions import Fraction as F
from itertools import product
from scipy.stats import beta, fisher_exact
from scipy.optimize import linprog

N1,N0=250,251
s1,s0=F(210,N1),F(189,N0)
dmax=min(s0,1-s1)
gap=s1-s0

def bound(y1,y0,d):
    """Proportion d receives surgery only under placebo."""
    a=s0-d
    c=gap+d
    a1=(max(0,y1-c),min(a,y1))
    a0=(max(0,y0-d),min(a,y0))
    return ((a1[0]-a0[1])/a,(a1[1]-a0[0])/a)

def lptest(y1,y0,d):
    # Allocation of positive outcomes to always-operated and arm-only patients.
    a=s0-d
    c=s1-a
    box=[(0,float(maximum)) for maximum in (a,c,a,d)]
    out=[linprog([t,0,-t,0],A_eq=[[1,1,0,0],[0,0,1,1]],
                 b_eq=[float(y1),float(y0)],bounds=box,method="highs") for t in (1,-1)]
    assert all(x.success for x in out)
    return (out[0].fun/float(a),-out[1].fun/float(a))

def percentages(x):
    return "(" + ", ".join(f"{100*float(t):+.4f}" for t in x) + ")"

def global_ranges(y1,y0):
    # Check both endpoints and points at which any min/max branch can change.
    D={F(0),dmax,y0,y1-gap,s0-y0,s0-y1}
    rows=[]
    for d in sorted(x for x in D if 0<=x<=dmax):
        v=bound(y1,y0,d)
        assert all(abs(x-float(y))<1e-9 for x,y in zip(lptest(y1,y0,d),v))
        rows.append(v)
    return min(a for a,_ in rows),max(b for _,b in rows)

print("surgery treated, placebo, and difference:",percentages((s1,s0,gap)))
print("always-surgery population share without monotonicity:",percentages((s0-dmax,s0)))
y1,y0=F(83,N1),F(100,N0)
print("DFS reported event rate difference among operated:",percentages((y1/s1-y0/s0,)))
print("DFS always-surgery difference if no surgery-only-under-placebo:",percentages(bound(y1,y0,F(0))))
print("DFS always-surgery unrestricted difference:",percentages(global_ranges(y1,y0)))
print("DFS tipping share for reversal:",percentages((y0-y1,)))
print("Crude all-randomized indicator of undergoing surgery and having a recorded DFS event: Fisher p",
      f"{fisher_exact([[83,167],[100,151]]).pvalue:.5f}")

# Respect whole-percentage rounding; do not invent exact response numerators.
r1=[x for x in range(N1+1) if F(93,200)<=F(x,N1)<F(95,200)]
r0=[x for x in range(N0+1) if F(17,200)<=F(x,N0)<F(19,200)]
assert r1==[117,118] and r0==[22,23]
mr,ur=[],[]
for a,b in product(r1,r0):
    q1,q0=F(a,N1),F(b,N0)
    mr.append(bound(q1,q0,F(0)))
    ur.append(global_ranges(q1,q0))
print("MPR numerator possibilities in the published whole percents:",r1,r0)
for name,rows in [("monotone",mr),("unrestricted",ur)]:
    print("MPR always-surgery",name,percentages((min(a for a,_ in rows),max(b for _,b in rows))))

# For any principal allocation, p_always*(MPR_T-MPR_C)
# >= P_T(MPR) + P_C(surgery and not-MPR) - 1.
# Two simultaneous one-sided 97.5% Clopper-Pearson limits yield at least 95%
# coverage under independent binomial sampling of the trial arms.
x,z=min(r1),189-max(r0)
l1=beta.ppf(.025,x,N1-x+1)
l0=beta.ppf(.025,z,N0-z+1)
print("Conservative 95% one-sided lower bound on always-surgery MPR difference,",
      "assuming independent binomial arm sampling:",percentages((l0+l1-1,)))
