"""Aggregate PREVENT-2 sensitivity checks; not trial-adjusted inference."""
from math import comb, sqrt
from fractions import Fraction
from scipy.stats import fisher_exact

A=(143,132,211)  # No reported grade group 1+ detection, GG1, GG2+
B=(128,176,171)
n,m=sum(A),sum(B)
tot=tuple(a+b for a,b in zip(A,B))
N=n+m
assert (n,m,N)==(486,475,961)
def wilson(x,n):
    z=1.959963984540054
    p=x/n
    t=z*z/n
    c=(p+t/2)/(1+t)
    h=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+t)
    return c-h,c+h
def newcombe(a,b):
    x,y=a/n,b/m
    lo,hi=wilson(a,n)
    l2,h2=wilson(b,m)
    return x-y-sqrt((x-lo)**2+(h2-y)**2),x-y+sqrt((hi-x)**2+(y-l2)**2)
for name,a,b in [("any grade",sum(A[1:]),sum(B[1:])),("GG2+",A[2],B[2]),("GG1",A[1],B[1]),("infection",0,2)]:
    p=fisher_exact([[a,n-a],[b,m-b]]).pvalue
    lo,hi=newcombe(a,b)
    print(f"{name:12s} {a/n*100:6.2f}% {b/m*100:6.2f}% delta {(a/n-b/m)*100:+.3f} pp; Newcombe {lo*100:+.3f} to {hi*100:+.3f}, Fisher p={p:.5f}")

# Fixed pooled category totals. Test the ordered rank statistic and,
# separately, a two-sided probability-ordered omnibus (FFH) test.
rank2=(tot[0]+1,2*tot[0]+tot[1]+1,2*(tot[0]+tot[1])+tot[2]+1)
observed=sum(c*a for c,a in zip(rank2,A))
expect=n*(N+1)
observed_dist=abs(observed-expect)
win2=sum(A[i]*(B[i]+2*sum(B[:i])) for i in range(3))
assert observed-n*(n+1)==win2
sq=[[comb(s,j) for j in range(s+1)] for s in tot]
observed_mass=sq[0][A[0]]*sq[1][A[1]]*sq[2][A[2]]
allmass=omni=rank=0
for a in range(tot[0]+1):
    for b in range(max(0,n-a-tot[2]), min(tot[1],n-a)+1):
        c=n-a-b
        mass=sq[0][a]*sq[1][b]*sq[2][c]
        allmass+=mass
        if mass<=observed_mass: omni+=mass
        if abs(a*rank2[0]+b*rank2[1]+c*rank2[2]-expect)>=observed_dist:
            rank+=mass
assert allmass==comb(N,n)
print(f"ordered pairwise score (higher reported grade): {win2/(2*n*m):.6f}; exact rank p={float(Fraction(rank,allmass)):.6f}")
print(f"exact omnibus 2x3 probability-ordered p={float(Fraction(omni,allmass)):.6f}")
print(f"grade share conditional on a positive result (descriptive): {A[2]/sum(A[1:]):.4f} vs {B[2]/sum(B[1:]):.4f}")
# Point tipping for the unadjusted sample proportions, when low-grade
# positive gets one unit, high-grade positive gets w and no detection zero.
low=Fraction(A[1],n)-Fraction(B[1],m)
high=Fraction(A[2],n)-Fraction(B[2],m)
print(f"GG2+/GG1 weight making the difference zero: {float(-low/high):.6f}")

# Trial registry separate snapshot. Column order is transperineal, transrectal.
# "No detected grade" follows aggregate grade categorization, not confirmation of no disease.
print("registry alternate grading replays (0, GG1, GG2+):")
AA=(145,132,209)
BB=(131,175,171)
assert sum(AA)==486 and sum(BB)==477
for j,label in [(0,"any grade"),(2,"GG2+")]:
    a,b=(sum(AA[1:]),sum(BB[1:])) if j==0 else (AA[2],BB[2])
    print(f"  {label}: {(a/sum(AA)-b/sum(BB))*100:+.3f} pp")
# Trial registry STARTED counts give a cap on absent journal outcomes.
NA,NB=526,514
a_missing,b_missing=NA-n,NB-m
for name,a,b in [("GG2+",211,171),("any grade",343,347),("infection",0,2)]:
    ds=[Fraction(a+i,NA)-Fraction(b+j,NB)
        for i in range(a_missing+1) for j in range(b_missing+1)]
    print(f"potential outcome completion {name}: {100*float(min(ds)):+.3f} to {100*float(max(ds)):+.3f} pp")
assert 0>Fraction(211,NA)-Fraction(207,NB) and 0<Fraction(211,NA)-Fraction(206,NB)
assert Fraction(2,NA)<Fraction(2,NB)<Fraction(3,NA)
# A bounded variable has mean within its range and population SD <= half the range.
pain7={"transperineal":(64,16,486),"transrectal":(33,8.3,477)}
for name,(mean,sd,count) in pain7.items():
    assert not 0<=mean<=10
    # The sample SD version uses n-1, under the posted denominator.
    assert sd>5*sqrt(count/(count-1))
    print(f"registry 7-day pain arithmetic: {name} {mean:g} ± {sd:g} impossible on 0–10 scale")
