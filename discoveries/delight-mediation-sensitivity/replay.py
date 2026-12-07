"""Aggregate-only checks for the DELIGHT effect and mediation summaries."""
from fractions import Fraction as Q
from math import sqrt
from itertools import product

arms=((108,101,13),(109,103,17))
def gap(x,y): return Q(13+x,108)-Q(17+y,109)
ends=[gap(x,y) for x,y in product(range(8),range(7))]
assert len(ends)==56
print("12-week cognitive response: complete-case difference %.6f pp; randomized-denominator completion [%.6f, %.6f] pp."%(100*float(Q(13,101)-Q(17,103)),100*min(ends),100*max(ends)))
print("24-week re-randomized crude response (keep minus stop): %.6f pp."%(100*(Q(5,48)-Q(10,53))))
rows=[("VAN-DAN",4.95,.36,.71),("VAN-ECN",10.18,.42,1.17),
      ("ECN-EMN",8.75,.41,1.07),("VAN-EMN",6.29,.37,.81)]
guesses=[]
for label,F,r,indirect in rows:
    # 2x2 mixed ANOVA time-by-group contrast = two-sample t^2 for
    # change values with complete paired observations, no covariates.
    a=sqrt(F/(F+30))
    c=r/(a+(indirect/.55)*(1-a*a)/a)
    u=1-a*a
    k=r-a*c
    v=1-c*c
    b=k/u
    e=v-k*k/u
    assert e>0
    partial=k/sqrt(u*v)
    # T standardized, U and eta independent of T and one another.
    # Write M = a*T+U; Y = direct*T+beta*M+lambda*U+eta.
    # All four moments are exactly invariant in beta.
    models=[]
    for beta in (b,0,-b):
        direct=c-a*beta
        lam=b-beta
        VarV=lam**2*u+e
        rho=lam*sqrt(u/VarV)
        assert abs(direct+a*beta-c)<1e-12
        assert abs(a*c+(beta+lam)*u-r)<1e-12
        assert abs(c*c+(beta+lam)**2*u+e-1)<1e-12
        models.append((a*beta,rho))
    assert abs(models[1][1]-partial)<1e-12
    print(f"{label}: assignment–FC r={a:.6f}, reconstructed assignment–MoCA r={c:.6f}; path can be zero at residual correlation {partial:.6f}; opposite path with rho={models[2][1]:.6f}.")
    guesses.append(partial)
assert .34<min(guesses)<.36 and .41<max(guesses)<.43
# Separate check: Benjamini-Hochberg on the four reported mediation tests.
P=[.014,.024,.028,.060]
bh=[min(len(P)*P[j]/(j+1) for j in range(i,len(P))) for i in range(len(P))]
print("BH on four reported p-values (rounding):", " ".join(f"{q:.6f}" for q in bh))
print("Bonferroni benchmark for four (not the published analysis):", " ".join(f"{min(4*p,1):.3f}" for p in P))
