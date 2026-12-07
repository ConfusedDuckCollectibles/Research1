"""An illustrative conservative simultaneous confidence rectangle (not optimized)."""
from scipy.stats import beta

def cp(n,k):
    tail=.05/(2*4)
    return beta.ppf(tail,k,n-k+1), beta.ppf(1-tail,k+1,n-k)

# One permissible integer table, not a claim to the original counts.
AR,ER,BR,FR = cp(244,215),cp(244,15),cp(243,185),cp(243,61)
for name,interval in zip(("active remission","active relapse (all assigned)",
                          "placebo remission","placebo relapse (all assigned)"),(AR,ER,BR,FR)):
    print(name, *(f"{100*x:.3f}%" for x in interval))
a,e,b,f=AR[0],ER[1],BR[0],FR[0]
q=a+b-1
assert 0<=e<=a<=1 and 0<=f<=b<=1 and q>0
upper=(min(q,e)-max(0,f-b+q))/q
print(f"Feasible adverse corner upper contrast: +{100*upper:.3f} pp")
assert upper>0
