from math import ceil,exp,floor,log,sqrt
from statistics import NormalDist
from fractions import Fraction as F
z=NormalDist().inv_cdf(.975)
eps=.0005

def interval(s,g):
    a=log(-log(s))
    b=z*sqrt(g)/abs(log(s))
    return exp(-exp(a+b)),exp(-exp(a-b))

def witness(n,s,lo,hi,d):
    """Synthetic KM histories, only risk-set counts, no patient data."""
    def scan(next_risk,left,S,G,risks):
        if not left:
            L,H=interval(S,G)
            if abs(S-s)<=eps and abs(L-lo)<=eps and abs(H-hi)<=eps:
                return risks,(S,L,H)
            return None
        for r in range(next_risk,left,-1):
            Sp=S*(r-1)/r
            # If no more censoring occurs, this is the largest possible final KM estimate.
            if Sp*(r-left)/(r-1) < s-eps:
                break
            got=scan(r-1,left-1,Sp,G+1/(r*(r-1)),risks+[r])
            if got:
                return got
        return None
    return scan(n,d,1.,0.,[])

for name,N,S,L,U,risk,censored in [
    ('FNP122',67,.791,.667,.873,29,21),
    ('Placebo',33,.870,.688,.949,14,15)
]:
    events=N-risk-censored
    death_upper=floor(N*(1-S+eps))
    width=log(-log(L-eps))-log(-log(U+eps))
    death_lower=ceil((2*z/width)**2)
    print(name,'composite events',events,'death bound',death_lower,death_upper)
    for d in range(death_lower,death_upper+1):
        print(d,witness(N,S,L,U,d))
    print('composite count minus maximum deaths:',events-death_upper)
# The abstract's primary contrast is adjusted; these are only raw registry contrasts.
print('week-48 raw functional difference', F('-11.2')-F('-10.8'))
print('published adjusted functional difference',F('.78'))
print('week-72 composite minus death-only gap (pp)',100*(F('.728')-F('.870')-F('.791')+F('.870')))
print('registry/journal ratio of placebo week-24 model-slope SE',F('.265')/F('.0265'))

# Independent 14-death exclusion for the conditional Greenwood model.
# Two or more censors maximize survival when placed immediately before
# the last death. More censoring cannot raise the death-only KM estimate.
assert F(54,67)*F(51,52) < F('.7905')
matches=[]
for c in range(15):
    # Zero censors before last death (c=14), or one after c deaths.
    risk=(list(range(67,53,-1)) if c==14 else
          list(range(67,67-c,-1))+list(range(66-c,52,-1)))
    S=F(1)
    G=F(0)
    assert len(risk)==14
    for r in risk:
        S*=F(r-1,r);G+=F(1,r*(r-1))
    if F('.7905')<=S<=F('.7915'):
        matches.append((c,tuple(round(x,6) for x in interval(float(S),float(G)))))
assert matches==[(13,(.672405,.870354)),(14,(.672836,.870526))]
print('14-death histories matching survival, then their CIs:',matches)
