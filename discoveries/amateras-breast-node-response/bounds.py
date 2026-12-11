"""Exact descriptive calculations from aggregate AMATERAS-BC tables only."""
from fractions import Fraction as F
from itertools import product

def possible_joint(n,a,b):
    return [both for both in range(n+1)
            if min(both,a-both,b-both,n-a-b+both)>=0]

def verified_clearance(breast_clear):
    # Table 3: N=126, 116 labelled ypN0, 2 without axillary staging.
    n=126
    # Conservative: each unstaged person could be one of the 116 labels.
    choices=[k for confirmed_n0 in range(114,117)
             for k in possible_joint(n,breast_clear,confirmed_n0)]
    analytic=(max(0,breast_clear+114-n), min(breast_clear,116))
    assert (min(choices),max(choices))==analytic
    return analytic

def as_percent(f):return f"{100*f:.4f}%" if isinstance(f,float) else f"{100*float(f):.4f}%"

def missed_fraction(lower,upper):
    # 196 qualify clinically in the earlier 340-person analysis; 126 of
    # the 144 not selected have resection pathology. The rest are unknown.
    # No need to posit that everyone not selected underwent surgery.
    rates=[F(nonselected+unverified,selected+nonselected+unverified)
           for selected,nonselected,unverified in product(range(197),range(lower,upper+1),range(19))]
    ans=F(lower,196+lower)
    assert min(rates)==ans
    return ans

for lab,a in [('ypT0/is + confirmed ypN0',53),('ypT0 + confirmed ypN0',28)]:
    lo,hi=verified_clearance(a)
    print(lab,'operated nonselected range',lo,hi)
    print('  all 144 nonselected range',lo,hi+18)
    print('  minimum share of clear responders missed:',as_percent(missed_fraction(lo,hi)))
for n in (327,342,353):print('Later cohort entered omission pathway:',195,n,as_percent(F(195,n)))
print('Upper cap eligible in omission pathway with no documented later surgery:',
      as_percent(F(195-4,342)))
point,lower=F(985,1000),F(953,1000)
for L in [point,lower]:
    # Comparator survival can never exceed 100%; grid-check best-case
    # potential comparator advantage, without treating the comparator as observed.
    hi=max(F(x,1000)-L for x in range(1001))
    assert hi==1-L
    print('Upper ceiling on surgery survival advantage at omission value',as_percent(L),':',as_percent(hi))
