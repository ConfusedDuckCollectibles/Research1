"""Checks use synthetic scores and published aggregate counts only."""

from fractions import Fraction as Q
from math import ceil, erf, exp, expm1, floor, log, sqrt
from random import Random

def empirical_quantile(values, q):
    return sorted(values)[ceil(q * len(values)) - 1]

def linear_quantile(values, q):
    values = sorted(values)
    i = q*(len(values)-1)
    j = floor(i)
    return values[j] + (i-j)*(values[j+1]-values[j])

cdf = {
 "normal": lambda z: (1+erf(z/sqrt(2)))/2,
 "logistic": lambda z: 1/(1+exp(-z)),
 "extreme": lambda z: -expm1(-exp(z)),
}

def prediction(location,t,kind,scale):
    return cdf[kind]((log(t)-location)/scale)

ts=range(1,21)
rng=Random(872)
for _ in range(85):
    development=[rng.uniform(1,5) for _ in range(rng.randrange(35,121))]
    evaluation=[rng.uniform(-.5,7) for _ in range(100)]
    for kind in cdf:
        quantile_location=sorted(development)[len(development)-ceil(.75*len(development))]
        by_rank=[m<=quantile_location for m in evaluation]
        # Independent evaluation with CDF values and probability-space quantiles.
        for t in ts:
            q=empirical_quantile([prediction(m,t,kind,1.4) for m in development],.75)
            fitted=[prediction(m,t,kind,1.4)>=q for m in evaluation]
            assert fitted==by_rank
            # Linear interpolation can only affect the pair of neighboring ranks.
            ds=sorted(development,reverse=True)
            j=floor(.75*(len(ds)-1))
            ql=linear_quantile([prediction(m,t,kind,1.4) for m in development],.75)
            for m in evaluation:
                if not ds[j+1]<m<ds[j]:
                    assert (prediction(m,t,kind,1.4)>=ql)==(m<=ds[j+1])
print("All 20 horizons agree with the baseline rank for every synthetic cohort.")
print("With five equal rank groups, warning fractions by group:",
      [float(max(0,min(Q(1,5),Q(i+1,5)-Q(3,4)))/Q(1,5)) for i in range(5)])

# Table S12 age rows; conservatively invert rounding to the nearest 0.1 percentage point.
rows=[(157516,Q("0.1")),(153080,Q("8.0")),(55870,Q("43.6"))]
def min_flags(n,p):return ceil(n*(p-Q(".05"))/100)
def brute(n,p):
    return next(k for k in range(n+1) if Q(100*k,n)>=p-Q(".05"))
assert [min_flags(*r) for r in rows]==[brute(*r) for r in rows]
minimum=sum(min_flags(*r) for r in rows)
observed_ten=2969-1801 # at least 1801 of the observed cases were after year ten
print("Minimum flagged:",minimum)
print("Upper ceiling of recorded diagnoses among flags by year ten:",
      float(100*Q(observed_ten,minimum)),"%")
print("Upper ceiling among flags over all observed follow-up:",
      float(100*Q(2969,minimum)),"%")
# Positive control: personal error scales can change the ordering, so the
# result is not a general impossibility for survival models.
p=dict(kind="logistic")
fast=[prediction(2,t,scale=.7,**p) for t in ts]
slow=[prediction(3,t,scale=2,**p) for t in ts]
assert fast[0]<slow[0] and fast[-1]>slow[-1]
print("Positive control: different scales allow the curves to cross.")

# Linear probability interpolation may change classification in its single gap.
d=[-2.,-1.,0.,1.]
gaps=[]
for m in ( -2 + j/1000 for j in range(1001) ):
    b=[prediction(m,t,"logistic",1.4)>=linear_quantile([prediction(v,t,"logistic",1.4) for v in d],.75)
       for t in ts]
    if any(b) and not all(b): gaps.append(m)
assert gaps and min(gaps)>-2 and max(gaps)<-1
print("Linear-interpolation exception stayed inside the adjacent score gap.")
