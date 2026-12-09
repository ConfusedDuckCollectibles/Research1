"""Independent aggregate bound calculations for EFZO-FIT."""
from fractions import Fraction as F
from itertools import product
from json import loads
from math import erfc, sqrt
from pathlib import Path

d=loads(Path(__file__).with_name("inputs.json").read_text())
arms=d["arms"]
assert sum(r["randomized"] for r in arms.values())==268
assert sum(r["analysis_n"] for r in arms.values())==264

def rows(name, full):
    r=arms[name]
    n=r["randomized" if full else "analysis_n"]
    a=r["known_steroid_free"]
    u=r["missing_in_analysis"]+n-r["analysis_n"]
    assert 0<=a<=a+u<=n
    return a,n,u

def pp(q):return f"{100*float(q):+.4f} pp"
def contrast(aa,bb):
    a,n,u=aa;b,m,v=bb
    completions=[F(a+i,n)-F(b+j,m) for i,j in product(range(u+1),range(v+1))]
    endpoints=(F(a,n)-F(b+v,m),F(a+u,n)-F(b,m))
    assert endpoints==(min(completions),max(completions))
    return endpoints

for name in ("low","high"):
    a,n,u=rows(name,False)
    b,m,v=rows("placebo",False)
    print(f"{name} vs placebo: {a}/{n} vs {b}/{m}; raw difference {pp(F(a,n)-F(b,m))}")
    for full in (False,True):
        aa,bb=rows(name,full),rows("placebo",full)
        lo,hi=contrast(aa,bb)
        assert lo>0
        print(f"  {'all randomized' if full else 'analysis set'}: missing {aa[2]}/{bb[2]}; {pp(lo)} to {pp(hi)}")
for full in (False,True):
    lo,hi=contrast(rows("high",full),rows("low",full))
    assert lo<0<hi
    print(f"High vs low, {'all randomized' if full else 'analysis set'}: {pp(lo)} to {pp(hi)}")

for field in ("stable_composite_odds_ratio","improvement_composite_odds_ratio"):
    mean,lo,hi=d[field]
    print(f"{field}: {mean:.2f}, 95% CI {lo:.2f} to {hi:.2f}")
estimate,lo,hi=d["ksq_lung_mean_high_minus_placebo"]
threshold=d["ksq_lung_between_group_threshold"]
assert 0<lo<threshold<estimate<hi
se=(hi-lo)/(2*1.96)
p=erfc((estimate-threshold)/(se*sqrt(2)))/2
print(f"KSQ-Lung mean: {estimate:.2f}, 95% CI {lo:.2f} to {hi:.2f}; published meaningful threshold {threshold:.1f}")
print(f"Approximate nominal one-sided P against that threshold (normal approximation): {p:.3f}")
