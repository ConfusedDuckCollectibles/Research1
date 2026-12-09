from fractions import Fraction as F
from itertools import product
from json import loads
from math import exp, log, sqrt
from pathlib import Path

a,b = loads(Path(__file__).with_name("aggregates.json").read_text()).values()
for r in (a,b):
    assert r["randomized"]-sum(r[x] for x in
      ("no_transplant","early_nephrectomy","withdrew","no_clearance_test"))==r["mitt"]
    assert sum(r[x] for x in ("valid_clearance","invalid_clearance","death_3m","dialysis_3m"))==r["mitt"]
    assert r["valid_clearance"]+r["dialysis_3m"]==r["secondary_observed"]

def pp(x): return f"{100*float(x):+.3f} pp"
def bound(label, aa,bb):
    x,n,u=aa; y,m,v=bb
    assert 0<=u<=n-x and 0<=v<=m-y
    lo,hi=F(x,n)-F(y+v,m),F(x+u,n)-F(y,m)
    values=[F(x+i,n)-F(y+j,m) for i,j in product(range(u+1),range(v+1))]
    assert lo==min(values) and hi==max(values)
    print(f"{label}: {x}/{n} vs {y}/{m}; unclassified {u}/{v}; RD {pp(lo)} to {pp(hi)}")

x,n=a["secondary_event"],a["secondary_observed"]
y,m=b["secondary_event"],b["secondary_observed"]
rr=F(x*m,y*n)
se=sqrt(1/x-1/n+1/y-1/m)
ci=[exp(log(rr)+s*1.96*se) for s in (-1,1)]
print(f"Observed secondary outcome: {x}/{n} vs {y}/{m}; RD {pp(F(x,n)-F(y,m))}; RR {float(rr):.4f}; approximate log-RR CI {ci[0]:.4f} to {ci[1]:.4f}")

# Setting aside deaths corresponds to the displayed endpoint's nondeath
# denominator. The alternative composite counts death as an adverse event.
def row(r, definition):
    x,n,y=r["secondary_event"],r["mitt"],r["secondary_observed"]
    if definition=="survival":
        return x,n-r["death_3m"],r["invalid_clearance"]
    if definition=="mitt":
        return x+r["death_3m"],n,r["invalid_clearance"]
    return (x+r["death_3m"]+r["early_nephrectomy"],
      r["randomized"]-r["no_transplant"],r["invalid_clearance"]+r["withdrew"]+r["no_clearance_test"])

for key,label in [
    ("survival","Among 3-month survivors in the paper's analysis set"),
    ("mitt","Death-inclusive outcome in the paper's analysis set"),
    ("transplant","Death or early graft loss added, all randomized transplant recipients")
]:
    bound(label,row(a,key),row(b,key))

# These are hypothetical unindexed clearance values, not patient records.
p,q=F("0.990778"),F("0.001218")
for c in (30,40,50,60):
    linear=(p-q)*c
    quadratic=p*c-q*c*c
    assert linear-quadratic==q*c*(c-1)
    print(f"Raw Cl={c}: as printed {float(linear):.4f}; standard {float(quadratic):.4f}; difference {float(linear-quadratic):.4f} mL/min")
linear_30=30/(p-q)
quadratic_30=(float(p)-sqrt(float(p*p-120*q)))/(2*float(q))
print(f"Illustrative 30 mL/min cutoff: raw Cl {float(linear_30):.4f} vs {quadratic_30:.4f} mL/min")
