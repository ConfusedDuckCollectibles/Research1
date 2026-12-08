"""Aggregate-only replay of TroFuse-005 Figures 3A, 3B and S5."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import erfc, exp, hypot, log, sqrt

# For each landmark: overall experimental, overall control,
# locally noncarcinosarcoma experimental, locally noncarcinosarcoma control.
# Each tuple is original group size, at risk, cumulative censored.
RISK = {
    6: [(386,330,1),(390,286,7),(359,313,1),(369,271,7)],
    10: [(386,231,44),(390,190,42),(359,221,44),(369,180,42)],
    12: [(386,166,88),(390,132,79),(359,164,86),(369,124,77)],
    26: [(386,0,229),(390,0,186),(359,0,226),(369,0,178)],
}

def local_rows(rows):
    out = []
    for all_, non in zip(rows[:2], rows[2:]):
        n,r,c = (a-b for a,b in zip(all_,non))
        out.append((n,r,c,n-r-c))
    return out

local = {t:local_rows(rows) for t,rows in RISK.items()}
for t, rows in local.items():
    print(t, rows)
assert [row[-1] for row in local[26]] == [24,13]
assert 24+13 == 37  # Published local subgroup total agrees.

def contrast(experimental, control):
    n1, _, c1, d1 = experimental
    n0, _, c0, d0 = control
    vals=[Q(a,n1)-Q(b,n0) for a,b in product(range(d1,d1+c1+1),range(d0,d0+c0+1))]
    assert (min(vals),max(vals))==(Q(d1,n1)-Q(d0+c0,n0),Q(d1+c1,n1)-Q(d0,n0))
    return min(vals),max(vals)

for t in (6,12):
    print('death RD percentage points',t,tuple(round(float(v)*100,5) for v in contrast(*local[t])))

def km_paths(n0, deaths, censorings, survival):
    """All possible relative event/censor orders inside the time interval."""
    for censor_at in combinations(range(deaths+censorings),censorings):
        n, s = n0, survival
        for i in range(deaths+censorings):
            if i not in censor_at:
                s *= Q(n-1,n)
            n -= 1
        yield s

treatment = list(km_paths(10,6,2,Q(10,27)))
control = list(km_paths(10,0,2,Q(10,21)))
assert (min(treatment),max(treatment))==(Q(5,54),Q(4,27))
assert set(control)=={Q(10,21)}
print('12m local KM survival %',(float(min(treatment))*100,float(max(treatment))*100),float(control[0])*100)

# Table S4: 23 concordant local-and-central cases, 25 local-only,
# five central-only. Pick balanced central allocation 14 per arm,
# with 12/11 agreeing and 2/3 central-only (all hypothetical).
for overlap_deaths_control in (7,9):
    central = []
    for n, deaths, overlaps, d_both, extras in [(27,23,12,8,2),
                                                (21,11,11,overlap_deaths_control,3)]:
        assert 0<=d_both<=overlaps and 0<=deaths-d_both<=n-overlaps
        assert 1<=extras  # one extra central-only death in the scenario
        central.append(Q(d_both+1, overlaps+extras))
    print('central-case witness',central,'experimental-minus-control',central[0]-central[1])

def ratio(a,b):
    h,l,u=a
    j,v,w=b
    se=hypot(log(u/l)/3.92, log(w/v)/3.92)
    theta=log(h/j)
    return exp(theta),exp(theta-1.96*se),exp(theta+1.96*se),erfc(abs(theta)/(sqrt(2)*se))

for label, a, b in [
    ('OS histology',(2.27,1.09,4.71),(.60,.48,.75)),
    ('PFS histology',(1.52,.80,2.90),(.55,.46,.66)),
    ('OS TROP2',(1.07,.72,1.60),(.58,.45,.74)),
    ('PFS TROP2',(.84,.60,1.20),(.54,.44,.65))
]:
    print(label,tuple(round(x,7) for x in ratio(a,b)))

# Illustrative sensitivity: control recovers none, one, or two unknown
# status deaths; all of the experimental unknowns are assigned alive.
treatment_lower=Q(23,27)
for c in (0,1,2):
    deficits=[x for x in range(22) if Q(11+c+x,21)>=treatment_lower]
    print('unobserved control deaths',c,'additional control deaths to reverse',min(deficits))
