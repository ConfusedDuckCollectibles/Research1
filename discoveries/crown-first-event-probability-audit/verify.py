"""Replay public aggregate arithmetic; no participant-level or inferred records."""
from fractions import Fraction as F
from itertools import product

def rounded_percent(s, step):
    center = F(s)/100
    half = F(step)/200
    return center-half, center+half

brain22 = rounded_percent("72.3", "0.1")
elsewhere22 = rounded_percent("37.0", "0.1")
joint_lower = brain22[0]+elsewhere22[0]
assert joint_lower == F(1092, 1000)
print("2022 minimum combined first-event percentage:", float(joint_lower*100))

# Optional matched-table diagnostic, not a replacement estimate.
n, pfs_events, still_at_risk_68, all_ic_events = 147,119,6,66
min_early_pfs_events = pfs_events-still_at_risk_68
smin = rounded_percent(7,1)[0]
reported_ic_min = rounded_percent(75,1)[0]
cap = 1-smin-F(min_early_pfs_events-all_ic_events,n)
competing_budget = int((1-smin-reported_ic_min)*n)
need = min_early_pfs_events-all_ic_events-competing_budget
assert cap == F(18089,29400) and need == 20
print("2026 ceiling under matched-event assumptions:", float(cap*100))
print("Minimum number of unmatched classifications/outcomes under that check:", need)

# Independent finite replay of individual Aalen–Johansen risk updates.
# A/B are competing first events, C is censoring. These are synthetic sequences.
def replay(orders):
    n=len(orders); risk=n; s=F(1); a=b=F(0); sb=sa=F(1)
    for outcome in orders:
        if outcome!='C':
            mass=s/risk
            assert mass>=F(1,n)
            s-=mass
            if outcome=='A':
                a+=mass; sa*=1-F(1,risk)
            else:
                b+=mass; sb*=1-F(1,risk)
        risk-=1
    assert s+a+b==1
    return a,b,1-sa,1-sb

for outcomes in product("ABC",repeat=8):
    replay(outcomes)
a,b,net_a,net_b=replay("ABBACCCC")
assert (a,b)==(F(1,4),F(1,4)) and net_a>=a and net_b>=b
a,b,net_a,net_b=replay("AB")
assert a+b==1 and net_a+net_b==F(3,2)
print("6,561 exact synthetic first-event replays passed.")
