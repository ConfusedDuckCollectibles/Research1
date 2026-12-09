"""Aggregate-data sensitivity checks for Bakhsh et al., Table 2 and Figure 1."""
from fractions import Fraction as F

# Printed two-sided p-values for the three anthropometric entries
# the Table 2 footnote calls primary; manuscript methods identify BMI alone.
p=[F(".08"),F(".03"),F(".11")]
labels=["BMI relative to the 95th-percentile reference","relative weight","absolute weight"]
order=sorted(range(len(p)),key=p.__getitem__)
holm=[F(0)]*len(p)
for rank,j in enumerate(order):
    holm[j]=min(F(1),max([holm[order[rank-1]] if rank else F(0),(len(p)-rank)*p[j]]))
assert holm==[F(".16"),F(".09"),F(".16")]
for label,raw,adj in zip(labels,p,holm):
    print(f"{label}: nominal p={float(raw):.2f}; Holm p={float(adj):.2f}")
print("Holm interval for smallest p allowing two-decimal rounding: [0.075, 0.105)")

# Anchor the published late-minus-early percent-weight contrast.
# Replace model-expected values among only the missing cases by mean shifts.
gap=F("1.83")
early,late=F(11,48),F(9,46)
print(f"Weight missing fractions early/late: {float(early):.4f}, {float(late):.4f}")
def tipping(a,b):
    shift=gap/(a+b)
    assert gap-(a+b)*shift==0
    return float(shift)
for label,a,b in (("opposite shifts in both arms",early,late),
                  ("early arm alone",early,F(0)),("late arm alone",F(0),late),
                  ("opposite shifts among scheduling withdrawals alone",F(5,48),F(1,46))):
    print(f"Weight point-estimate tipping shift ({label}): {tipping(a,b):.3f} pp")
radius=2*(early+late)
print(f"Weight contrast range with missing-arm mean shifts bounded by ±2 pp: "
      f"{float(gap-radius):.3f} to {float(gap+radius):.3f} pp")
# Optional conservative range for the age-eligible BMI endpoint:
# 46/44 baseline outcomes, 71 follow-up outcomes, and at most 37
# measured individuals per arm at 24 weeks (Figure 1 and Table 2).
possible=[]
for e in range(38):
    l=71-e
    if 0<=l<=37:
        a,b=F(46-e,46),F(44-l,44)
        possible.append(F("1.84")/(a+b))
assert len(possible)==4
print(f"BMI point-estimate tipping shift across allowable arm observation splits: "
      f"{float(min(possible)):.3f} to {float(max(possible)):.3f} pp")
