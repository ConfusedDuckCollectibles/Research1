"""Count-only bounds for the PREDICOP binary outcomes, using exact arithmetic."""
from dataclasses import dataclass
from fractions import Fraction as F
import math

@dataclass(frozen=True)
class Arm:
    total: int
    observed: int
    success: int
    @property
    def missing(self):
        return self.total-self.observed
    @property
    def observed_rate(self):
        return F(self.success,self.observed)
    def complete_fraction(self,q):
        return (self.success+self.missing*q)/self.total

# Figure 1 and results (not model-adjusted percentages).
cases=[
    ("composite, 644-person analysis set", Arm(321,270,164), Arm(323,208,95)),
    ("composite, 699 originally randomized", Arm(360,270,164), Arm(339,208,95)),
    ("any weight loss, baseline BMI at least 25", Arm(202,165,117), Arm(177,112,48)),
]
def pct(x):
    return f"{float(x)*100:.3f}"

def describe(label, t,c):
    def diff(qt,qc):
        return t.complete_fraction(qt)-c.complete_fraction(qc)
    low,hi=diff(0,1),diff(1,0)
    same=(diff(0,0),diff(1,1))
    # At equality, required control outcomes if treatment's remainder
    # has either zero successes or the measured-arm success rate.
    req=lambda qi:(c.total*t.complete_fraction(qi)-c.success)/c.missing
    # Exact enumeration of all assignments summarized by missing success counts.
    pairs=[(F(y,c.missing)-F(x,t.missing),x,y)
           for x in range(t.missing+1) for y in range(c.missing+1)
           if diff(F(x,t.missing),F(y,c.missing))<=0]
    assert low<0<hi and min(same)>0 and pairs
    gap,x,y=min(pairs)
    x_limit=max(i for i in range(t.missing+1) if diff(F(i,t.missing),1)<=0)
    for qi in (F(0),t.observed_rate):
        assert diff(qi,req(qi))==0
    min_count=math.ceil(c.missing*req(t.observed_rate))
    print(label)
    print(f"counts: treatment {t.success}/{t.observed}/{t.total}; control {c.success}/{c.observed}/{c.total}")
    print("observed-only difference, pp:",pct(t.observed_rate-c.observed_rate))
    print("arbitrary missing assignments, pp:",pct(low),"to",pct(hi))
    print("common missing success rate, pp:",pct(min(same)),"to",pct(max(same)))
    print("control missing success needed if no intervention missing successes, %:",pct(req(0)))
    print("control missing success needed if intervention missing mirrors observed, %:",
          pct(req(t.observed_rate)),f"(at least {min_count}/{c.missing})")
    print("smallest integer-assignment gap in missing success rates at null/reversal, pp:",
          pct(gap),f"({x}/{t.missing} intervention, {y}/{c.missing} control)")
    print("maximum intervention missing successes under null/reversal if all missing controls succeed:",
          f"{x_limit}/{t.missing}")
    print()

for args in cases:
    describe(*args)
