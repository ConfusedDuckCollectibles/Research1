"""Second check using descriptive registry names rather than fixed outcome indexes."""
from decimal import Decimal
from fractions import Fraction as F
import json,sys
j=json.load(open(sys.argv[1]))
all_rows=j["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
MRI=next(r for r in all_rows if "Volumetric Magnetic" in r["title"] and "(Overall Population)" in r["title"])
C=[r for r in all_rows if any(w in r["title"] for w in ("CDR-SB","ADCS-iADL")) and "(Overall Population)" in r["title"]]
assert len(C)==2
def lower_of(p):
    if "<" in p:return F(0)
    v=Decimal(p)
    return max(F(0),F(v)-F(10)**v.as_tuple().exponent/2)
def audit_conj(m,c):
    # Upper bound for each two-sided nominal p is 1/1000, irrespective of their correlation.
    assert m["pValue"]==c["pValue"]=="<0.001"
    assert F(48,1000)<F(1,20)
for row in C:
    q=next(h for h in row["analyses"] if h["groupIds"]==["OG001","OG002"])
    assert q["ciPctValue"]=="95" and q["ciNumSides"]=="TWO_SIDED"
    assert all((F(q[k])>0)==("CDR-SB" in row["title"]) for k in ["paramValue","ciLowerLimit","ciUpperLimit"])
    for target in ["Bilateral Hippocampus","Bilateral Whole Brain"]:
        p=next(h for h in MRI["analyses"] if h["groupIds"]==["OG001","OG002"] and target in [h.get("groupDescription"),h.get("nonInferiorityComment")])
        assert F(p["ciLowerLimit"])>0
        audit_conj(p,q)
for row in all_rows:
    if "Brain Tau Deposition" in row["title"]:
        ps=[lower_of(a["pValue"]) for a in row["analyses"]]
        assert len(ps)==10 and 10*min(ps)>F(1,20)
print("Four registry-specific sign conflicts pass the conservative family bound; neither PET family passes.")
