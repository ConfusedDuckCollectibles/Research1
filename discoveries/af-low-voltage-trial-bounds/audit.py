"""Finite sensitivity calculations from two published aggregate tables."""
import json
from itertools import product
from pathlib import Path
from fractions import Fraction as F

def diff(a,b):
    return F(*a)-F(*b)

def summarize(name, vals, scale=100):
    vals=[float(x*scale) for x in vals]
    print(f"{name}: {min(vals):+.2f} to {max(vals):+.2f}")

def main():
    data=json.loads(Path(__file__).with_name("inputs.json").read_text())
    coast=data["coast"]; ideal=data["ideal"]
    ce,cn=[coast["all"][1][i]-coast["detected"][1][i]-coast["not_detected"][1][i] for i in (0,1)]
    assert (ce,cn)==(5,11)
    print("COAST: controls unclassified on voltage, with documented recurrence:",cn,ce)
    print(f"  Overall unadjusted observed count difference: {float(100*diff(*coast['all'])):+.2f} pp")
    P=[]; M=[]; J=[]; crossover=[]
    for e,f in product(range(ce+1),range(cn-ce+1)):
        control_yes=(90+e,130+e+f)
        control_no=(51+ce-e,113+cn-e-f)
        assert control_yes[0]+control_no[0]==146
        assert control_yes[1]+control_no[1]==254
        hi=diff(coast["detected"][0],control_yes)
        lo=diff(coast["not_detected"][0],control_no)
        P.append(hi); M.append(lo); J.append(hi-lo)
        crossover.append(lo/(lo-hi))
    assert len(P)==42 and max(P)<0<min(M) and max(J)<0
    summarize("  LVA present recurrence difference (pp)",P)
    summarize("  LVA absent recurrence difference (pp)",M)
    summarize("  Present-minus-absent difference in risk differences (pp)",J)
    summarize("  Illustrative crossover (%) if mixing those fixed subgroup contrasts",crossover)

    # Stress-test label changes among the mapped patients as well.
    # For fixed totals, each arm contributes its own voltage gradient.
    # Distance to the control rectangle is the minimum edit count after
    # assigning all 11 previously missing labels freely.
    def envelope(events, nonevents, ev0, ev1, no0, no1, wantmax):
        best={}
        for yes_e in range(events+1):
            for yes_n in range(nonevents+1):
                yes=yes_e+yes_n
                no=events+nonevents-yes
                if not yes or not no:
                    continue
                cost=max(0,ev0-yes_e,yes_e-ev1)+max(0,no0-yes_n,yes_n-no1)
                g=F(yes_e,yes)-F(events-yes_e,no)
                prev=best.get(cost)
                if prev is None or (g>prev[0] if wantmax else g<prev[0]):
                    best[cost]=(g,yes_e,yes_n)
        return best
    a=envelope(124,127,68,68,70,70,True)
    b=envelope(146,108,90,95,40,46,False)
    d=min((i+j,i,j) for i,x in a.items() for j,y in b.items() if x[0]>=y[0])
    k,i,j=d
    print(f"  Minimum recorded map-label flips to erase crude interaction: {k} (example: {i} intervention, {j} control)")
    print("  Witness LVA-positive counts (events, nonevents):",a[i][1:],b[j][1:])
    print(f"  Witness crude interaction: {float(100*(a[i][0]-b[j][0])):+.2f} pp")

    # Stack arbitrary labels and recurrence for the three omitted randomized
    # patients too, as a separately labeled stress test.
    P=[]; M=[]; J=[]
    possibilities=list(product(range(2),range(2)))  # (detected LVA, recurrence)
    for e,f in product(range(ce+1),range(cn-ce+1)):
        base=[[list(coast["detected"][0]),[90+e,130+e+f]],
              [list(coast["not_detected"][0]),[51+ce-e,113+cn-e-f]]]
        for fills in product(possibilities,repeat=3):
            C=[[x[:] for x in stratum] for stratum in base]
            for j,(lva,rec) in enumerate(fills):
                s=0 if lva else 1; a=0 if j<2 else 1
                C[s][a][0]+=rec
                C[s][a][1]+=1
            assert [sum(C[s][a][1] for s in (0,1)) for a in (0,1)]==coast["randomized"]
            hi,lo=[diff(*row) for row in C]
            P.append(hi); M.append(lo); J.append(hi-lo)
    assert len(J)==42*4**3 and max(P)<0<min(M) and max(J)<0
    summarize("  LVA present, including all randomized (pp)",P)
    summarize("  LVA absent, including all randomized (pp)",M)
    summarize("  Interaction, including all randomized (pp)",J)

    print("IDEAL: observational definitions applied to randomized arms")
    n=ideal["randomized"]
    s=ideal["one_drug_free"]
    a=ideal["serious_adverse_event"]
    target=ideal["one_or_two_drug_free"]
    print(f"  One-procedure drug-free success advantage: {float(100*diff(*zip(s,n))):+.2f} pp")
    print(f"  Up-to-two procedure drug-free advantage: {float(100*diff(*zip(target,n))):+.2f} pp")
    print("  Extra successes from the broader definition:",[b-x for x,b in zip(s,target)])
    combos=[range(max(0,s1+a1-n1),min(s1,a1)+1) for s1,a1,n1 in zip(s,a,n)]
    diffs=[diff((s[0]-i,n[0]),(s[1]-j,n[1])) for i,j in product(*combos)]
    assert min(diffs)==diff((s[0]-a[0],n[0]),(s[1],n[1]))
    summarize("  One procedure plus drug-free success and no serious adverse event (pp)",diffs)
    m=ideal["primary_outcome_missing"]
    ps=[diff((target[0]+i,n[0]),(target[1]+j,n[1])) for i,j in product(range(m[0]+1),range(m[1]+1))]
    summarize("  Up-to-two, completing the missing successes/outcomes (pp)",ps)

if __name__=="__main__":
    main()
