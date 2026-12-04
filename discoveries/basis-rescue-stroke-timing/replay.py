"""Count-only reconstruction from the 2024 BASIS trial. No participant data."""
from fractions import Fraction as F
from itertools import product
from math import floor

# 2024 JAMA Table 2 and Results §§ Primary Outcome and Post Hoc Analyses.
N_MED, N_BAL = 252, 249
PRIMARY_MED, PRIMARY_BAL = 34, 11
LATE_REVASC_MED, LATE_REVASC_BAL = 21, 3
ANY_REVASC_MED = 24
LATE_STROKE_MED, LATE_STROKE_BAL = 19, 1
STROKE_INDICATIONS_MED = 10
HARD_MED_PCT, HARD_BAL_PCT = F(91,10), F(36,10)

def count_ceiling(n, percentage):
    # One-decimal reported percent. Same upper bound under crude risk or
    # product-limit cumulative risk without delayed entry or competing-risk models.
    return floor(n * (percentage+F(1,20))/100)

cap_h=count_ceiling(N_MED,HARD_MED_PCT)
possible=[]
for h, overlap in product(range(cap_h+1),range(LATE_REVASC_MED+1)):
    if h+LATE_REVASC_MED-overlap!=PRIMARY_MED:
        continue
    if not STROKE_INDICATIONS_MED<=overlap<=min(h,LATE_REVASC_MED):
        continue
    for stroke_overlap in range(LATE_STROKE_MED+1):
        if not STROKE_INDICATIONS_MED<=stroke_overlap<=min(overlap,LATE_STROKE_MED):
            continue
        if LATE_STROKE_MED-stroke_overlap>h-overlap:
            continue
        for early_only in range(ANY_REVASC_MED-LATE_REVASC_MED+1):
            if early_only>LATE_STROKE_MED-stroke_overlap:
                continue
            no_rescue=LATE_STROKE_MED-stroke_overlap-early_only
            possible.append((h,overlap,stroke_overlap,no_rescue))
assert sorted(set(possible))==[(23,10,10,j) for j in range(6,10)]
print("Feasible (hard endpoint, hard+later revasc, late stroke+later revasc, late stroke without any revasc):")
print(sorted(set(possible)))
print("Later control revascularization without hard outcome:",LATE_REVASC_MED-10)
print("Minimum difference after omitting all control revascularization cases:",
      float(100*(F(6,N_MED)-F(LATE_STROKE_BAL,N_BAL))),"percentage points")

hard_bal_counts = [h for h in range(8,count_ceiling(N_BAL,HARD_BAL_PCT)+1)
                  if 0<=h+LATE_REVASC_BAL-PRIMARY_BAL<=min(h,LATE_REVASC_BAL)]
proc_diff=[F(PRIMARY_MED-23,N_MED)-F(PRIMARY_BAL-h,N_BAL) for h in hard_bal_counts]
pr_diff=F(PRIMARY_MED,N_MED)-F(PRIMARY_BAL,N_BAL)
print("Allowable additional procedure-only share of the observed difference (%):",
      float(100*min(proc_diff)/pr_diff),float(100*max(proc_diff)/pr_diff))

# Independent small exhaustive sanity check of the Kaplan–Meier bound used above.
tested=0
for n in range(1,12):
    for kinds in product((0,1),repeat=n):
        survival=F(1)
        for i,event in enumerate(kinds):
            if event:
                survival*=F(n-i-1,n-i)
        assert 1-survival>=F(sum(kinds),n)
        tested+=1
print("Exact synthetic KM checks:",tested)
