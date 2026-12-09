"""Reconcile denominators and bound censoring from published aggregates."""
from fractions import Fraction as F

# MONALEESA-2 overall; MONALEESA-3 first line; MONALEESA-7 NSAI.
# Columns are ribociclib and control. Only definition-level eligibility.
trials=((334,334),(237,128),(248,247))
analysis=(819,709)
all_randomized=(1153,913)
restricted=tuple(map(sum,zip(*trials)))
assert restricted==analysis
# Reconstruct exclusions independently, via full cohorts and Tamoxifen
# subgroup counts rather than via differences from printed pooled counts.
m3=(484,242)
m3_other=tuple(m3[j]-trials[1][j] for j in range(2))
m7_tam=(87,90)
excluded=tuple(map(sum,zip(m3_other,m7_tam)))
assert tuple(analysis[j]+excluded[j] for j in range(2))==all_randomized
p=[F(a,b) for a,b in zip(analysis,all_randomized)]
print('Randomized within eligible strata:',restricted)
print('Outside target cohort:',excluded)
print('Fraction of all randomized in analysis (%):',*[round(float(100*x),4) for x in p])
print('Eligible population unexplained difference:',[a-b for a,b in zip(restricted,analysis)])

# Published Figure 1 caption: total qualifying events during observation
# and risk sets at each named time. Exits by t are observed events or
# censoring; observed event counts by t cannot exceed total event counts.
events=(287,249)
for t,risk in [(12,(460,336)),(24,(326,188))]:
 low=[max(0,n-y-d) for n,y,d in zip(analysis,risk,events)]
 assert all(0<=l<=a for l,a in zip(low,analysis))
 print(f'Censored by {t} mo at least (count):',low,
       'at least (%):',[round(100*l/n,4) for l,n in zip(low,analysis)])
print('Observed events over all follow-up (%; not a fixed-time risk):',
      [round(100*d/n,4) for d,n in zip(events,analysis)])
