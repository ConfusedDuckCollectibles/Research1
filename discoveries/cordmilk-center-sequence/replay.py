"""Aggregate-only arithmetic replay for CORDMILK eTables 3 and 4."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from sys import argv

# Columns: events and infants in UCM; events and infants in ECC;
# UCM used first; designated referral center. Same row order as eTable 3.
SITES = [
    (40,255,39,193,0,0), (60,395,90,483,0,0), (52,218,33,239,1,1),
    (22,144,27,171,0,0), (51,260,38,286,1,1), (27,282,32,284,1,0),
    (19,113,21,125,0,0),
]
# eTable 4, 2022 Q4 through 2025 Q3; first denominator as printed.
QUARTERS = [
    (6,51,20,127), (24,102,32,161), (11,72,23,128), (18,122,46,237),
    (35,198,40,227), (40,230,17,117), (31,198,23,166), (26,197,35,242),
    (25,149,23,181), (24,143,6,102), (16,119,12,73), (15,80,3,20),
]
TOTALS = (271,1667,280,1781)
DIGEST = "a577a344583decafe21b6531784397f243b047bcb0cc7234b2816dbecab9e132"

def total(rows):
    return tuple(map(sum,zip(*(r[:4] for r in rows))))

def diff(row):
    a,n,b,m=row[:4]
    return F(a,n)-F(b,m)

def standard(rows):
    return sum((n+m)*diff(r) for r in rows for _,n,_,m in [r[:4]]) / sum(r[1]+r[3] for r in rows)

def pp(x):
    return f"{float(x)*100:+.3f} pp"

if len(argv)>1:
    assert sha256(Path(argv[1]).read_bytes()).hexdigest()==DIGEST
assert total(SITES)==TOTALS
assert total(QUARTERS)==(271,1661,280,1781)
# 10.5% at one decimal, and the exact denominator needed to recover totals.
reconciles=[n for n in range(6,160)
            if F(1045,10000)<=F(6,n)<F(1055,10000)
            and n+1661-51==1667]
assert reconciles==[57]
q=[(6,reconciles[0],20,127),*QUARTERS[1:]]
print("eTable 3 totals:",total(SITES))
print("eTable 4 totals as printed:",total(QUARTERS),"one-cell reconciliation:",reconciles[0])
print("Crude; site standardization; quarter standardization (reconciled):",
      pp(diff(TOTALS)),pp(standard(SITES)),pp(standard(q)))
for i,label in ((4,"sequence"),(5,"referral")):
    for flag in (1,0):
        rows=[r for r in SITES if r[i]==flag]
        print(label,flag,total(rows),pp(diff(total(rows))),"site standardized",pp(standard(rows)))
first_U = total([r for r in SITES if r[4]])
first_E = total([r for r in SITES if not r[4]])
first = (first_U[0]+first_E[2],first_U[1]+first_E[3])
second = (first_U[2]+first_E[0],first_U[3]+first_E[1])
print("eTable 3 sequence-derived first and second phases:",first,second,
      "first minus second",pp(F(*first)-F(*second)))
assert (first_U[1],first_E[3])==(760,972)
printed=(768,980)
print("Table 1 minus sequence-derived first-phase denominators:",
      (printed[0]-first_U[1],printed[1]-first_E[3]))
# Illustrative minimum if the difference reflects only 16 movements from
# the second period into the first, with neither arm/outcome total changed.
moved=sum(printed)-first[1]
assert moved==16
print("Minimum first-minus-second gap under only those 16 movements:",
      pp(F(first[0],first[1]+moved)-F(second[0],second[1]-moved)))
print("Leave one center out (eTable 3 order), mixed arms standardized within each site:")
for i in range(len(SITES)):
    print(i+1,pp(standard(SITES[:i]+SITES[i+1:])))
