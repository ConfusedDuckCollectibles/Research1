"""DANFLU-2 Table 2 and Figure 1; FLUNITY-HD abstract. Public aggregate counts only."""
from fractions import Fraction as F
from math import ceil
rows = {
    "Danish primary trial secondary endpoint": (3735,166218,3962,166220),
    "Danish below median age (all 65+)": (1299,83173,1359,83141),
    "Danish at or above median age": (2436,83045,2603,83079),
    "Pooled Denmark and Galicia": (4720,233311,5033,233009),
}
effects={}
for name, (h,nh,s,ns) in rows.items():
    # Estimate share of recipients experiencing at least one hospitalization, not the
    # difference in total admission counts. Sign positive favors the high dose.
    p,q=F(h,nh),F(s,ns)
    diff=q-p
    alt=F(s*nh-h*ns,nh*ns)
    assert diff==alt
    effects[name]=diff
    print(f"{name}: {float(diff)*100:.6f} points, NNV {float(1/diff):.2f}; "
          f"hypothetical "
          f"x 765M = {float(diff*765000000):,.0f}")
delta=effects["Danish primary trial secondary endpoint"]
print("Published projection arithmetic using NNV 732:", round(F(765000000,732)))
print("Doses required for 1 million at unchanged exact trial effect:", ceil(1000000/delta))
print("Required share of 765 million:", round(100*float(1000000/delta/765000000), 3))
print("Conditional 2023 survey all-dose scenario:", round(679000000*delta))
print("Conditional 2023 survey all-dose scenario using pooled effect:",round(679000000*effects["Pooled Denmark and Galicia"]))
n=F(765000000,1)
for share in [F(1,4),F(1,2),F(3,4),F(1,1)]:
    print(f"Hypothetical eligible standard-dose share {share}: {round(n*share*delta):,}")
assert tuple(sum(rows[k][j] for k in ("Danish below median age (all 65+)","Danish at or above median age")) for j in range(4))==rows["Danish primary trial secondary endpoint"]
assert F(765000000,732) > 1000000 > delta*679000000
