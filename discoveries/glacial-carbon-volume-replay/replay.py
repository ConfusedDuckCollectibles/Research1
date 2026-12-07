from csv import DictReader
from pathlib import Path
from math import hypot
from collections import defaultdict
from fractions import Fraction as F

with Path(__file__).with_name("table3_values.csv").open() as f:
    rows=list(DictReader(f))
groups=defaultdict(list)
for r in rows:
    for name in ("top","depth","bottom","area_million_km2"):
        r[name]=int(r[name])
    groups[r["region"]].append(r)

def methods_edges(depths):
    centers=[F(a+b,2) for a,b in zip(depths,depths[1:])]
    return [2*depths[0]-centers[0],*centers,2*depths[-1]-centers[-1]]

odd=[]
for region, rs in groups.items():
    rs.sort(key=lambda r:r["depth"])
    edges=methods_edges([r["depth"] for r in rs])
    for r,lower,upper in zip(rs,edges,edges[1:]):
        if (r["top"],r["bottom"])!=(lower,upper):
            odd.append((r["core"],r["top"],r["bottom"],lower,upper))
        assert lower<r["depth"]<upper
assert odd==[("VM28-122",605,1595,900,2700)]
vm=next(r for r in rows if r["core"]=="VM28-122")
assert not vm["top"]<=vm["depth"]<=vm["bottom"]
assert (vm["top"],vm["bottom"])==next((r["top"],r["bottom"]) for r in rows if r["core"]=="U1542")
scale=F(2700-900,1595-605)
assert scale==F(20,11)
printed=(F("25.12"),F("66.26"),F("52.95"))
printederr=(11.75,18.65,11.88)
dic=(F("-16.41"),F("-51.92"),F("-10.05"))
dicerr=(F("7.28"),F("7.76"),F("4.60"))
print("Stage | printed total | sum rounded rows | volume-corrected total | same-RSS volume-corrected uncertainty (GtC)")
for i,old,old_err,x,s in zip(range(1,4),printed,printederr,dic,dicerr):
    k=f"e{i}"
    ys=[F(r[k]) for r in rows if r[k]]
    errs=[float(r[k+"err"]) for r in rows if r[k+"err"]]
    y,e=F(vm[k]),F(vm[k+"err"])
    # Independent check: Table 2 concentration times printed envelope volume.
    # Six digits below express 20e6 km², water density 1000 kg/m³,
    # micromoles to moles, 12 g/mol and grams to Gt.
    conv=F(12,10**6)*vm["area_million_km2"]*(vm["bottom"]-vm["top"])
    assert abs(x*conv-y)<F("0.01") and abs(s*conv-e)<F("0.03")
    assert abs(sum(ys)-old)<=F("0.03") and abs(hypot(*errs)-old_err)<0.02
    # Use full printed total plus the correction to the single rounded row.
    adj=old+(scale-1)*y
    # Separate estimates based only on Table 2 and rounded Table 3 must agree closely.
    alt=old+(scale-1)*x*conv
    adj_err=hypot(*[v for r,v in zip([r for r in rows if r[k]],errs) if r is not vm],float(e*scale))
    assert abs(adj-alt)<F("0.01")
    print(i, f"{float(old):.2f}", f"{float(sum(ys)):.2f}", f"{float(adj):.2f}", f"{adj_err:.2f}")
    if i==2:
        print("MIS 4 share of approximately 106 GtC:",f"{100*float(old)/106:.2f}% -> {100*float(adj)/106:.2f}%")
