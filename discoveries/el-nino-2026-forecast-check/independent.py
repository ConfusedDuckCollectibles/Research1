"""Decimal cross-check for the primary as-of-date quantities."""
from collections import defaultdict
from decimal import Decimal as D
from datetime import date
from pathlib import Path
def tokens(path):
    return [l.split() for l in Path(path).read_text().splitlines()]
m={(int(l[0]),int(l[1])):D(l[-1]) for l in tokens("monthly.txt") if len(l)==10 and l[0].isdigit()}
assert round(sum(m[2026,k] for k in (9,10,11))/3,2)==D("3.10") # rounded published anomalies
clim=defaultdict(list)
raw={}
for l in tokens("ersst.txt"):
    if len(l)==13 and l[0].isdigit():
        for i,a in enumerate(l[1:],1):
            v=D(a);y=int(l[0])
            if 1991<=y<=2020:clim[i].append(v)
            if y==2026:raw[i]=v
val=(sum(raw[i] for i in (9,10,11))-sum(sum(clim[i])/30 for i in (9,10,11)))/3
assert val.quantize(D(".001"))==D("2.642")
part=D(0)
for l in Path("era-global.csv").read_text().splitlines():
    if l.startswith("2026-") and int(l[5:7])<=10:
        dt,x,y,an,*_=l.split(",")
        day=date.fromisoformat(dt)
        nxt=date(day.year,day.month+1,1)
        a=D(an);assert abs(a-(D(x)-D(y)))<=D(".0001")
        part+=a*(nxt-day).days
goal=(D(".68")*365-part)/61
assert goal.quantize(D(".001"))==D(".849")
print("ERSSTv6 rebaselined SON",val,"Nov–Dec for annual +1.56",goal)
