#!/usr/bin/env python3
"""Reproduce aggregate bounds and a picture-derived week-19 comparison."""
import argparse
import itertools
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

p=argparse.ArgumentParser()
p.add_argument("--figure",help="Optional exact 520x635-pixel publisher Figure 4 JPEG")
x=p.parse_args()
d=json.loads(Path(__file__).with_name("data.json").read_text())
n=d["randomized_per_group"]
assert n==40
t=d["treatment_completed"]
mt=d["mitt"]
ret=d["week19_returners"]
assert sum(mt)==236 and sum(ret)==89 and sum(d["study_completed"])==216
print("Week-19 figure covers",sum(ret),"of",sum(mt),"mITT or",sum(ret),"of",6*n,"randomized in the six main arms.")
for group,k,a,c,b in zip(d["group"],ret,mt,t,d["week13_model_5pct_response_percent"]):
    assert k<=a<=n and c<=n
    print(f"{group}: week 19 drawn from {k}/{n} randomized ({100*k/n:.1f}%); completion+response cannot exceed {c}/{n} ({100*c/n:.1f}%); reported model response {b}%")
assert d["week13_model_5pct_response_n"][-1]==38 and mt[-1]==39
assert t[-1]==25 and n-t[-1]==15
assert d["study_completed"][-1]-t[-1]==10

a=d["fig4b_axes_y_pixels"]["zero"]
b=d["fig4b_axes_y_pixels"]["minus14"]
f=lambda y,z,w:-14*(y-z)/(w-z)
ymarkers=d["fig4b_week13_marker_y_pixels"]
if x.figure:
    from PIL import Image
    z=Path(x.figure)
    assert sha256(z.read_bytes()).hexdigest()==d["figure_sha256"]
    im=Image.open(z).convert("RGB")
    assert im.size==(520,635)
    for g,lo,hi in [(4,523,531),(5,545,553)]:
        # Read the colored marker at the published week-13 x coordinate.
        hits=[]
        for xx in (372,373):
            for y in range(lo,hi):
                r,gr,bl=im.getpixel((xx,y))
                isblue=(r<70 and gr>90 and bl-gr>20)
                ispurple=(r>65 and r-gr>8 and bl-r>25 and r<135)
                if (isblue if g==4 else ispurple):hits.append(y)
        assert hits and abs(sum(hits)/len(hits)-ymarkers[d["group"][g]])<=1.0
for i in (4,5):
    g=d["group"][i]
    yy=ymarkers[g]
    start=f(yy,a,b)
    end=float(d["week19_change_percent"][i])
    arr=[round((end+se)-f(yy+q,a+z,b+w),12)
         for se,q,z,w in itertools.product((-.05,.05),(-2,2),(-1,1),(-1,1))]
    assert min(arr)>0
    print(f"{g}: week 13 about {start:+.2f}%, week 19 {end:+.1f}%; change after stopping {end-start:+.2f} pp, digitization range {min(arr):+.2f} to {max(arr):+.2f}")
# A descriptive mixture at the scale of the graph, not inference from LS means.
p0=F(d["week19_change_percent"][0])
p6=F(d["week19_change_percent"][-1])
q=F(ret[0],n)
assert ret[-1]==ret[0]==12
obs_diff=p6-p0
missing_delta= -q*obs_diff/(1-q)
pop120=-q*p6/(1-q)
print(f"Illustrative 120 mg versus placebo mixture: break-even unrepresented contrast {float(missing_delta):+.4f} pp")
print(f"Illustrative 120 mg whole-arm baseline break-even: unrepresented participants change {float(pop120):+.4f}%")
