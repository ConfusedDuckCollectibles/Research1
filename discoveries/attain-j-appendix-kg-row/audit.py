#!/usr/bin/env python3
"""ATTAIN-J cross-table arithmetic; optional validation against public sources."""
import argparse
from decimal import Decimal as D
import json
from pathlib import Path
import re
import subprocess

parser=argparse.ArgumentParser()
parser.add_argument("--appendix",help="Publisher supplementary Appendix 2 PDF")
parser.add_argument("--article",help="Main article PDF, with the printed p. 9 as PDF page 9")
parser.add_argument("--registry",help="ClinicalTrials.gov API response JSON")
args=parser.parse_args()
d=json.loads(Path(__file__).with_name("inputs.json").read_text())
app=list(map(lambda x:tuple(map(D,x)),d["appendix_s2_bodyweight_kg_arm_estimate_ci"]))
main=list(map(lambda x:tuple(map(D,x)),d["main_table2_iwqol_arm_estimate_ci"]))
contr=list(map(D,d["appendix_s2_bodyweight_kg_vs_placebo"]))
reported_phys=list(map(D,d["main_table2_iwqol_vs_placebo"]))
number=re.compile(r"[-−–]?\d+[·.]\d+")
def n(s):
    return [D(x.translate(str.maketrans("−–·","--."))) for x in number.findall(s)]
def pdf(s,start,end,a,b):
    raw=subprocess.check_output(["pdftotext","-raw","-f",str(start),"-l",str(end),s,"-"],text=True)
    return raw.split(a,1)[1].split(b,1)[0]
if args.appendix:
    raw=pdf(args.appendix,10,10,"Change in bodyweight, kg","Percent change in bodyweight")
    z=n(raw)
    assert z[:12]==[v for row in app for v in row]
    assert z[12:24:4]==contr
    raw=pdf(args.appendix,10,10,"Percent change in bodyweight in non-T2D","Change in BMI")
    assert n(raw)[0:12:3]==list(map(D,d["non_diabetic_hypothetical_efficacy_percent_change"]))
if args.article:
    raw=pdf(args.article,9,9,"CT physical function\ncomposite score","Data in parentheses")
    assert n(raw)[:12]==[v for row in main for v in row]
    assert n(raw)[12:24:4]==reported_phys
if args.registry:
    r=json.loads(Path(args.registry).read_text())
    m=r["protocolSection"]["identificationModule"]
    assert m["nctId"]=="NCT05931380"
    u=r["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
    x=next(z for z in u if z["title"]=="Percent Change From Baseline in Body Weight at Week 72")
    assert [D(q["value"]) for q in x["classes"][0]["categories"][0]["measurements"]]==list(map(D,d["registry_primary_treatment_regimen_percent_change"]))

assert app==main
print("Exact arm estimates and confidence limits duplicated:",sum(len(t) for t in app),"numbers in",len(app),"cells")
for dose,row,c,p in zip(d["groups"][1:],app[1:],contr,reported_phys):
    diff=row[0]-app[0][0]
    assert diff==p and diff>0>c
    # Two arm means and a contrast, each rounded to nearest tenth: total tolerance 0.15.
    mindisagree=abs(diff-c)-D("0.15")
    assert mindisagree>0
    print(f"{dose}: appendix arms imply {diff:+.1f}; printed kg contrast {c:+.1f}; minimum discrepancy with rounding {mindisagree:.2f}")

reg=list(map(D,d["registry_primary_treatment_regimen_percent_change"]))
assert [x.quantize(D(".1")) for x in reg]==list(map(D,d["full_trial_treatment_regimen_percent_change"]))
print("Primary percent change agrees with registry to displayed precision.")
for k in ["full_trial_treatment_regimen_percent_change","full_trial_hypothetical_efficacy_percent_change","non_diabetic_hypothetical_efficacy_percent_change"]:
    _,_,v12,v36=map(D,d[k])
    print(f"{k}: 36 mg minus 12 mg = {v36-v12:+.1f} pp (descriptive only)")
p,q=d["randomized"][2:]
a,b=d["stopped_study_treatment"][2:]
x,y=d["high_dose_stopped_with_observed_week72"],d["high_dose_stopped_with_imputed_week72"]
assert x+y==b
print(f"Stopped assigned treatment at 12/36 mg: {a}/{p}, {b}/{q}; difference {(D(b)/q-D(a)/p)*100:+.2f} pp.")
print(f"Among high-dose discontinuers: {x} had measured week-72 outcomes and {y} were imputed.")
