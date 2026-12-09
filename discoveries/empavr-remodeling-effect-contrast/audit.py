#!/usr/bin/env python3
"""Replay approximate comparisons from rounded, published aggregate estimates."""
import itertools
import json
from math import erfc, hypot, sqrt
from pathlib import Path
from statistics import NormalDist

d = json.loads(Path(__file__).with_name("inputs.json").read_text())
z95 = NormalDist().inv_cdf(.975)
z90 = NormalDist().inv_cdf(.95)

def se(ci):
    return (ci[2] - ci[1]) / (2*z95)

def p_twosided(effect, sd):
    return erfc(abs(effect)/sd/sqrt(2))

mass = d["mass_reduction_g_m2"]
a = mass["EMPAVR"]
res = {}
for old in ("Empire_HF", "SUGAR_DM_HF"):
    b = mass[old]
    delta = a[0]-b[0]
    sd = hypot(se(a),se(b))
    lo,hi = delta-z95*sd,delta+z95*sd
    p=p_twosided(delta,sd)
    print(f"EMPAVR minus {old}: {delta:+.4f} [{lo:+.4f}, {hi:+.4f}], p={p:.6f}")
    assert lo < 0 < hi and p > .05
    res[old]=(delta,lo,hi,p)
assert mass["Empire_HF"][0] > a[2]
overlap = (max(x[1] for x in mass.values()), min(x[2] for x in mass.values()))
print(f"Overlap of reported marginal mass intervals, descriptive: {overlap}")
assert overlap == (.8,4.7)

point,lo,hi = d["KCCQ_12_score_points"]
margin=d["KCCQ_registry_meaningful_change_points"]
s=se((point,lo,hi))
lo90,hi90=point-z90*s,point+z90*s
p_tost=max(NormalDist().cdf((-margin-point)/s),NormalDist().cdf((point-margin)/s))
print(f"KCCQ approximate 90% interval: [{lo90:+.4f}, {hi90:+.4f}], symmetric post hoc TOST p={p_tost:.6f}")
assert lo < -margin < lo90 < 0 < hi90 < hi < margin
assert p_tost < .05

# Vary every displayed interval endpoint and point estimate by one half unit
# of its last reported decimal; this is not a missing-outcome analysis.
p_bounds=[]
for e,el,eh,b,bl,bh in itertools.product(*[(a[0]-.005,a[0]+.005),(a[1]-.005,a[1]+.005),(a[2]-.005,a[2]+.005),(8.95,9.05),(.75,.85),(17.15,17.25)]):
    p_bounds.append(p_twosided(e-b,hypot(se((e,el,eh)),se((b,bl,bh)))))
print(f"Empire comparison p under display rounding: {min(p_bounds):.6f} to {max(p_bounds):.6f}")
assert min(p_bounds) > .05
ptost=[]
for e,el,eh in itertools.product((point-.005,point+.005),(lo-.005,lo+.005),(hi-.005,hi+.005)):
    s=se((e,el,eh))
    ptost.append(max(NormalDist().cdf((-margin-e)/s),NormalDist().cdf((e-margin)/s)))
print(f"KCCQ symmetric post hoc TOST p under display rounding: {min(ptost):.6f} to {max(ptost):.6f}")
assert max(ptost) < .05
ref = d["EMPAVR_design_proportional_value"]*d["EMPAVR_descriptive_placebo_reduction_g_m2"]
print(f"Illustrative 30% of observed placebo mass regression: {ref:.2f} g/m² (not a tested ratio)")
assert a[1] < ref < a[2]
n=d["EMPAVR_randomized"]; m=n-d["EMPAVR_evaluable_CT"]
print(f"Missing evaluable primary CT: {m}/{n} = {m/n:.3%}")
