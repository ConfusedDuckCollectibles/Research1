"""Verify the CHAP trial risk comparison from its public registry record."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
from urllib.request import urlopen

URL = "https://clinicaltrials.gov/api/v2/studies/NCT02299414"
p = argparse.ArgumentParser()
p.add_argument("registry", nargs="?", type=Path)
args = p.parse_args()
if args.registry:
    data = json.loads(args.registry.read_bytes())
else:
    with urlopen(URL, timeout=30) as src:
        data = json.load(src)
assert data["protocolSection"]["identificationModule"]["nctId"] == "NCT02299414"
results = data["resultsSection"]
outcomes = results["outcomeMeasuresModule"]["outcomeMeasures"]
primary = next(o for o in outcomes if o["title"] == "Composite Adverse Perinatal Outcome")
g = {x["id"]: x["title"] for x in primary["groups"]}
treated = next(i for i, name in g.items() if name.startswith("Anti-hypertensive Therapy"))
control = next(i for i, name in g.items() if name.startswith("No Anti-hypertensive"))
keys = (treated, control)

def pairs(items):
    d = {x["groupId"]: int(x["value"]) for x in items}
    return tuple(d[i] for i in keys)

counts = {}
for row in primary["classes"]:
    counts[row["title"]] = pairs(row["categories"][0]["measurements"])
nt, nc = pairs(primary["denoms"][0]["counts"])
a, b = counts["Composite Primary Outcome"]
assert (a, nt, b, nc) == (353, 1170, 427, 1155)

# Registry arm totals are present in multiple secondary outcomes.
nr_t, nr_c = pairs(next(x for x in outcomes if x["title"] == "Severe Hypertension")["denoms"][0]["counts"])
assert (nr_t, nr_c) == (1208, 1200)
risk_t, risk_c = F(a,nt), F(b,nc)
rr = risk_t/risk_c
absolute = risk_c-risk_t
relative = 1-rr
delta_lo = F(b,nr_c) - F(a+nr_t-nt,nr_t)
delta_hi = F(b+nr_c-nc,nr_c) - F(a,nr_t)
assert delta_lo > 0 and delta_hi < F(18,100)
assert round(100*float(absolute), 2) == 6.80
assert round(100*float(relative), 2) == 18.39
print(f"Recorded composite risks: {100*float(risk_t):.4f}% vs {100*float(risk_c):.4f}%")
print(f"Absolute: {100*float(absolute):.4f} percentage points")
print(f"Relative: {100*float(relative):.4f}% reduction (raw RR {float(rr):.6f})")
print(f"All completions: {100*float(delta_lo):.4f} to {100*float(delta_hi):.4f} points")
print(f"Implied NNT: {float(1/absolute):.3f} from observed rates vs {1/.18:.3f} if 18 points")
