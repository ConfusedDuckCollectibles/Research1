#!/usr/bin/env python3
"""Reconcile published NHS-Galleri aggregate margins. No participant data."""
import argparse
from math import exp, log, sqrt
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

N = (71122, 71128)
ENDPOINT = {
    "12 cancers": {"III/IV": (706, 688), "IV": (342, 397)},
    "all routinely staged": {"III/IV": (1266, 1208), "IV": (503, 563)},
}
EMERGENCY = {
    "12 cancers": {"any": (135, 188), "III/IV": (81, 141), "IV": (55, 108)},
    "all cancers": {"any": (225, 286), "III/IV": (106, 175), "IV": (68, 131)},
}
HIGHEST_REPORTED_STAGE = {"III/IV": (701, 681), "IV": (341, 394)}

def verify_sources(xml, poster):
    root = ET.parse(xml)
    tab = root.find(".//table-wrap[@id='T2']")
    assert tab is not None
    rows = [[re.sub(r"\s+", " ", "".join(c.itertext()).strip()) for c in tr]
            for tr in tab.findall(".//tr")]
    for label, n in [("Stage III/IV", "III/IV"), ("Stage IV", "IV")]:
        row = next(row for row in rows if row and row[0].startswith("Participants with " + label[0].lower()+label[1:] + " cancer"))
        counts = [int(re.search(r"\d[\d,]*", x)[0].replace(",", "")) for x in row[1:]]
        assert tuple(counts[:2]) == ENDPOINT["12 cancers"][n], row
        assert tuple(counts[-2:]) == ENDPOINT["all routinely staged"][n], row
    body = " ".join("".join(p.itertext()) for p in root.findall(".//body//p"))
    assert re.search(r"360.{0,70}287.{0,120}341 vs 394", body), "Check highest-stage descriptive counts"
    assert "225 vs 286" in body, "Check full-cohort emergency totals"
    page = subprocess.check_output(["pdftotext", "-layout", str(poster), "-"], text=True)
    for label, n in [("All stages", "any"), ("Stage III/IV", "III/IV"), ("Stage IV", "IV")]:
        lines = re.findall(label + r"[ \t]+(\d+)[ \t]+(\d+)[ \t]+\d+\.\d+%[ \t]+(\d+)[ \t]+(\d+)[ \t]+\d+\.\d+%", page)
        target = EMERGENCY["12 cancers"][n] + EMERGENCY["all cancers"][n]
        assert any(tuple(map(int, x)) == target for x in lines), (label, lines)
    print("Verified both public source documents.")

def subtract(a, b):
    return tuple(x-y for x, y in zip(a,b))

def join(endpoint, emergency, overlap):
    return tuple(x+y-z for x, y, z in zip(endpoint, emergency, overlap))

def fmt(label, xy):
    x, y = xy
    rate = 1e4 * (x/N[0]-y/N[1])
    rr = (x/N[0])/(y/N[1])
    s = sqrt(1/x+1/y-1/N[0]-1/N[1])
    interval = (rr*exp(-1.96*s), rr*exp(1.96*s))
    print(f"{label:<30} {x:>4} {y:>4} {x-y:>+4}  {rate:>+7.2f}  {rr:.3f} [{interval[0]:.3f}, {interval[1]:.3f}]")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", nargs=2, type=Path, metavar=("PMC_XML", "EDCC_POSTER_PDF"))
    args = ap.parse_args()
    if args.verify:
        verify_sources(*args.verify)
    print("Endpoint                        test control  diff /10,000  count RR [nominal 95% CI]")
    for endpoint, ep in [("12 cancers", "12 cancers"), ("all routinely staged", "all cancers")]:
        overall, emerg = ENDPOINT[endpoint], EMERGENCY[ep]
        print(f"\n{endpoint}; emergency poster basket = {ep}")
        for s in ("IV", "III/IV"):
            fmt(s+" total", overall[s])
            fmt(s+" emergency", emerg[s])
            fmt(s+" remainder (aligned)", subtract(overall[s], emerg[s]))
        fmt("Emergency total", emerg["any"])
        fmt("Emergency not at stage IV", subtract(emerg["any"], emerg["IV"]))
        fmt("IV or emergency (aligned)", join(overall["IV"],emerg["any"],emerg["IV"]))
    print("\nAlternative 12-cancer highest-stage descriptive margins (sensitivity)")
    fmt("IV remainder (aligned)", subtract(HIGHEST_REPORTED_STAGE["IV"],EMERGENCY["12 cancers"]["IV"]))
    fmt("III/IV remainder (aligned)", subtract(HIGHEST_REPORTED_STAGE["III/IV"],EMERGENCY["12 cancers"]["III/IV"]))
    print("\nFewer emergency-stage-IV events by 53; fewer stage-IV events by 55 (first eligible) or 53 (highest stage).")
    print("With a net differential crosswalk error of at most 5 or 10 events, the 12-cancer stage-IV remainder gap lies in [-7,+3] or [-12,+8].")
    print("These are accounting sensitivities, not estimates of linkage error or causal effects within diagnosis routes.")

if __name__ == "__main__":
    main()
