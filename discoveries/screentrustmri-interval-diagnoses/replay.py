#!/usr/bin/env python3
"""Re-extract selected aggregate counts and replay the endpoint audit."""
import hashlib
import math
import pathlib
import re
import subprocess
import sys
import tempfile
import urllib.request
import xml.etree.ElementTree as ET
from fractions import Fraction

SOURCES = {
    "appendix.pdf": ("https://ars.els-cdn.com/content/image/1-s2.0-S0140673626017289-mmc2.pdf",
                     "7c32c7d4816c6717341dce5946f73926605a676e1338ea879de469c95a913554"),
    "baseline.xml": ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=11405258&retmode=xml",
                     "d654b829d3c8a9c45300e404d8b731e567f76736dfab5df3c4e9d3338110bb92"),
}

def from_line(text, pattern, groups):
    hits = re.findall(pattern, text, re.M)
    assert len(hits) == 1, (pattern, hits)
    if groups == 1:
        return int(hits[0])
    return tuple(map(int, hits[0]))

def parse(directory):
    for name, (url, digest) in SOURCES.items():
        path = directory / name
        if not path.exists():
            req = urllib.request.Request(url, headers={"User-Agent": "Research1 aggregate audit"})
            with urllib.request.urlopen(req, timeout=60) as response:
                path.write_bytes(response.read())
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, (name, "source changed")
    txt = subprocess.check_output(["pdftotext", "-layout", directory / "appendix.pdf", "-"]).decode()
    # Slice on actual table headers, not occurrences in the contents.
    s2 = txt[txt.rindex("Table S2. Screening"):txt.rindex("Table S3. Characteristics")]
    s4 = txt[txt.rindex("Table S4. Primary"):txt.rindex("Table S5. Baseline")]
    base = r"^\s*{}\s+(\d+)\b"
    n, recall, at_index, fp0, later, tn = (
        from_line(s2, base.format(s), 1) for s in [
            "All", r"BI-RADS 3-5 \(recalled\)", "MRI-detected cancer",
            "Recalled without cancer diagnosed", "Cancers detected within 27-months follow up",
            "Not recalled without cancer diagnosed",
        ])
    row = r"^\s*{}\s+(\d+)\*?\s+(\d+)\s+[\d.]+\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s"
    mri = from_line(s4, row.format("Randomized: MRI"), 6)
    control = from_line(s4, row.format("Randomized to: No MRI"), 6)
    orig = ET.parse(directory / "baseline.xml").getroot()
    rows = [["".join(cell.itertext()).strip() for cell in r] for r in orig.findall(".//table-wrap[@id='Tab4']//tr")]
    nodes = [int(r[1].split()[0]) for r in rows if len(r) > 1 and r[0] == "Metastasis"]
    assert nodes == [2, 3]
    return (n, recall, at_index, fp0, later, tn), mri, control, nodes[-1]

def interval(x, n):
    z = 1.959963984540054
    p = x / n
    center = (x + z*z/2)/(n+z*z)
    delta = z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return center-delta, center+delta

def compare(x, n, y, m):
    p, q = x/n, y/m
    l1, u1 = interval(x,n)
    l2, u2 = interval(y,m)
    d = p-q
    ll = d-math.hypot(p-l1,u2-q)
    uu = d+math.hypot(u1-p,q-l2)
    return f"{x}/{n} vs {y}/{m}: {1000*d:+.3f} per 1000 (Newcombe 95% {1000*ll:+.3f}, {1000*uu:+.3f})"

def calc(data):
    (n,r,e,f,d,t), (nm,cm,im,lm,sm,um), (nc,cc,ic,lc,sc,uc), nodes = data
    nm_all = nm+e
    assert n == 559 and r == e+f and d == cm-1
    print("27-month primary as published:", compare(um,nm,uc,nc))
    print("Primary-defined events, full denominators:", compare(um,nm_all,uc,nc))
    print("Interval diagnoses, full denominators:", compare(im,nm_all,ic,nc))
    print("Composite events outside interval:", um-im, "vs", uc-ic)
    print("Interval share of event-count difference:", Fraction(ic-im,uc-um))
    print("Cancer diagnoses, excluding index detections:", compare(cm,nm,cc,nc))
    print("Cancer diagnoses, including index detections:", compare(cm+e,nm_all,cc,nc))
    x = t-(n-r-d)
    assert 0 <= x <= d
    rows = (e+x,f-x,d-x,t)
    assert sum(rows)==n and rows[0]+rows[1]==r and rows[0]+rows[2]==e+d
    print("S2 printed groups total:", e+f+d+t)
    print("Recalled during MRI, later diagnosis, implied if TN is correct:", x)
    print("Conditional consistent recall-by-follow-up matrix, TP FP FN TN:", *rows)
    tp,fp,fn,tn = rows
    print(f"Conditional 27-month recall sensitivity {tp/(tp+fn):.4f}, specificity {tn/(tn+fp):.4f}, PPV {tp/(tp+fp):.4f}, NPV {tn/(tn+fn):.4f}")
    assert lm==0 and sm==1
    print(f"Non-interval-severity definition (size or nodes): baseline-excluded MRI {sm}, control [{max(lc,sc)}, {lc+sc}]")
    for k in [nodes,8,9,10,11,13,14]:
        print(f"  +{k:2} index size/node cases: MRI {(sm+k)/nm_all*1000:.3f}/1000; control {1000*max(lc,sc)/nc:.3f}–{1000*(lc+sc)/nc:.3f}/1000")
    print("Observed-node sensitivity including at least 3 index node-positive MRI cases:",compare(sm+nodes,nm_all,sc,nc))

if __name__=="__main__":
    if len(sys.argv)>1:
        calc(parse(pathlib.Path(sys.argv[1])))
    else:
        with tempfile.TemporaryDirectory() as d:
            calc(parse(pathlib.Path(d)))
