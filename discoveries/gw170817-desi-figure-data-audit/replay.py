#!/usr/bin/env python3
"""Compare released numerical rows with the vector geometry of published Figure 5."""
import csv
import hashlib
import io
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
import zipfile

PDF_SHA = "24838c55a2197e112d503dfd2fcb361f6250cb6e9e1028068dda9044bba7ba47"
ZIP_SHA = "94740ecfda93b2cb1249758ee88d7bd59a02990e38aadeec6ba4878ea704452b"
TABLE_CSV = "plot_data/H0_posterior_model_choices_data.csv"
BLUE = "rgb(0.392151%, 45.097351%, 69.802856%)"
BLACK = "rgb(0%, 0%, 0%)"

def check_file(path, expected):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == expected, path

def segments(tree, stroke, width):
    for el in tree.iter():
        if el.get("stroke") != stroke or el.get("stroke-width") != width:
            continue
        d = el.get("d", "")
        if not re.fullmatch(r"M [-.0-9]+ [-.0-9]+ L [-.0-9]+ [-.0-9]+\s*", d):
            continue
        yield tuple(map(float, re.findall(r"-?[0-9]+(?:\.[0-9]+)?", d)))

def get_figure(pdf):
    with tempfile.TemporaryDirectory() as d:
        svg = Path(d) / "figure.svg"
        subprocess.run(["pdftocairo", "-f", "14", "-l", "14", "-svg", str(pdf), str(svg)], check=True)
        tree = ET.parse(svg)
    # Upper panel ticks share a v-coordinate and run from 50 through 90.
    tick_x = sorted(x for x, y, u, v in segments(tree, BLACK, "0.8")
                    if x == u and 430 < y < 432 and 3 < y-v < 4)
    assert len(tick_x) == 9
    x_to_h = lambda x: 50 + 40 * (x-tick_x[0])/(tick_x[-1]-tick_x[0])
    assert max(abs(x_to_h(x)-(50+5*i)) for i, x in enumerate(tick_x)) < .003
    out = []
    for c in (BLACK, BLUE):
        lines = list(segments(tree, c, "1.5"))
        [(l, y, h, _)] = [(x,y,u,v) for x,y,u,v in lines if x>230 and 580<y<680 and y==v and u-x>100]
        [(m, _, _, _)] = [(x,y,u,v) for x,y,u,v in lines if x==u and l<x<h and 490<y<600 and v>690]
        out.append([x_to_h(x) for x in (l,m,h)])
    return out

def run(pdf, archive):
    check_file(pdf, PDF_SHA)
    check_file(archive, ZIP_SHA)
    with zipfile.ZipFile(archive) as z:
        raw = z.read(TABLE_CSV).decode().split("# KDE Curves")[0]
    rows = {r["result_name"]:r for r in csv.DictReader(io.StringIO(raw))}
    redos = ["Fiducial", "Fiducial (dL Perturbation)"]
    vals = [[float(rows[k][col]) for col in ["H0_lo","H0_med","H0_hi"]] for k in redos]
    fig = get_figure(pdf)
    for k, a, b in zip(redos, vals, fig):
        print(f"{k:29s} archive [lo, med, hi]={a[0]:.4f}, {a[1]:.4f}, {a[2]:.4f}")
        print(f"{'':29s} figure  [lo, med, hi]={b[0]:.4f}, {b[1]:.4f}, {b[2]:.4f}")
    assert max(abs(x-y) for x,y in zip(vals[0],fig[0])) < 0.01
    assert fig[1][1] - vals[1][1] > 7.6
    print("Table 1 printed fiducial: 70.9 -8.5/+6.4")
    print(f"Fig. 5 fiducial on rounded precision: {fig[0][1]:.1f} -{fig[0][1]-fig[0][0]:.1f}/+{fig[0][2]-fig[0][1]:.1f}")
    print("All checks passed.")

if __name__ == "__main__":
    run(*map(Path,sys.argv[1:]))
