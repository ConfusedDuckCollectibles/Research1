"""A2744 figure audit. Cross-checks MuPDF trapezoids with pypdf polygon areas."""
import hashlib
import io
import json
import math
from pathlib import Path
from statistics import NormalDist
import sys
import tarfile
from urllib.request import urlopen

import fitz
from pypdf import PdfReader

URL = "https://arxiv.org/src/2612.00145v1"
FILES = {
    "final_model_weighting_with_data": "eb736bb04a1901d321c8c39c1638f1dc97b85af392d2067492d9e906196e1107",
    "output_to_model": "60eda2084629aad515610aba31db13d58c20845ab0635976eaaea9c92174d927",
}

def read_inputs(archive):
    raw = Path(archive).read_bytes() if archive else urlopen(URL, timeout=30).read()
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tar:
        figs = {key: tar.extractfile(f"Figures/{key}.pdf").read() for key in FILES}
    for key, data in figs.items():
        assert hashlib.sha256(data).hexdigest() == FILES[key], key
    return figs

def mupdf_paths(data):
    with fitz.open(stream=data, filetype="pdf") as doc:
        return [
            [tuple(d["items"][0][1])] + [tuple(i[-1]) for i in d["items"]] if all(i[0] == "l" for i in d["items"]) else []
            for d in doc[0].get_drawings()
        ]

def trapezoids(a, lo=-math.inf, hi=math.inf):
    out = []
    for (x, y), (u, v) in zip(a, a[1:]):
        l, r = max(x, lo), min(u, hi)
        if r > l:
            out.append((r-l)*(2*y + (v-y)*(l+r-2*x)/(u-x))/2)
    return math.fsum(out)

def mupdf(plots):
    a = mupdf_paths(plots["final_model_weighting_with_data"])
    threshold, zero = a[350][0]
    tails = {}
    for name, j in zip(("BAHAMAS","DARKSKIES","FLAMINGO","TNG","marginal"), (328,329,330,331,349)):
        line = a[j][1:801] if j != 349 else a[j]
        line = [(x, zero-y) for x,y in line]
        tails[name] = trapezoids(line, threshold)/trapezoids(line)
    line4 = [(x, zero-y) for x,y in a[349]]
    tails["filled_tail_divided_by_marginal_area"] = trapezoids(
        [(x,zero-y) for x,y in a[332][1:215]]
    ) / trapezoids(line4)
    b = mupdf_paths(plots["output_to_model"])
    zero8 = b[303][0][1]
    zero_log = 569.32837  # Figure 8 posterior panel: labelled log10(x)=0 tick.
    line8 = [(x, zero8-y) for x,y in b[302]]
    return tails, trapezoids(line8, zero_log)/trapezoids(line8)

def raw_paths(data):
    page = PdfReader(io.BytesIO(data)).pages[0]
    out, a, dash = [], [], ()
    for op, key in page.get_contents().operations:
        if key == b'd': dash = tuple(map(float, op[0]))
        if key == b'm': a = [tuple(map(float,op))]
        if key == b'l': a.append(tuple(map(float,op)))
        if key in (b'S', b'f', b'B'):
            out.append((key, dash, a)); a = []
    return out

def clip_right(poly, limit):
    out = []
    for a,b in zip(poly,poly[1:]+poly[:1]):
        if a[0] >= limit: out.append(a)
        if (a[0] >= limit) != (b[0] >= limit):
            y = a[1] + (b[1]-a[1])*(limit-a[0])/(b[0]-a[0])
            out.append((limit,y))
    return out

def area(poly):
    return abs(math.fsum(a[0]*b[1]-a[1]*b[0] for a,b in zip(poly,poly[1:]+poly[:1])))/2

def pypdf(plots):
    a = raw_paths(plots["final_model_weighting_with_data"])
    [vertical] = [p for k,d,p in a if k==b'S' and d==(7.4,3.2) and len(p)==2
                  and 625<p[0][0]<627 and p[0][0]==p[1][0]]
    threshold, base = vertical[0]
    shells = [p for k,d,p in a if k==b'f' and len(p)==1602]
    assert len(shells)==4
    [line] = [p for k,d,p in a if k==b'S' and d==(7.4,3.2) and len(p)==78]
    marginal = [(line[0][0],base),*line,(line[-1][0],base)]
    tails = {name:area(clip_right(p,threshold))/area(p) for name,p in
             zip(("BAHAMAS","DARKSKIES","FLAMINGO","TNG","marginal"),[*shells,marginal])}
    [shade] = [p for k,d,p in a if k==b'f' and len(p)==430]
    tails["filled_tail_divided_by_marginal_area"] = area(shade)/area(marginal)
    b = raw_paths(plots["output_to_model"])
    [line8] = [p for k,d,p in b if k==b'S' and len(p)==69 and abs(p[0][0]-359.609873)<1e-5]
    base8 = 35.497538
    posterior = [(line8[0][0],base8),*line8,(line8[-1][0],base8)]
    return tails, area(clip_right(posterior,569.32837))/area(posterior)

def main():
    plots = read_inputs(sys.argv[1] if len(sys.argv)>1 else None)
    a, u = mupdf(plots)
    b, v = pypdf(plots)
    assert max(abs(a[k]-b[k]) for k in a)<2e-6
    assert abs(u-v)<2e-6
    vals = {k:b[k] for k in ("BAHAMAS","DARKSKIES","FLAMINGO","TNG")}
    print(json.dumps({
        "figure_4_tail_fractions": b,
        "equal_suite_mixture_fraction": sum(vals.values())/len(vals),
        "leave_one_suite_out_tail_fractions": {
            name: (sum(vals.values())-v)/3 for name,v in vals.items()
        },
        "figure_4_marginal_one_sided_normal_equivalent": 
            NormalDist().inv_cdf(1-b["marginal"]),
        "figure_8_fraction_of_displayed_log_density_above_maximum_simulation": v,
        "max_pdf_engine_difference": max(abs(a[k]-b[k]) for k in a),
    }, indent=2))

if __name__ == "__main__":
    main()
