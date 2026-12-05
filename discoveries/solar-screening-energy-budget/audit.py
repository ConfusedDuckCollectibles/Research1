#!/usr/bin/env python3
"""Check the public model outputs against the steady solar luminosity identity."""
import argparse
from pathlib import Path
import hashlib
import math
import re
import statistics
import subprocess
import tempfile
import urllib.request
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image

PAPERS = {
    "december": ("2612.05247v1", "f01ee44057c67c360b76ed06e563c85340c7b9621678079d9532216ce4238457"),
    "earlier": ("2605.20366v1", "e4ccd30459e06f6ea984d4a4a834390c9fd587a3e8e7879d4d9b39dd4228de87"),
}
NUMBER = re.compile(r"-?\d+(?:\.\d+)?")
AU_CM = 14_959_787_070_000
MEV_ERG = 1.602176634e-6
FACTOR = 4 * math.pi * AU_CM**2 * MEV_ERG / 1e33
CYAN, PURPLE = "rgb(0%, 74.900818%, 100%)", "rgb(59.999084%, 39.99939%, 79.998779%)"
BLUE, ORANGE = "rgb(12.156677%, 46.665955%, 70.587158%)", "rgb(100%, 49.803162%, 5.490112%)"
GREEN = "rgb(17.254639%, 62.744141%, 17.254639%)"
RUST = "rgb(100%, 49.803162%, 5.490112%)"

def read_figure(work, pdf, page, transform, tick_x, data_x, expected_ticks, ymin):
    output = work / f"{pdf.stem}-{page}.svg"
    subprocess.run(["pdftocairo","-f",str(page),"-l",str(page),"-svg",str(pdf),str(output)], check=True)
    ticks, paths = set(), {}
    for node in ET.parse(output).iter():
        a = node.attrib
        if not a.get("transform","").startswith(transform):
            continue
        p = [float(v) for v in NUMBER.findall(a.get("d",""))]
        if len(p) == 4 and abs(p[0]-tick_x)<.01 and 3.49<p[0]-p[2]<3.51 and p[1]==p[3]:
            ticks.add(p[1])
        if len(p) == 8 and abs(p[0]-data_x)<.015 and "stroke-dasharray" in a:
            assert a["stroke"] not in paths
            paths[a["stroke"]] = p[1::2]
    assert len(ticks) == expected_ticks
    top = 8
    slope, intercept = np.polyfit(sorted(ticks), np.linspace(ymin,top,len(ticks)),1)
    return {color:np.array(y)*slope+intercept for color,y in paths.items()}

def nuclear_envelope(f, L):
    pp, be, b, cno = f * [1e10,1e9,1e6,1e8]
    fixed = 13.099*pp + 12.552*be + 6.6305*b
    low = FACTOR*(fixed+12.365*cno)
    generous = FACTOR*(fixed+12.658*cno+11.920*.004*pp+3.7355e5)
    typical = FACTOR*(fixed+12.53*cno+11.920*.0024*pp+3.7355e4)
    need_pep = (L/FACTOR-fixed-12.658*cno-3.7355e5)/(11.920*pp)
    min_frac_gap = 100*(L-generous)/L
    return low, generous, typical, min_frac_gap, need_pep

def raster_test(work, december, fig4):
    raw = work/"px"
    subprocess.run(["pdftoppm","-f","6","-l","6","-r","300","-png",str(december),str(raw)],check=True)
    pix = np.asarray(Image.open(next(work.glob("px-*.png"))).convert("RGB"))
    dark = np.where((pix[1680:2450,256,:]<30).all(1))[0]+1680
    clusters = np.split(dark, np.where(np.diff(dark)>1)[0]+1)
    assert len(clusters)==6
    slope, intercept = np.polyfit([arr.mean() for arr in clusters],np.arange(8,2,-1),1)
    for color, c, endwindow, bewindow, L in (
        (CYAN,(0,191,255),(1760,1797),(2210,2245),3.8283),
        (PURPLE,(153,102,204),(1698,1730),(2190,2220),3.8353),
    ):
        # The two pp markers overlap: project each color's outgoing line
        # back to the shared first x coordinate, using only its raster pixels.
        y,x = np.where((pix[2038:2090,315:355]==c).all(2))
        pp_y = np.polyval(np.polyfit(x+315,y+2038,1),303)
        values = [pp_y]
        for x, (lo,hi) in [(587,bewindow),(869,(2117,2142)),(1151,endwindow)]:
            arr = np.where((pix[lo:hi,x-6:x+7]==c).all(2))[0]+lo
            assert len(arr)>=1
            values.append(statistics.median(arr))
        f=np.asarray(values)*slope+intercept
        assert max(abs(f-fig4[color]))<.07
        # Independent luminosity normalization via published dimensionless beta
        # coefficients and reference fluxes, plus the nominal luminosity.
        pp,be,bo,cno=f
        relative = (.91864*pp/5.960 + .071693*be/4.854
                    + .000039205*bo/5.025 + .0041630*cno/2.795
                    + .0019987*(pp*100*.004)/1.425 + .000000034944*1e5/7950)
        gap = 100*(1-relative*3.828/L)
        assert abs(gap-nuclear_envelope(fig4[color],L)[3]) < .35 and gap > 3.8
        print("Independent raster/beta replay:",f.round(4),f"gap {gap:.2f}%")

def get_file(work, key, local=None):
    ver, sha = PAPERS[key]
    if local:
        path=Path(local).resolve()
        payload=path.read_bytes()
    else:
        path=work/(key+".pdf")
        with urllib.request.urlopen(f"https://arxiv.org/pdf/{ver}",timeout=30) as r:
            payload=r.read()
        path.write_bytes(payload)
    if hashlib.sha256(payload).hexdigest()!=sha:
        raise RuntimeError(f"Unexpected bytes for arXiv:{ver}; verify source version.")
    return path

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--december-pdf", help="Optional local copy of arXiv:2612.05247v1 PDF")
    p.add_argument("--earlier-pdf", help="Optional local copy of arXiv:2605.20366v1 PDF")
    opts=p.parse_args()
    with tempfile.TemporaryDirectory() as d:
        work=Path(d)
        dec=get_file(work,"december",opts.december_pdf)
        earlier=get_file(work,"earlier",opts.earlier_pdf)
        f4=read_figure(work,dec,6,"matrix(0.482373, 0, 0, -0.482373, 36.805236",53.0568,74.144,6,3)
        fa=read_figure(work,dec,11,"matrix(0.442362",68.354,89.7679,8,4.5)
        prev=read_figure(work,earlier,4,"matrix(0.522258, 0, 0, -0.522258, 310.018",57.601,73.8318,6,3)
        for c in CYAN, PURPLE:
            assert np.max(np.abs(f4[c]-fa[c]))<.0003
        targets=(
            ("ppI off (helioseismic)",f4[CYAN],3.8283),
            ("ppI-II-III off (helioseismic)",f4[PURPLE],3.8353),
            ("ppI off (MB22)",fa[RUST],3.8148),
            ("ppI-II-III off (MB22)",fa[GREEN],3.8305),
        )
        for label,f,L in targets:
            lo,hi,typical,gap,pep=nuclear_envelope(f,L)
            assert 3.44<gap<3.98 and .046<pep<.054
            print(f"{label}: {f.round(4)}; L={L:.4f}; upper closure={hi:.4f}; "
                  f"gap={gap:.2f}%; pep/pp alone would need {100*pep:.2f}%")
        raster_test(work,dec,f4)
        print("Earlier calibrated controls (ordinary pep/pp):")
        for c in BLUE,ORANGE:
            f=prev[c]
            _,_,typical,_,_=nuclear_envelope(f,3.828)
            assert abs(typical/3.828-1)<.003
            print(f.round(4),f"closure L={typical:.4f} vs calibration 3.828")

if __name__=="__main__":
    main()
