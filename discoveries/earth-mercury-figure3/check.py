"""Reproduce a conservative Figure 3 / Supplementary Table S8 check.

Usage: python -m pip install pillow numpy scipy
       python check.py [asset-directory]
The script verifies supplied files or (if absent) fetches the two public rasters
and table PDF. A changed asset requires a new review, not a checksum bypass.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import erfc, sqrt
from pathlib import Path
from urllib.request import urlopen
import sys

import numpy as np
from PIL import Image
from scipy.ndimage import find_objects, label

BASE = "https://media.springernature.com/"
FIG = ("springer-static/image/art%3A10.1038%2Fs41586-026-11444-0/"
       "MediaObjects/41586_2026_11444_Fig3_HTML.png")
SUP = ("https://static-content.springer.com/esm/art%3A10.1038%2F"
       "s41586-026-11444-0/MediaObjects/41586_2026_11444_MOESM1_ESM.pdf")

def fetch(root, name, url, digest):
    path = root / name
    content = path.read_bytes() if path.exists() else urlopen(url, timeout=30).read()
    if sha256(content).hexdigest() != digest:
        raise ValueError(f"{name}: asset changed; recheck the published inputs")
    if not path.exists():
        path.write_bytes(content)
    return path

def measure(path):
    raw = Image.open(path).convert("RGBA")
    white = Image.new("RGBA", raw.size, "white")
    white.alpha_composite(raw)
    rgb = np.asarray(white)[..., :3]
    h, w, _ = rgb.shape
    dark = rgb[:h//2].max(axis=2) < 175
    col0, col1 = round(.07*w), round(.10*w)
    left = col0 + int(dark[round(.03*h):round(.44*h), col0:col1].sum(0).argmax())
    bottom = int(dark.sum(1).argmax())
    top = int(np.flatnonzero(dark[:bottom, left])[0])
    right = left + int(np.flatnonzero(dark[bottom, left:])[-1])
    assert .8*w < right-left < w and .40*h < bottom-top < .45*h
    # Panel a bottom (-0.8) / top (0.6), left (0) / right (1).
    def y(px):
        return .6 - 1.4*(px-top)/(bottom-top)
    def x(px):
        return (px-left)/(right-left)
    r, g, b = rgb.transpose(2,0,1)
    red = (r > 205) & (g < 70) & (b < 70)
    cols = np.arange(w)
    rows = np.arange(h)
    roi = (cols > left+.80*(right-left)) & (cols < left+.93*(right-left))
    red &= roi[None,:] & ((rows > top) & (rows < top+.30*(bottom-top)))[:,None]
    regions, _ = label(red)
    witnesses = []
    for i, (ys,xs) in enumerate(find_objects(regions), 1):
        n = int((regions[ys,xs] == i).sum())
        dx, dy = xs.stop-xs.start, ys.stop-ys.start
        if not (.007*w < dx < .016*w and .007*w < dy < .016*w and .65 < n/(dx*dy) < .95):
            continue
        # Count the whole visible marker box and another four pixels of axis/
        # raster uncertainty, not just a high/upward boundary pixel.
        xmin = x(xs.start-4)
        ymin = y(ys.stop+4)
        if xmin >= .85 and ymin >= .32:
            witnesses.append((n, (xs.start,xs.stop,ys.start,ys.stop),xmin,ymin))
    assert len(witnesses) == 1, witnesses
    print(f"{path.name}: axes {(left,right,top,bottom)}; witness {witnesses[0]}")

def tail_bound(n, inflator=1):
    x0, y0 = F(85,100),F(32,100)
    mu_nc, mu_cc = F(-25,100),F(19,100)
    sd_nc, sd_cc = inflator*F(7,100),inflator*F(55,1000)
    z = (y0 - x0*mu_nc - (1-x0)*mu_cc)/(x0*sd_nc + (1-x0)*sd_cc)
    # At these upper marginal thresholds the NC value is below the CC value.
    # For any w >= x0, if both isotopes are at/below their upper thresholds,
    # the group-weighted sum is at/below the threshold evaluated at x0.
    assert mu_nc + z*sd_nc < mu_cc + z*sd_cc
    # 2 marginals * Gaussian upper tail * n, no independence assumed.
    return float(z), min(1., n*erfc(float(z)/sqrt(2)))

def main():
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(".")
    root.mkdir(parents=True,exist_ok=True)
    fetch(root,"supp.pdf",SUP,"7a0bb04ad7db1ead0d2d78e1fb2b9aabd56b8d4ab69295554f4b04d26e62b404")
    for name,size,digest in (
        ("fig3.png","full","a4cf8ff92abe58273d824897cc6a3ef23c7e3d624799612e22786ff7c077151d"),
        ("fig3-1200.png","lw1200","569d605ebf53385e6b68b51211cc4517faa99c7e2f3bb8eba15a7e2e1da16284"),
    ):
        measure(fetch(root,name,BASE+size+"/"+FIG,digest))
    z,p=tail_bound(10000)
    print(f"At least one such draw if listed widths are 2SD: z={z:.6f}; probability <= {p:.12g}")
    assert p < 1.1e-9
    print("Illustrations only: at 6 ppb and Delta199Hg = 0 with fixed Table S8 central isotopes")
    for f in (F(2,100),F(10,100),F(30,100)):
        q=F(25,44)
        cc,nc=6*q/f,6*(1-q)/(1-f)
        assert F(1,2)<=cc<=200 and F(1,100)<=nc<=150 and f*cc*F(19,100)-(1-f)*nc*F(25,100)==0
        print(f"CC mass fraction {float(f):.2f}; concentrations CC={float(cc):.4f}, NC={float(nc):.4f} ppb")
if __name__ == "__main__":
    main()
