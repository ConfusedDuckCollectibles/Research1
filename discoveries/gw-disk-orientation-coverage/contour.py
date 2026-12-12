"""Digitize the white gap in Uronen et al. (2026), Figure 2, from their PDF."""
from pathlib import Path
import io
import argparse

import fitz
import numpy as np
from PIL import Image
from scipy.ndimage import median_filter

# Native image tick pair; y coordinates of theta=pi and theta=0.
NATIVE = (1338.5, 1922.5, 90., 868.)
# Independent 119-dpi Poppler page rendering, calibrated from its visible spines/ticks.
RENDERED = (566.5, 778.5, 134., 416.)


def load(pdf, rendered=None):
    if rendered:
        return np.asarray(Image.open(rendered).convert("RGB"), dtype=int), RENDERED
    with fitz.open(pdf) as doc:
        page = doc[2]
        refs = [a[0] for a in page.get_images() if (a[2],a[3])==(2342,1006)]
        assert len(refs)==1, refs
        png = fitz.Pixmap(doc, refs[0]).tobytes("png")
    return np.asarray(Image.open(io.BytesIO(png)).convert("RGB"), dtype=int), NATIVE


def choose_gap(col, ypi, yzero, method):
    if method=="white":
        blank=(col.min(axis=1)>=248)&((col.max(axis=1)-col.min(axis=1))<=7)
    else:
        # Separate beige and other stronger contours from white.
        blank=((col.max(axis=1)-col.min(axis=1))<=14)&(col.min(axis=1)>=238)
    # Fill tiny gaps made by antialiasing/font edges. Any labels lie well away
    # from the actual gap for the radius range of this study.
    i0,i1=int(round(ypi))+2,int(round(yzero))-1
    z=np.flatnonzero(np.diff(np.r_[False,blank[i0:i1],False]))
    blocks=list(zip(z[::2], z[1::2]))
    s,e=max(blocks,key=lambda pair: pair[1]-pair[0],default=(0,0))
    return np.pi*np.array([(yzero-(i0+e))/(yzero-ypi),
                           (yzero-(i0+s))/(yzero-ypi)])


def component_fractions(theta0, theta1):
    # The two shaded caps are theta<theta0 or theta>theta1.
    return 1-(theta1-theta0)/np.pi, 1+(np.cos(theta1)-np.cos(theta0))/2


def collect(pdf, rendered=None, method="white", offsets=(0,0,0,0)):
    a, coords = load(pdf, rendered)
    x10,x100,ypi,yzero = np.array(coords) + offsets
    x1=round(x10+(x100-x10)*(np.log10(3.1)-1))
    x2=round(x10+(x100-x10)*(np.log10(150)-1))
    i=np.arange(x1,x2+1)
    # Column median removes thin migration-trap lines, not the shape of the region.
    a=median_filter(a,size=(1,13 if not rendered else 7,1))
    gap=np.array([choose_gap(a[:,x],ypi,yzero,method) for x in i])
    radii=10**(1+(i-x10)/(x100-x10))
    t0=gap[:,0]
    t1=gap[:,1]
    return radii,t0,t1


def at(r,radii,t0,t1):
    a=np.interp(r,radii,t0);b=np.interp(r,radii,t1)
    return np.rad2deg([a,b]),component_fractions(a,b)


def aggregate(radii,t0,t1,inner=3.2,outer=100):
    rr=np.geomspace(inner,outer,3001)
    ww,ii=at(rr,radii,t0,t1)[1]
    L=np.log(rr)
    return [np.trapezoid(a,L)/(L[-1]-L[0]) for a in (ww,ii)]+[
        np.trapezoid(a,rr)/(rr[-1]-rr[0]) for a in (ww,ii)]


if __name__=="__main__":
    arg=argparse.ArgumentParser()
    arg.add_argument("pdf",type=Path)
    arg.add_argument("--rendered")
    arg.add_argument("--method",default="white",choices=["white","chroma"])
    opt=arg.parse_args()
    r,a,b=collect(opt.pdf,opt.rendered,opt.method)
    print("radius_Rs  undetected_theta_low_deg  undetected_theta_high_deg  uniform_theta_detected  isotropic_detected")
    for k in [5,10,20,50,75,100,125,150]:
        (t0,t1),(u,v)=at(k,r,a,b)
        print(f"{k:9} {t0:25.3f} {t1:26.3f} {u:22.4f} {v:18.4f}")
    for label, rates in zip(("uniform theta","isotropic"),component_fractions(a,b)):
        brackets=np.where((rates[1:]<.5)&(rates[:-1]>=.5)&(r[:-1]>35))[0]
        assert len(brackets)==1,(label,brackets)
        k=brackets[0]
        cross=np.interp(.5,rates[k:k+2][::-1],r[k:k+2][::-1])
        print(f"Outer 50% crossing for {label}: {cross:.2f} Rs")
    print("3.2–100 Rs [log-radius first, linear radius second; uniform theta then isotropic]:",
          *(f"{x:.4f}" for x in aggregate(r,a,b)))
