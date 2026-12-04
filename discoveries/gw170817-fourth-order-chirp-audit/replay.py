#!/usr/bin/env python3
"""Read Fig. 3's vector and compare its crossing to the printed equations.

Run: python replay.py [published-pdf]. With no path the script downloads
the open-access publisher PDF. Dependencies: pymupdf, pdfplumber, scipy.
Source DOI: 10.1103/2shh-sstq; no LIGO strain is used by this algebra audit.
"""
from hashlib import sha256
from math import exp, expm1, pi
from pathlib import Path
from urllib.request import urlretrieve
import json
import sys

import fitz
import pdfplumber
from scipy.optimize import brentq
from scipy.integrate import quad

URL = "https://journals.aps.org/prl/pdf/10.1103/2shh-sstq"
PDF_SHA = "fe4f2bc75cabb92f9b70b634e8068a513a0944a44a9f7ea5d4089ae86945f32d"
M_SOLAR = 2.73
M_EV = 4.6e-12
M_G = 4.925490947e-6 * M_SOLAR
HBARC_EV_M = 1.973269804e-7
H_EV_S = 4.135667696e-15
C_M_S = 299792458
# Inset tick centers measured in original PDF coordinates.
X1020, X1060 = 190.106, 285.080
Y0, Y1E4 = 120.175, 60.803
STYLE = [0.42339, 1.6936]  # dotted (4.6e-12 eV), not dashed or dash-dotted

def crossing(xy, f):
    target=Y0+(Y1E4-Y0)*f**(-8/3)/1e-4
    hits=[]
    for (x0,y0),(x1,y1) in zip(xy,xy[1:]):
        if y0<target<=y1 and x1>=x0 and y1!=y0:
            x=x0+(target-y0)/(y1-y0)*(x1-x0)
            hits.append(1020+40*(x-X1020)/(X1060-X1020))
    if len(hits)!=1:
        raise RuntimeError((f,hits))
    return hits[0]

def first_order(x):
    return 1-2/3*exp(-x)*(1+x+2*x*x)

def circular(f):
    omega=pi*f
    r_gr=(M_G/omega**2)**(1/3)
    lam=M_EV*C_M_S/HBARC_EV_M
    x0=lam*r_gr
    A=lambda x:-expm1(-x)-x*exp(-x)
    x=brentq(lambda x:x**3/A(x)-x0**3,1e-8,x0,xtol=1e-14)
    r=x/lam
    d=x*x*exp(-x)
    exact=A(x)**(5/3)*(1-d/(3*A(x)))/(A(x)+d)
    # Independent centered differences of the literal potential V and
    # E=V+r V'/2, in units G m1 m2 = 1. The overall constants cancel.
    V=lambda r:expm1(-lam*r)/r
    Vprime=lambda s:(V(s*(1+1e-5))-V(s*(1-1e-5)))/(2e-5*s)
    E=lambda s:V(s)+s/2*Vprime(s)
    Omega=lambda s:(M_G*Vprime(s)/s)**.5
    ep=(E(r*(1+3e-4))-E(r*(1-3e-4)))/(6e-4*r)
    op=(Omega(r*(1+3e-4))-Omega(r*(1-3e-4)))/(6e-4*r)
    dnum=(r/r_gr)**4*(-op/ep)/(3*omega*r_gr)
    assert abs(dnum/exact-1)<2e-5
    return {"f_hz":f,"r_kepler_km":r_gr*C_M_S/1000,
            "r_circular_km":r*C_M_S/1000,"x_kepler":x0,"x_circular":x,
            "equations_6_7_chirp_ratio":first_order(x0),
            "unexpanded_same_potential_chirp_ratio":exact,
            "finite_difference_check":dnum}

def main():
    path=Path(sys.argv[1] if len(sys.argv)>1 else "lambiase-prl.pdf")
    if not path.exists() and len(sys.argv)==1:
        urlretrieve(URL,path)
    assert sha256(path.read_bytes()).hexdigest()==PDF_SHA, "use the pinned journal PDF"
    with fitz.open(path) as pdf:
        candidates=[d for d in pdf[4].get_drawings() if d["color"]==(1.,0.,0.)
                    and .84<d["width"]<.86 and len(d["items"])>100
                    and d["dashes"]=="[ .42339 1.6936 ] 0"]
        assert len(candidates)==1
        q=candidates[0]["items"]
        assert all(i[0]=="l" for i in q)
        fv=[tuple(q[0][1])]+[tuple(i[2]) for i in q]
    with pdfplumber.open(path) as pdf:
        cs=[d for d in pdf.pages[4].curves if d["stroking_color"]==(1.,0.,0.)
            and .84<d["linewidth"]<.86 and len(d["pts"])>100
            and d["dash"]==(STYLE,0)]
        assert len(cs)==1
        pv=cs[0]["pts"]
    assert len(fv)==len(pv)
    assert max(abs(u-v) for f,g in zip(fv,pv) for u,v in zip(f,g))<.0001
    fs=(240,250,260,275,300,325,350)
    times={f:{"pymupdf":crossing(fv,f),"pdfplumber":crossing(pv,f)} for f in fs}
    assert all(abs(t["pymupdf"]-t["pdfplumber"])<.003 for t in times.values())
    values=[circular(f) for f in (30,80,150)+fs]
    xx=(brentq(first_order,1.,1.45),brentq(first_order,1.7,2.4))
    bf=lambda x:(M_G/(x/(M_EV*C_M_S/HBARC_EV_M))**3)**.5/pi
    assert times[350]["pymupdf"]>times[275]["pymupdf"] and first_order(circular(300)["x_kepler"])<0
    mc_seconds=4.925490947e-6 * 1.188
    gr=lambda f:(96/5)*pi**(8/3)*mc_seconds**(5/3)*f**(11/3)
    travel={"figure":times[350]["pymupdf"]-times[275]["pymupdf"],
            "GR":quad(lambda f:1/gr(f),275,350)[0],
            "unexpanded_same_potential":quad(lambda f:1/(gr(f)*circular(f)["unexpanded_same_potential_chirp_ratio"]),275,350)[0]}
    print(json.dumps({"source_sha256":PDF_SHA,"275_to_350_hz_seconds":travel,"f_threshold_hz":M_EV/H_EV_S,
                      "printed_negative_interval_hz":sorted(map(bf,xx)),
                      "figure_crossings_seconds":times,"evaluations":values}, indent=2))

if __name__ == "__main__":
    main()
