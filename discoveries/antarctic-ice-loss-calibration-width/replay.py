"""Compare published observational intervals to the width of the stated likelihood."""
from decimal import Decimal as D, getcontext
from pathlib import Path
import re
import subprocess
import fitz
getcontext().prec=35

def normalize(s):
    return s.replace('−','-').replace('–','-').replace('‑','-').replace('σ','sigma')

def table_pages(path):
    with fitz.open(path) as d:
        return [i+1 for i,p in enumerate(d)
                if re.search(r"Supplementary Table [123]\. (Regression parameter estimates|As for Supplementary Table 1)",normalize(p.get_text()))]

def readfitz(path,page):
    with fitz.open(path) as d:
        p=d[page-1]
        ws=p.get_text("words")
        a=[w for w in ws if w[4]=="AIS"]
        assert len(a)==1, a
        y=a[0][1]
        z=" ".join(w[4] for w in sorted((w for w in ws if abs(w[1]-y)<2.5 and w[0]>=a[0][0]),key=lambda w:w[0]))
        return z

def readpoppler(path,page):
    z=subprocess.check_output(["pdftotext","-f",str(page),"-l",str(page),"-layout",path,"-"],text=True)
    a=re.findall(r"^\s*(AIS +.*)$",z,re.M)
    assert len(a)==1, a
    return a[0]

def rates(s):
    return tuple(map(D,re.findall(r"-?\d+\.\d+",normalize(s))[:4]))

p="king-sup.pdf"
pages=table_pages(p)
assert len(pages)==3, pages
r=[rates(readfitz(p,i)) for i in pages]
assert r==[rates(readpoppler(p,i)) for i in pages]
with fitz.open(p) as f:
    assert "2-sigma uncertainties" in normalize(f[pages[0]-1].get_text())
assert r==[(D("-158.2"),D("13.6"),D("-90.3"),D("32.3")),
           (D("-158.2"),D("13.6"),D("-60.9"),D("33.5")),
           (D("-158.2"),D("13.6"),D("-158.2"),D("6.7"))]
print("King supplementary pages:",pages)
print("Two PDF readers agree. Raw central, raw 2 sigma, adjusted central, adjusted 2 sigma, in Gt/year:")
for i,a in enumerate(r,1):print(i,*a)
# Use the 363 Gt/mm standard conversion. The conclusion is insensitive to
# using the 360 Gt/mm conversion implied by Lin et al.'s printed rounded rate.
u=D(363); printed=D("0.04"); delta=D("0.08")
for label,v in [("Lin printed Equation 11 interpretation",printed),
                ("King Table 1 raw, converted 1 sigma",r[0][1]/(2*u)),
                ("King Table 3 adjusted, converted 1 sigma",r[2][3]/(2*u)),
                ("King Table 1 remove index trends, converted 1 sigma",r[0][3]/(2*u))]:
    L=(-delta**2/(2*v*v)).exp()
    print(label,f"sigma={v:.8f} mm/yr; relative likelihood at 0.08 mm/yr off its own center: {L:.9g}")
