#!/usr/bin/env python3
"""Audit spectral-window coverage without redistributing the input data."""
import hashlib
import io
import tarfile
import sys
import numpy as np
import fitz

def load_and_measure(supplement,archive):
    print("Supplement SHA-256",hashlib.sha256(open(supplement,"rb").read()).hexdigest())
    doc=fitz.open(supplement)
    page=doc[9]  # PDF page 10; printed supplemental page 9.
    ticks=[]
    for x0,y0,x1,y1,w,*_ in page.get_text("words"):
        if abs(y0-397.426)<0.06 and w in ("3398.5","3399.0","3399.5","3400.0"):
            ticks.append(((x0+x1)/2,float(w)))
    assert len(ticks)==4
    ax,b=np.polyfit(*np.array(ticks).T,1)
    paths=page.get_drawings()
    # Identify template and black residual by shape, not index in PDF drawing order.
    def pick(a,is_blue):
        r=a["rect"]; f=a["fill"]
        color=f and ((f[2]>.75 and f[0]<.4) if is_blue else max(f)<.1)
        return color and r.width>125 and r.y0>342 and r.y1<397 and r.y0<378
    model,=[a for a in paths if pick(a,True)]
    black,=[a for a in paths if pick(a,False)]
    # Blue model maximum; black trace drawn to the high-wavenumber edge.
    pts=[q for seg in model["items"] if seg[0]=="l" for q in seg[1:] if 273<q.x<278]
    x=min(pts,key=lambda p:p.y).x
    line=ax*x+b
    blackmax=ax*black["rect"].x1+b
    with tarfile.open(archive,"r:*") as tar:
        files=[m for m in tar.getmembers() if m.isfile() and m.name.endswith("/spectra00.dat")]
        assert len(files)==6,[m.name for m in files]
        spectra={}
        for m in files:
            a=tar.extractfile(m).read()
            order=m.name.split("/")[-2]
            spectra[order]=np.loadtxt(io.BytesIO(a))[:,0]
            print(order,"rows, range",len(spectra[order]),round(min(spectra[order]),6),round(max(spectra[order]),6),hashlib.sha256(a).hexdigest())
    coverage=[order for order,w in spectra.items() if min(w)<line<max(w)]
    assert coverage==["D5"]
    w=spectra["D5"]
    upper=float(np.max(w))
    above=sum((w>=line)&(w<line+1))
    print("Model peak, black trace end, released D5 end:",f"{line:.6f}",f"{blackmax:.6f}",f"{upper:.6f}")
    print("High-side archive coverage within paper's +1 window:",f"{upper-line:.6f}",f"{above} samples")
    assert 3399.25<line<3399.30 and blackmax>line+1.0 and 0<upper-line<.12
    assert all(not (min(v)<line+1<max(v)) for v in spectra.values())

if __name__=="__main__":
    if len(sys.argv)!=3:raise SystemExit("usage: python replay.py supplement.pdf 20160426_kl1_ns_level1.tar")
    load_and_measure(*sys.argv[1:])
