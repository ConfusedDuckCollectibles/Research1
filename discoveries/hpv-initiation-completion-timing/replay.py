"""Replay the shared-delay comparison using the public Figure 2 PNG."""
import html
import re
import sys
from pathlib import Path
from urllib.request import Request, urlopen
from hashlib import sha256
import numpy as np
from PIL import Image

ARTICLE="https://cdn.jamanetwork.com/article-minimal/2857548"
DIGEST="7ae36c6dfbf77d45822e61618f7360a61fb613d0ae42b1b360640af32008b261"

def get_figure(filename):
    p=Path(filename)
    if not p.exists():
        def fetch(url):
            return urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=25).read()
        source=fetch(ARTICLE).decode()
        link=re.search(r'path-from-xml="joi260152f2" href="([^"]+)"',source)
        assert link
        p.write_bytes(fetch(html.unescape(link[1])))
    assert sha256(p.read_bytes()).hexdigest()==DIGEST,"Check whether JAMA revised the figure."
    return p

def observed(file,method):
    A=np.asarray(Image.open(file).convert("RGB"),dtype=int)
    assert A.shape==(1056,1456,3)
    r,g,b=A.transpose(2,0,1)
    limits=((75,65,75,45),(110,100,110,65))[method]
    masks=[(b-r>limits[0])&(g-r>limits[1]),(r-b>limits[2])&(g-b>limits[3])]
    out=[]
    for x0,x1 in ((140,693),(874.5,1428.5)):
        xx=np.arange(int(np.ceil(x0)),int(np.floor(x1))+1)
        result=[]
        for m in masks:
            locations=[]
            for x in xx:
                ys=np.nonzero(m[68:818,x])[0]+68
                if len(ys):
                    y=np.median(ys) if method==0 else (ys.min()+ys.max())/2
                    locations.append((x,y))
            xp,ys=np.array(locations).T
            yp=(816.5-ys)*.8/(816.5-68)
            series=np.maximum.accumulate(np.maximum(0,np.interp(xx,xp,yp,left=0)))
            result.append((9+5*(xx-x0)/(x1-x0),series))
        out.append(result)
    return out

def run(path):
    # One common, illustrative mixture. These weights are not estimates of real delays.
    lags=np.array([1,2,3])
    weights=np.array([.75,.09,.10])
    for method in range(2):
        complete,init=observed(path,method)
        ascertain=lambda x,cal:np.interp(x,*cal,left=0)
        print("Extraction",method)
        print("Near age 13, digitized", [round(ascertain(13.05,c),5) for c in complete])
        print("Near age 13, model", [round(sum(w*ascertain(13.05-d,i) for w,d in zip(weights,lags)),5) for i in init])
        for width in (.05,.10,.20):
            ticks=np.arange(9,14-1e-6,width)[:,None]+width*(np.arange(21)+.5)/21
            errors=[]
            for c,i in zip(complete,init):
                target=ascertain(ticks,c).mean(axis=1)
                pred=sum(w*ascertain(ticks-d,i).mean(axis=1) for w,d in zip(weights,lags))
                errors.append(np.max(abs(pred-target)))
            print("bin width",width,"max absolute difference in percentage points",100*max(errors))
            assert max(errors)<.0151
    # Independently reproduce the principal-stratum bounds from printed marginals.
    from fractions import Fraction as F
    i1,i0,c1,c0=map(F,("0.772","0.670","0.617","0.451"))
    low,high=(c1-(i1-i0)-c0)/i0,(c1-c0)/i0
    print("Age 13 partially vaccinated fractions",float(i1-c1),float(i0-c0))
    print("Monotonic-initiation bounds, always-initiator contrast in percentage points",float(100*low),float(100*high))
    print("Maximum prevented-start fraction allowing positive lower bound",float(c1-c0-i1+i0))

if __name__=="__main__":
    run(get_figure(sys.argv[1] if len(sys.argv)>1 else "fig2.png"))
