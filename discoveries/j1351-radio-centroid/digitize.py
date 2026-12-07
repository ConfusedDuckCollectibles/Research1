"""Read independent stair-step paths from Figure 4 of the specified arXiv v1 PDF."""
import argparse
import numpy as np
import fitz

p=argparse.ArgumentParser()
p.add_argument("pdf")
p.add_argument("--output",default="figure-channels.csv")
a=p.parse_args()
pg=fitz.open(a.pdf)[6]
ds=pg.get_drawings()
x0,x1=67.20346069335938,287.7757263183594
spec=[]
for path,y0,y1,value,nm in ((135,257.02874755859375,184.2532196044922,2.5,"VLA"),(273,358.4922790527344,286.6689453125,8,"FAST")):
    D=ds[path]; assert D["type"]=="s" and len(D["items"])==63
    def calibrate(x,y):
        return 380+(x-x0)/(x1-x0)*105,(y-y0)/(y1-y0)*value
    rows=[]
    for k,l,r in D["items"]:
        assert k=="l"
        if abs(l.y-r.y)<1e-6 and abs(l.x-r.x)>3:
            x=(l.x+r.x)/2
            if abs(l.x-r.x)<5:
                x=min(l.x,r.x) if x<170 else max(l.x,r.x)
            rows.append(calibrate(x,(l.y+r.y)/2))
    rows=sorted(rows)
    assert len(rows)==32
    expected=3.30 if nm=="VLA" else 3.22
    assert np.max(np.abs(np.diff(np.array(rows)[:,0])-expected))<.01
    spec.extend((nm,v,s) for v,s in rows)
with open(a.output,"w") as f:
    f.write("instrument,vel,flux\n")
    for nm,v,s in spec:f.write(f"{nm},{v:.8f},{s:.8f}\n")
