"""Check Figure 6 using axis ticks and PDF paths, not workbook fitting."""
import pymupdf
from math import floor
from statistics import median
doc=pymupdf.open("paper.pdf")
page=doc[6]
draws=page.get_drawings()
ticks=sorted(d["rect"].y0 for d in draws if 93.5<d["rect"].x0<93.7 and
             2.1<d["rect"].width<2.4 and d["rect"].height<.001 and
             63<=d["rect"].y0<=178)
assert len(ticks)==7
s=median([2*(b-a) for a,b in zip(ticks,ticks[1:])])
def value(items,x):
    for t,a,b in items:
        if a.x-.0001<=x<=b.x+.0001:
            u=max(0,min(1,(x-a.x)/(b.x-a.x)))
            return a.y+(b.y-a.y)*u
    raise ValueError(x)
for name,c in [("Brooks Foothills",(.349,.702,.902)),("Prudhoe",(.8,.4,.6))]:
    P=[d for d in draws if d["color"] is not None and
       max(abs(a-b) for a,b in zip(d["color"],c))<.002 and
       175<d["rect"].width<182 and 99<d["rect"].x0<103 and
       60<d["rect"].y0<105]
    assert len(P)==2
    hi,lo=sorted(P,key=lambda p:p["rect"].y0)
    xL,xR=hi["rect"].x0,hi["rect"].x1
    ALT=[(value(lo["items"],x)-value(hi["items"],x))/s
         for x in [xL+(xR-xL)*n/89 for n in range(90)]]
    print(name,"axis-derived plot ALT at 2099",round(ALT[-1],4))
    assert abs(ALT[-1]-({"Brooks Foothills":1.5849,"Prudhoe":1.4817}[name]))<.001
