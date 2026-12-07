"""Figures as vector observation, not substitute for missing originals."""
import argparse, statistics
from pathlib import Path
import fitz
from replay import get

p=argparse.ArgumentParser()
p.add_argument("pdf",type=Path)
p.add_argument("folder",type=Path,nargs="?",default=Path("."))
args=p.parse_args()
page=fitz.open(args.pdf)[3]
draw=page.get_drawings()
# Fit both axes without using data, to printed tick marks.
tick_y=(394.142059,420.019043,445.547058,471.424072)
tick_x=(143.891998,179.885010,215.877991,252.223999,288.217010,324.209991,360.204010,396.197021,432.190002,468.184021)
def make_fit(coords,values):
    mean=statistics.mean
    m=sum((a-mean(coords))*(b-mean(values)) for a,b in zip(coords,values))/sum((a-mean(coords))**2 for a in coords)
    k=mean(values)-m*mean(coords)
    return lambda x:m*x+k
X=make_fit(tick_x,tuple(range(0,181,20)))
Y=make_fit(tick_y,(100,90,80,70))
points=set()
for d in draw:
    r=d["rect"]
    f=d["fill"]
    if f and .95<f[0] and .30<f[1]<.33 and f[2]==0 and 4.8<r.width<5.2 and 4.8<r.height<5.2 and 395<r.y0<497:
        points.add((X((r.x0+r.x1)/2),Y((r.y0+r.y1)/2)))
archive=get("MR16-09_PC03",args.folder,False)
def unmatched(dx,dy):
    return [(a,v) for a,v in sorted(points) if not any(abs(a-float(x))<=dx and abs(v-float(y))<=dy for x,y in archive)]
for dx,dy in ((.25,.5),(.5,1.0),(1,1.5)):
    ext=unmatched(dx,dy)
    assert all(any(abs(a-float(x))<=dx and abs(v-float(y))<=dy for a,v in points) for x,y in archive)
    print(len(points),len(archive),len(ext),dx,dy, min(a for a,v in ext), max(a for a,v in ext))
# Conservative same-age glyph merge for nearly coincident paths.
ext=unmatched(.5,1.0)
uniq=[]
for a,v in ext:
    if not any(abs(b-a)<.05 and abs(w-v)<.25 for b,w in uniq):
        uniq.append((a,v))
print("Unmatched after near-coincident paths merged:",len(uniq))
from replay import profile, SITES, STAGES
from fractions import Fraction
F=Fraction
D=[get(s,args.folder,False) for s in SITES]
print("With unmatched points (figure-only sensitivity, not new measurements):")
for extra in (uniq,ext):
    A=list(D)
    A[2]=A[2]+[(F(f"{a:.2f}"),F(f"{v:.2f}")) for a,v in extra]
    for limit in (0,5):
        r=profile(A,tuple(map(F,STAGES["3 to 2"])),F(limit))
        print(len(extra),limit,*(round(float(x),3) for x in r[:2]))
