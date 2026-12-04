import fitz
from math import ceil
import hashlib
from pathlib import Path
assert hashlib.sha256(Path("Lde.pdf").read_bytes()).hexdigest() == "57c06bd9fe232a69fc2014b354928495baf62e025e9c9bdfd50da33ac37f123b"
p=fitz.open('Lde.pdf')[133]
draw=p.get_drawings()
vec=[f for f in draw if f['type']=='s' and len(f['items'])>120 and 149<f['rect'].x0<151]
axis=[f for f in draw if f['type']=='s' and len(f['items'])==1 and 210<f['rect'].y0<212 and 214<f['rect'].y1<215]
x=sorted(t['rect'].x0 for t in axis)
tt=sorted([f['rect'].y0 for f in draw if f['type']=='s' and len(f['items'])==1 and abs(f['rect'].x0-137.754)<.01 and 4<f['rect'].width<4.2],reverse=True)
assert len(x)==7 and len(tt)==4 and len(vec)==2
y0=tt[0]; dy=(tt[0]-tt[3])/.3
for line in vec:
 pts=[line['items'][0][1]]+[it[2] for it in line['items']]
 assert all(a.x<=b.x and a.y>=b.y for a,b in zip(pts,pts[1:]))
 def rate(x):
  ys=[p.y for p in pts if p.x<=x+1e-6]
  if not ys:return 0
  return (y0-ys[-1])/dy
 N=[875,792,757,649,603,524,265] if line['color'][1]==0 else [859,801,765,677,642,554,299]
 for eps in [0,.5,1.5]:
  out=[]
  for i,s in enumerate(x[1:]):
   plo=rate(s-eps); phi=rate(x[i]+eps)
   # Conservative extra +/- 0.2 percentage points for vector unit calibration.
   qlo=max(0,plo-.002); qhi=phi+.002
   S_left=1-qhi
   S_right=1-qlo
   out.append(max(0,ceil(N[i+1]*(S_left/S_right-1))))
  if eps==.5: assert sum(out)==(223 if N[0]==875 else 153)
  print('placebo' if N[0]==875 else 'lecanemab',eps,[round(rate(h),6) for h in x],out,sum(out))
