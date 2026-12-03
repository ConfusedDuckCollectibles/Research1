import fitz,numpy as np
from collections import defaultdict
p=fitz.open('mass.pdf')[10]
draw=p.get_drawings()
blue=[d for d in draw if d["fill"] is not None and abs(d["fill"][0]-.23137255)<1e-5 and len(d['items'])==6002]
assert len(blue)==10
ticks=[d['items'][0] for d in draw if d['color']==(0.,0.,0.) and abs(d['width']-.6510719657)<1e-5 and len(d['items'])==1 and d['items'][0][0]=='l']
result=[]
ref=[]
ell=np.arange(500,3501)
for j,d in enumerate(blue):
 x0,x1=d['rect'].x0,d['rect'].x1
 xy=defaultdict(list)
 for _,a,b in d['items']:
  xy[a.x].append(a.y); xy[b.x].append(b.y)
 x=np.array(sorted(xy))
 assert len(x)==3001
 tx=sorted(set(float(a.x) for _,a,b in ticks if abs(a.x-b.x)<.001 and x0<a.x<x1 and a.y>500))
 assert [ell[np.argmin(np.abs(k-x))] for k in tx] == [600,1000,1500,2000,3000]
 assert max(np.min(np.abs(k-x)) for k in tx)<.0002
 ys=sorted(set(float(a.y) for _,a,b in ticks if abs(a.x-x0)<.001 and abs(a.y-b.y)<.002))
 y0=ys[3*(j//2)+1]
 y1=ys[3*(j//2)+2]
 div=.5 if j%2==0 else 2.
 ys=np.array([sum((min(xy[k]),max(xy[k])))/2 for k in x])
 # Returned in microkelvin-squared, at the paper's nonzero best-fit amplitude.
 result.append((y0-ys)*div/(y1-y0))
np.savez("templates.npz",ell=ell,shapes=np.array(result).reshape(5,2,-1),log_mass=[-30,-28,-27.82,-27.43,-27.33])
print("max abs",[np.max(np.abs(v)) for v in result])
