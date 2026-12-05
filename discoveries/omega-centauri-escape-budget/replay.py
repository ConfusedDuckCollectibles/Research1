from math import hypot,sqrt
from itertools import combinations
import numpy as np
G=4.30091727003628e-3 # pc (km/s)^2 / Solar mass
D=5430/206264.806
XY=np.array([[-.260,-.051],[-.476,.728],[.003,.886],[1.155,-.666],[2.139,1.105]])
proper=np.array([113,94.9,77.9,69.6,67.4]); sigma=np.array([1.1,1.7,2,.8,.4])
los=np.array([0,0,0,28.9,.3]); lse=np.array([0,0,0,2.7,4])
names=np.array(['A','C','D','E','F'])
def centers(p,q,r,s):
  dx,dy=q-p; d=hypot(dx,dy)
  if not d or d>r+s+1e-9 or d<abs(r-s)-1e-9:return []
  a=(r*r-s*s+d*d)/(2*d)
  h=sqrt(max(0.,r*r-a*a))
  w=p+ a/d*np.array([dx,dy]); hvec=h/d*np.array([-dy,dx])
  return [w+hvec,w-hvec]
def wit(m, e, z=0, rad=True, mask=np.ones(5,dtype=bool)):
  vv=(proper-z*sigma)**2+((np.maximum(0.,los-z*lse))**2 if rad else 0)
  rate=np.maximum(0,vv-e**2); ok=(rate>0)&mask; x=XY[ok]
  if not len(x):return (0.,0.)
  r=2*G*m/(D*rate[ok])
  for p in list(x)+[a for i,j in combinations(range(len(x)),2) for a in centers(x[i],x[j],r[i],r[j])]:
    if np.all(np.linalg.norm(x-p,axis=1)<=r+1e-9):return tuple(p)
  return None
def find(e,z,rad=True,mask=np.ones(5,dtype=bool)):
  lo,hi=0.,1e5
  for _ in range(44):
    m=(lo+hi)/2
    if wit(m,e,z,rad,mask) is not None:hi=m
    else:lo=m
  return hi,wit(hi,e,z,rad,mask)
for b in (0,62,68.2,70.,73.44):
    for z in (0,1,3):
        m,c=find(b,z)
        print(f'background {b:5.2f} km/s, speed offsets {z} SD: mass floor {m:8.2f} Msun; center ({c[0]:+.6f},{c[1]:+.6f}) arcsec')
def necessary_bg(z):
    lo,hi=60.,90.
    for _ in range(44):
        m=(lo+hi)/2
        if wit(6000,m,z) is None:lo=m
        else:hi=m
    return hi
for z in (0,1,3):print(f'6000 Msun: required background at {z} SD offsets: {necessary_bg(z):.6f} km/s')
assert abs(find(68.2,0)[0]-7012.16754)<1e-4
assert abs(necessary_bg(0)-73.436072)<1e-5
assert wit(6000,68.2) is None and wit(6000,73.44) is not None
print('2024-type replay, v2D only, no LOS',round(find(62,0,False)[0],2))
