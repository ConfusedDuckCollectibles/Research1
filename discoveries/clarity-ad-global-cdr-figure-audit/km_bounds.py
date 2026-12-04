from fractions import Fraction as F
from math import ceil, floor

def bounds(N, edges, q=4):
 # Pixel coordinates in fixed ticks from sponsor Figure8. q subdivisions per pixel.
 # A rectangle between stages over-approximates joint curve geometry. Any data
 # whose survival is covered by every chosen interval is feasible for this bound.
 grids=[]
 for lo,hi in edges:
  lo,hi=lo*q,hi*q
  grids.append([(F(1)-F((414*q-j)*2,5*351*q),F(1)-F((414*q-j-1)*2,5*351*q)) for j in range(lo,hi)])
 cur=[(0,0)]*len(grids[0])
 for n0,n1,src,dst in zip(N,N[1:],grids,grids[1:]):
  arr=[]
  for (a,b) in dst:
   options=[]
   for ((c,d),z) in zip(src,cur):
    if z is None:continue
    r0,r1=a/d,min(b/c,F(1))
    if r0>r1:continue
    low=max(0,ceil(n1*(1/r1-1))); hi=min(n0-n1,floor(n0*(1-r0)))
    if low>hi:continue
    options.append((low+z[0],hi+z[1]))
   arr.append((min(z[0] for z in options),max(z[1] for z in options)) if options else None)
  cur=arr
 return min(x[0] for x in cur if x is not None),max(x[1] for x in cur if x is not None)

G={
 'lecanemab':([859,801,765,677,642,554,299],[(414,415),(365,383),(338,363),(281,304),(261,283),(207,222),(204,212)]),
 'placebo':([875,792,757,649,603,524,265],[(414,415),(340,372),(304,335),(239,251),(191,236),(132,147),(129,137)]),
}
if __name__=='__main__':
 for k,(N,p) in G.items():
  got=bounds(N,p)
  assert got=={'lecanemab':(172,198),'placebo':(246,275)}[k]
  print(k,got)
