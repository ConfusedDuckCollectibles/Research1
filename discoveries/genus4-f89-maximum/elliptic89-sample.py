"""Independent direct matrix count in six complete moderate-target shards."""
import numpy as np
from itertools import product
import subprocess
p=89
L=np.array([sum(y*y%p==j for y in range(p)) for j in range(p)],dtype=np.int32)
D=np.array(list(product(range(p),repeat=3)),dtype=np.int32)
for base,(a,b,q) in enumerate([(3,34,37),(1,8,39),(13,32,11)]):
 for twist in (0,1):
  top=5;z=1+(2 if twist else 0);c3=4+base;c4=6+2*base;c5=z
  pts=[(x,y) for x,y in product(range(p),repeat=2) if (y*y-x**3-a*x-b)%p==0]
  if twist:pts.remove((0,q))
  X,Y=np.array(pts,dtype=np.int32).T
  if twist:
   G=np.array([(y+q)*pow(x,-1,p)%p if x else a*pow(2*y,-1,p)%p for x,y in pts])
   b4=G;b5=G**2%p
  else:
   b4=X*Y%p;b5=X**3%p
  data=np.array([np.ones(len(X)),X,X*X%p],dtype=np.int32)
  inp=(c3*Y+c4*b4+c5*b5)%p
  N=0
  for d in np.array_split(D,100):
   raw=L[(d@data+inp)%p].sum(axis=1)
   count=raw+L[c5] if not twist else raw+L[c5]+np.where(d[:,2]==0,1,L[d[:,2]])
   N+=int((count==130).sum())
  args=list(map(str,(twist,top,z,c3,c4,base)))
  pipe=subprocess.Popen(['./smoke-elliptic89',*args],stdout=subprocess.PIPE,text=True)
  text=list(pipe.stdout)
  assert pipe.wait()==0
  r=int(text[-1].split()[-1])
  assert r==N
  print(base,twist,'all settings',len(D),'130 hits',r,flush=True)
