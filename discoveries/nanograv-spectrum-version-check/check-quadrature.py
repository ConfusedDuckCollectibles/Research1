"""Independent Gauss–Legendre integration of published priors and residual spectra."""
import numpy as np
from scipy.special import roots_legendre, logsumexp
from itertools import product
from pathlib import Path
import json,sys
YR=365.25*86400
H0=67400/3.085677581491367e22
NAMES=['fixed','free','environment','strings','phase']
RANGES=[((-17,-14),),((-17,-14),(0,7)),((-17,-14),(-9.4,-8),(0,4)),((-17,-14),(-1,-.5)),((-12,-5),(-9,-7),(2,4))]
def eval_log(k,x,f,width,D,grid,floor):
 L=np.zeros(x.shape[0],dtype=float)
 amp=10.**x[:,0]
 for j,y in enumerate(f):
  if k==0: strain=amp*(y*YR)**(-2/3)
  elif k==1: strain=amp*(y*YR)**((3-x[:,1])/2)
  elif k==2: strain=amp*(y*YR)**(-2/3)/np.sqrt(1+(10.**x[:,1]/y)**x[:,2])
  elif k==3: strain=amp*(y*YR)**x[:,1]
  elif k==4:
   ratio=y/(10.**x[:,1]);b=x[:,2]
   omega=amp*(3+b)*ratio**3/(b+3*ratio**(3+b))
   strain=H0*np.sqrt(3*omega/2)/(np.pi*y)
  u=np.log10(strain*np.sqrt(width/(12*np.pi**2*y**3)))
  idx=np.searchsorted(grid,u,side='right')-1
  ok=(idx>=0)&(idx<len(grid)-1)
  aa=idx[ok]
  vals=np.where(u<grid[0],D[j,0],-np.inf)
  vals[ok]=D[j,aa]+(D[j,aa+1]-D[j,aa])*(u[ok]-grid[aa])/(grid[aa+1]-grid[aa])
  L+=vals
 return L
def quad(root,n,drop=(),bug=False):
 f=np.load(root/'freqs.npy');grid=np.load(root/'log10rhogrid.npy');D=np.load(root/'density.npy')[0]
 mask=np.array([i not in drop for i in range(len(f))]);w=min(f[mask]) if bug else min(f)
 f=f[mask];D=D[mask];floor=np.min(D)
 out=[]
 for k in range(5):
  q,v=roots_legendre(n if k in (2,4) else max(n,175));v=np.log(v/2)
  X=[(q+1)*(b-a)/2+a for a,b in RANGES[k]]
  # Sum over the outermost variable in chunks without prior Monte Carlo.
  inner=np.meshgrid(*X[1:],indexing='ij') if len(X)>1 else []
  ix=[np.ravel(t) for t in inner]
  wq=np.meshgrid(*([v]*(len(X)-1)),indexing='ij') if len(X)>1 else []
  ws=sum(np.ravel(t) for t in wq) if wq else np.zeros(1)
  ans=[]
  for a,u in zip(X[0],v):
   x=np.column_stack([np.full(ws.size,a),*ix])
   ans.append(logsumexp(eval_log(k,x,f,w,D,grid,floor)+ws)+u)
  out.append(logsumexp(ans))
 return [round(float(x-out[0]),5) for x in out]
rows=[]
for product_name in ['30f_fs{hd}_ceffyl','30f_fs{hd+mp+dp+cp}_ceffyl_hd-only']:
 for prefix in ['v2/ceffyl_data']:
  G=Path(prefix)/product_name
  for drop in [(),(0,),(0,1)]:
   n=int(sys.argv[1]) if len(sys.argv)>1 else 55
   result=quad(G,n,drop)
   print(prefix,product_name,drop,n,result,flush=True)
   rows.append({'prefix':prefix,'product':product_name,'drop':drop,'n':n,'log_bayes_factors':result})
   Path(f'quadrature-clip-{n}.json').write_text(json.dumps(rows,indent=2))
