from math import *
from pathlib import Path
import re,sys
from scipy.integrate import quad
import numpy as np
rows=[l.split() for l in Path(sys.argv[1]).read_text().splitlines() if l.strip() and not l.startswith('#')]
cols=rows.pop(0)
p=lambda t:tuple(map(float,re.findall(r'[-\d.]+',t)))
S=np.geomspace(.002,10000,35000)
def curve(r):
 x=r/S
 return np.log10(np.log1p(x)-x/(1+x))
gps=3-(curve(20)-curve(5))/log10(4)
for extra in (False,True):
 bad=[]; winners=[];marg=[]
 R=[2,5,10,20]
 for r in rows:
  radii=R+([float(r[3])] if extra else [])
  d=[p(r[cols.index(f'logMDM_{i}kpc')]) for i in R]+([p(r[cols.index('logMDM_Re')])] if extra else [])
  g=p(r[cols.index('gamma_dm_5_20')])
  hi=np.min([h-curve(x) for x,(_,l,h) in zip(radii,d)],axis=0)
  lo=np.max([l-curve(x) for x,(_,l,h) in zip(radii,d)],axis=0)
  good=np.flatnonzero((hi>=lo)&(gps>=g[1])&(gps<=g[2]))
  if not len(good):
   bad.append(r[0]);continue
  j=good[len(good)//2]; lm=(hi[j]+lo[j])/2
  y=[lm+log10(quad(lambda x:x/(1+x)**2,0,x/S[j],epsabs=1e-14)[0]) for x in radii]
  assert all(l-1e-9<=v<=h+1e-9 for v,(_,l,h) in zip(y,d))
  gy=3-(y[3]-y[1])/log10(4)
  assert g[1]-1e-9<=gy<=g[2]+1e-9
  winners.append(S[j]);marg.append(hi[j]-lo[j])
 assert len(winners)==128 and len(bad)==8
 assert set(bad)=={"12487-12705","7815-12705","8150-6103","8244-12703","8258-12704","8453-12705","8616-9102","8994-12705"}
 print(f"effective radius included={extra}: quadrature verified {len(winners)} witnesses")
