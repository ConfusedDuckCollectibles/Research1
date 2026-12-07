"""Independent matrix-regression audit: arbitrary two-segment fit versus trend."""
from pathlib import Path
from collections import Counter
from itertools import product
import numpy as np
import openpyxl
from scipy.stats import rankdata, linregress
s=openpyxl.load_workbook(next(Path('main_data').glob('4_*.xlsx')),data_only=True).active
A=np.array([list(map(float,r[:5])) for r in list(s.values)[1:]],float)
Y=A[:,0]; t=Y-Y.mean();n=len(t)
X=np.column_stack((np.ones(n),t))
H=X@np.linalg.pinv(X)
rng=np.random.default_rng(728326)
min_n=8
splits=np.arange(min_n,n-min_n+1)
J=np.array([t>=t[k] for k in splits])
B=np.stack([J,J*t],axis=2)
Q=np.array([np.linalg.qr(C-H@C)[0] for C in B])
def calc(y,Q):
 rss=np.sum(y*y,axis=1)
 R=np.sum(np.einsum('en,knd->ekd',y,Q)**2,axis=-1)
 return (R/2)/((rss[:,None]-R)/(n-4))
for name,z,old in [('wet',A[:,1]+A[:,2],1997),('dry',A[:,3],2001)]:
 z1=z-H@z
 F=calc(z1[None,:],Q)[0];i=np.argmax(F)
 print(name,'best 2-segment split',int(Y[splits[i]]),'max F',F[i],flush=True)
 p0=next(j for j,k in enumerate(splits) if Y[k]==old)
 print(name,'nominal published split first new',old,'F',F[p0],flush=True)
 for mode in [1,3,5,7]:
  count=0
  for _ in range(5):
   m=5000
   idx=(rng.integers(0,n,(m,(n+mode-1)//mode,1))+np.arange(mode)[None,None,:]).reshape(m,-1)[:,:n]%n
   M=z1[idx];M=M-M@H
   count+=int(sum(calc(M,Q).max(axis=1)>=F[i]))
  print(name,'circular residual resampling block',mode,'maxF-adjusted',((count+1)/25001),flush=True)
 # Same site, a mechanical sign-change check not a test of a discontinuity.
 many=[]
 for q in range(n):
  keep=np.arange(n)!=q
  raw=z[keep]
  a=rankdata(raw);U=np.cumsum(2*a-(len(raw)+1))
  k=np.argmax(abs(U))
  many.append(int(Y[keep][k]))
 print(name,'delete-one raw Pettitt date counts',dict(sorted(Counter(many).items())),flush=True)
 for k in (old,old+1):
  k0=Y<k
  print(name,'first post',k,'means',z[k0].mean(),z[~k0].mean(),
        'slopes',linregress(Y[k0],z[k0]).slope, linregress(Y[~k0],z[~k0]).slope,flush=True)
