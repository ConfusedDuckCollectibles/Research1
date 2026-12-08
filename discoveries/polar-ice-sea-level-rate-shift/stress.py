from common import *
from itertools import product
from hashlib import sha256
vals=np.array([Y[k]for k in ['polar','CU','NOAA','polar_SMB','polar_DYN']]).T
g=np.random.default_rng(2026)
def bounds(t,y,length,mode='q'):
 A=X(t,mode); P=np.linalg.pinv(A); b=P@y; e=y-A@b; n=len(t)
 i=(g.integers(n,size=(12000,(n+length-1)//length,1))+np.arange(length)).reshape(12000,-1)[:,:n]%n
 out=b[2]+np.einsum('j,kjl->kl',P[2],e[i],optimize=True)
 return b[2],np.quantile(out,[.025,.975],axis=0).T
for yr0,yr1 in [(1993,2024),(1993,2018),(1999,2024),(2003,2024),(2004,2024),(2005,2024),(2006,2024),(2007,2024)]:
 m=(t>=yr0)&(t<yr1)
 b,ci=bounds(t[m],vals[m],24)
 print('common window',yr0,yr1-1,np.round(b,5),np.round(ci,5).tolist())
print('annual sampling')
ta=t.reshape(-1,12).mean(axis=1)
for mode in ('q','h'):
 for yr0,yr1 in [(1993,2024),(2005,2024)]:
  e=vals.reshape(-1,12,5).mean(axis=1);m=(ta>=yr0)&(ta<yr1)
  b=lm(X(ta[m],mode),e[m])[2];print(mode,yr0,yr1-1,np.round(b,5),(b[0]/b[1:3]).round(4))
# For the cross-model share delta, fit a common encompassing deterministic model for each response so
# the same centered block perturbation is projected onto both coefficient comparisons.
a=X(t,'q');b=X(t,'h');s=np.c_[a,b[:,2]];S=np.linalg.pinv(s);e=vals-s@(S@vals)
n=len(t)
for k in (12,24,48):
 idx=(g.integers(n,size=(12000,(n+k-1)//k,1))+np.arange(k)).reshape(12000,-1)[:,:n]%n
 A=[]
 for M in (a,b):
  p=np.linalg.pinv(M)[2]
  A.append((p@vals)+np.einsum('j,kjl->kl',p,e[idx],optimize=True))
 ratios=[z[:,[0]]/z[:,1:3] for z in A]
 print('paired difference hinge minus quadratic',k,np.round(np.quantile(ratios[1]-ratios[0],[.025,.5,.975],axis=0),4))
print('max absolute ice-series nonclosure',max(abs(vals[:,0]-(vals[:,3]+vals[:,4]))))
for k in ['greenland.csv','antarctica.csv','cu.txt','noaa.csv']:
 print(k,sha256(open(k,'rb').read()).hexdigest())
