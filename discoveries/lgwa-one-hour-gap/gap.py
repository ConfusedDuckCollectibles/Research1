import argparse
import numpy as np
from datetime import datetime,timedelta,timezone
from scipy.interpolate import CubicSpline
from pathlib import Path
DAY=86400.
def from_horizons():
 s=Path('moon.txt').read_text().split('$$SOE')[1].split('$$EOE')[0]
 d=np.array([[float(x) for x in l.split(',')[2:5]]+[float(l.split(',')[0])] for l in s.splitlines() if l.strip()])
 # Newtonian t(f) relative to Table 3 epoch; Horizons vectors are in TDB.
 gps=datetime(1980,1,6,tzinfo=timezone.utc)+timedelta(seconds=1420878140-18)
 jd=gps.timestamp()/DAY+2440587.5+69.184/DAY  # TDB-TT terms < 2 ms irrelevant here
 t=(d[:,3]-jd)*DAY
 ra,dec=2.3,.19
 basis=np.array([[-np.sin(ra),np.cos(ra),0],[-np.cos(ra)*np.sin(dec),-np.sin(ra)*np.sin(dec),np.cos(dec)]])
 return CubicSpline(t,d[:,:3]@basis.T), (t[0],t[-1])
def data(psd,n,cutoff=3.,f0=.027):
 ep,lim=from_horizons()
 edges=np.geomspace(f0,cutoff,n+1)
 f=np.sqrt(edges[1:]*edges[:-1])
 M=31.27178*4.925490947e-6
 t=(-5/256/M**(5/3))/(np.pi*f)**(8/3)
 assert lim[0]<t[0] and t[-1]<lim[1]
 fn,sn=np.loadtxt(psd).T
 noise=np.exp(np.interp(np.log(f),np.log(fn),np.log(sn)))
 # Leading-order inspiral amplitude squared ∝ f^(-7/3); constant antenna.
 w=np.diff(edges)*f**(-7/3)/noise
 return t,ep(t),f,w/w.sum()
def pieces(r,w):
 x,y=r.T
 v=w[:,None]*np.column_stack([np.ones(len(x)),x,y,x*x,x*y,y*y])
 return np.concatenate([np.zeros((1,6)),v.cumsum(axis=0)],axis=0)
def det(m):
 p,x,y,a,b,c=np.moveaxis(m,-1,0)
 return (a-x*x/p)*(c-y*y/p)-(b-x*y/p)**2
def solve(psd,n,cutoff=3.,gap=3600.):
 t,r,f,w=data(psd,n,cutoff)
 ends=np.append(np.arange(t[0]+gap,t[-1],300),t[-1]+1)
 a=t.searchsorted(ends-gap); b=t.searchsorted(ends)
 print(f'{psd}; cutoff={cutoff}; samples={n}; span={np.ptp(t)/DAY:.3f} d; gap={gap} s')
 for k in (0,2):
  weights=w*f**k
  weights/=weights.sum()
  r0=r-np.average(r,axis=0,weights=weights)
  pref=pieces(r0,weights)
  total=pref[-1]
  gm=pref[b]-pref[a]
  loss=gm[:,0]
  rel=np.sqrt(det(total)/det(total-gm))
  m=np.argmax(rel)
  print(f'f^{k}: worst={rel[m]:.8f}; gap ends {-ends[m]/3600:.6f} h before merger; weight loss={loss[m]:.6%}; last={rel[-1]:.8f}; weight only={1/(1-loss[m]):.8f}; 95th={np.quantile(rel,.95):.8f}')
  # Check via explicit re-centering and retained-row covariance at worst gap.
  keep=np.r_[0:a[m],b[m]:len(r)]
  q=weights[keep]
  C=np.cov(r[keep],aweights=q,rowvar=False,ddof=0)
  direct=np.sqrt(det(total)/np.linalg.det(C*q.sum()))
  assert np.isclose(direct,rel[m],atol=1e-9)
  # Periodic schedule: remove a single hour per solar day, sweeping minute phase.
  ph=(t%DAY)/3600.
  bin_edges=np.arange(1441)/60.
  parts=pieces(r0,weights)
  v=np.diff(parts,axis=0)
  bins=np.minimum(np.searchsorted(bin_edges,ph,side='right')-1,1439)
  hist=np.stack([np.bincount(bins,weights=v[:,i],minlength=1440) for i in range(6)],axis=1)
  prefD=np.concatenate([np.zeros((1,6)),np.tile(hist,(2,1)).cumsum(axis=0)],axis=0)
  sm=prefD[60:1500]-prefD[:1440]
  ratio=np.sqrt(det(total)/det(total-sm))
  print(f' periodic daily gap: min={min(ratio):.8f}; median={np.median(ratio):.8f}; max={max(ratio):.8f}; max geometry-only ratio={max(ratio*(1-sm[:,0])):.8f}')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,default=250000);a=p.parse_args()
 for q in ('LGWA_Nb_psd.txt','LGWA_Si_psd.txt'):
  for c in (3.,1.):solve(q,a.n,c)

def fit_nuisances(psd,n=250000):
 t,r,f,w=data(psd,n,3.)
 R=r-np.average(r,axis=0,weights=w*f*f)
 ends=np.append(np.arange(t[0]+3600,t[-1],300),t[-1]+1)
 lo,hi=t.searchsorted(ends-3600),t.searchsorted(ends)
 for variant in ('time','time+phase','time+phase+chirp mass'):
  columns=[f]
  if 'phase' in variant:columns.append(np.ones(len(f)))
  if 'mass' in variant:columns.append((f/.027)**(-5/3))
  # Project f*r onto the nuisance basis before building prefix sums. This
  # leaves the marginal Fisher matrix invariant and improves conditioning.
  N=np.column_stack(columns); S=f[:,None]*R
  ncol=N.shape[1]
  D=np.sqrt(w)[:,None]*N; Y=np.sqrt(w)[:,None]*S
  coef=np.linalg.lstsq(D,Y,rcond=None)[0]
  X=np.column_stack((D,Y-D@coef))
  prefix=np.zeros((len(X)+1,X.shape[1],X.shape[1]))
  for i in range(X.shape[1]):
   for j in range(i,X.shape[1]):
    prefix[1:,i,j]=np.cumsum(X[:,i]*X[:,j])
    if j!=i:prefix[1:,j,i]=prefix[1:,i,j]
  def fisher(M):
   u=M[...,:ncol,:ncol];v=M[...,:ncol,ncol:]
   return M[...,ncol:,ncol:]-v.swapaxes(-1,-2)@np.linalg.solve(u,v)
  full=prefix[-1]
  left=full-(prefix[hi]-prefix[lo])
  rat=np.sqrt(np.linalg.det(fisher(full))/np.linalg.det(fisher(left)))
  k=rat.argmax();keep=np.r_[0:lo[k],hi[k]:len(R)]
  # Verify each worst case using a direct least-squares refit on retained rows.
  Q=Y[keep]-D[keep]@np.linalg.lstsq(D[keep],Y[keep],rcond=None)[0]
  assert np.isclose(rat[k],np.sqrt(np.linalg.det(fisher(full))/np.linalg.det(Q.T@Q)),atol=5e-9)
  ph=(t%DAY)/60
  bins=np.minimum(ph.astype(int),1439)
  dail=np.zeros((1440,X.shape[1],X.shape[1]))
  for i in range(X.shape[1]):
   for j in range(i,X.shape[1]):
    dail[:,i,j]=np.bincount(bins,weights=X[:,i]*X[:,j],minlength=1440)
    if i!=j:dail[:,j,i]=dail[:,i,j]
  ext=np.concatenate([np.zeros_like(dail[:1]),np.tile(dail,(2,1,1)).cumsum(axis=0)],axis=0)
  daily=np.sqrt(np.linalg.det(fisher(full))/np.linalg.det(fisher(full-(ext[60:1500]-ext[:1440]))))
  print(psd,variant,f'worst={rat[k]:.8f}; last={rat[-1]:.8f}; end {-ends[k]/3600:.6f}h',
        f'daily median={np.median(daily):.8f}; daily max={max(daily):.8f}')

if __name__=='__main__':
 for q in ('LGWA_Nb_psd.txt','LGWA_Si_psd.txt'):fit_nuisances(q,a.n)
