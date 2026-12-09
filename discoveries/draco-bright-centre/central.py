"""Direct test of Draco's bright-tracer centre using Gaia DR3, not HSC completeness."""
import numpy as np
from scipy.stats import binomtest
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
 from probe import x,G,col,z,pr,xy,u0,m1,m2
center=(260.0684,57.9185)
R=np.linalg.norm(xy(x,center),axis=1)
outer=u0[(R[u0]>=6)&np.isfinite(col[u0])&(G[u0]>=16.5)&(G[u0]<19.6)]
color_fit=np.polyfit(G[outer],col[outer],1)
# Robustly refit after rejecting horizontal-branch and gross outliers.
for i in range(5):
 good=abs(col[outer]-np.polyval(color_fit,G[outer]))<.16
 color_fit=np.polyfit(G[outer][good],col[outer][good],1)
delta=col-np.polyval(color_fit,G)
print('fitted color locus from spectroscopic stars outside 6 arcmin',color_fit)
qual=pr&(x['ruwe']<1.4)&(z<6)
t=(G>=16.5)&(G<20.25)&(abs(delta)<.18)
bins=np.array([0.,1,2,3,4,5,6,8,10,12,16,20,30,40,46])
centres=[('Munoz',center),('alternative',(260.0517,57.9153))]
def compare(r,r0,r1):
 n=np.sum(r<=r0); m=np.sum((r>r0)&(r<=r1))
 p=(r0/r1)**2
 if n+m==0:return n,m,np.nan,(np.nan,np.nan),np.nan
 qu=binomtest(n,n+m,p=p)
 fall=n/(max(m,1))*(r1*r1/r0**2-1)
 ci=qu.proportion_ci(method='exact')
 f=lambda x:x/(1-x)*(1/p-1) if x<1 else float('inf')
 return int(n),int(m),fall,(f(ci.low),f(ci.high)),qu.pvalue
def stats_pick(name,ix,r):
 rr=r[ix]
 print(name,len(rr),'profile',np.histogram(rr,bins)[0].tolist())
 for cut in (1,2,3,4):
  n,m,d,ci,p=compare(rr,cut,2*cut)
  print(f'  {cut}/{2*cut} arcmin: {n}/{m} central-to-annular density {d:.3f}, 95% {ci[0]:.3f}–{ci[1]:.3f}, flat p={p:.6f}')
ids=np.arange(len(G))
for tag,c in centres:
 print('centre',tag,c)
 r=np.linalg.norm(xy(x,c),axis=1)
 for name,ix in [('Gaia RGB <19.5',qual&t&(G<19.5)),
                 ('Gaia RGB <20.25',qual&t),('Gaia astrometry all colors',qual),
                 ('Geha spectroscopy',np.isin(ids,m1)),
                 ('Walker spectroscopy',np.isin(ids,m2))]:
  stats_pick(name,ix,r)
 print('Gaia RGB thickness sensitivity at 3/6 arcmin')
 for w in (.12,.18,.24):
  ix=qual&(G>=16.5)&(G<20.25)&(abs(delta)<w)
  print(w,compare(r[ix],3,6))
