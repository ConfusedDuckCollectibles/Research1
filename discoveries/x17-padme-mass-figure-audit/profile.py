import hashlib
import fitz
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.special import voigt_profile
p=fitz.open('fit.pdf')[4]
d=p.get_drawings()
def poly(d):
 a,b=[],[]
 for k in d['items']:
  if k[0]=='l':
   a.append(tuple(k[1]));b.append(tuple(k[2]))
  elif k[0]=='c':
   c=np.array([tuple(t) for t in k[1:]])
   q=np.linspace(0,1,51)
   t=np.array([(1-q)**3,3*(1-q)**2*q,3*(1-q)*q**2,q**3]).T @ c
   a.extend(t[:-1]);b.extend(t[1:])
  else: raise Exception(k)
 a,b=np.array(a),np.array(b)
 def at(m):
  x=331.532+(m-16.2)*203.131
  ok=((a[:,0]<x)&(b[:,0]>=x))|((b[:,0]<x)&(a[:,0]>=x))
  assert np.sum(ok)>=2,(x,m,np.sum(ok))
  y=(a[ok,1]+((x-a[ok,0])/(b[ok,0]-a[ok,0]))*(b[ok,1]-a[ok,1]))
  # x through a filled vector stroke: average the two opposing boundaries.
  return (490.547-(max(y)+min(y))/2)/12.8526
 return at
m=np.arange(16.32,17.134001,.0005)
def curve(i,ms):return np.array([poly(d[i])(x) for x in ms])
blue=curve(121,m); mg=np.arange(16.705,17.05,.0005);green=curve(133,mg)
ren=curve(121,mg)+(mg-16.9)**2/(.02**2+.05**2);ren-=min(ren)
print('text-only Gaussian cannot reproduce the green curve: RMS delta-chi-square',np.sqrt(np.mean((green-ren)**2)))
v=np.genfromtxt('observations.csv',names=True,delimiter=',')
x=v['energy_mev']; ee=v['sigma']; z=v['gR']; sc=v['scan']
def network(sep,mult,bs):
 B=np.c_[np.ones(len(x)),x-16.90]
 if sep:B=np.c_[B*(sc==1)[:,None],B*(sc==2)[:,None]]
 Z=B/ee[:,None]; rng=np.linalg.qr(Z)[0]
 R=z/ee-rng@(rng.T@(z/ee))
 eb=x**2/(2*.51099895)-.51099895
 ex=m**2/(2*.51099895)-.51099895
 u=voigt_profile(eb[:,None]-ex,bs*ex,1.725*mult)/ee[:,None]
 u=u-rng@(rng.T@u)
 a=np.maximum(0,R@u)
 return a*a/np.sum(u*u,axis=0)
def report(s,l):
 i=np.argmin(l)
 print(s,'best',round(m[i],5),'q17.10 delta',round(np.interp(17.1,m,l)-l[i],4), 'chi at 17.07',round(np.interp(17.07,m,l)-l[i],4))
 for h in [1,4,9]:
  yes=np.flatnonzero(l-l[i]<h)
  starts=[j for j in yes if j-1 not in yes];ends=[j for j in yes if j+1 not in yes]
  print(h,[(round(m[a],5),round(m[b],5)) for a,b in zip(starts,ends)])
report('nuclear Fig2 solid blue',blue)
report('stated two-term Gaussian input',blue+(m-16.9)**2/(.02**2+.05**2))
report('effective three-term Gaussian input',blue+(m-16.9)**2/(.02**2+.05**2+.025**2))
for se in (False,True):
 for k in (.5,1.):
  prof=network(se,k,.0025)
  for j in (0,.05):
   # Marginal and profiled common mass calibration: a sensitivity per convention, not exact PADME refit.
   if j>0:
    zz=gaussian_filter1d(np.exp(.5*prof), j/.0005,mode='nearest')
    if not np.all(zz>=1.): raise RuntimeError
    cal=2*np.log(zz)
    calc=np.max(prof[None,:]-((m[:,None]-m[None,:])/j)**2,axis=1)
   else:cal=calc=prof
   report(f'profile nuisance sep={se} HWHM={1.725*k} cal={j}',blue-calc)
   if j:report(f'marginal nuisance sep={se} HWHM={1.725*k} cal={j}',blue-cal)
print(hashlib.sha256(open('fit.pdf','rb').read()).hexdigest())
