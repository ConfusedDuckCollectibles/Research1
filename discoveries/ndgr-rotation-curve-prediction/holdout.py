import json,sys
from pathlib import Path
from scipy.special import iv,kv
from scipy.optimize import least_squares
from numpy.polynomial.legendre import leggauss
import numpy as np, warnings
def get(path):
    return np.loadtxt(path)
def v2(a,signed):
    return a*abs(a) if signed else a*a
Z=Path(__file__).resolve().with_name('sample.txt').read_text().split()
g=4.30091727e-6
a0=1.2e-10*3.085677581491367e19/1e6
S,W=leggauss(8)
def fit(a,cut,signed,model):
 r,v,E,G,D,B=a[:,:6].T
 scale=np.max(v[:cut])
 E=E/scale;v=v/scale
 T=np.stack([v2(k,signed)/scale**2 for k in (G,D,B)],axis=1)
 bulge=bool(np.any(B))
 nml=2 if bulge else 1
 def bary(x):
  return T@[1,x[0],x[1] if bulge else 0]
 rr=r[:-1,None]+np.diff(r)[:,None]*(S+1)/2
 wr=np.diff(r)[:,None]*W/2/rr
 t=T[:-1,None,:]+(T[1:]-T[:-1])[:,None,:]*(S+1)[None,:,None]/2
 if model=='cyl':
  def pred(x):
   l=10**x[nml]*r[-1]; a=10**x[nml+1]*v[cut-1]**2;q=x[-1]
   XX=2*np.sqrt(r/l); yy=2*np.sqrt(rr/l)
   g1=XX*iv(1,XX);g2=XX*kv(1,XX)
   A=t@[1,x[0],x[1] if bulge else 0]
   cum=lambda v:np.r_[0,np.cumsum(np.sum(v,axis=1))]
   y=.5*(g1*cum(yy*kv(1,yy)*A*wr)-g2*cum(yy*iv(1,yy)*A*wr))
   return bary(x)+y+a*(g1+q*g2)
  lo=[0,-3,-1];hi=[1,3,0];starts=[[0.6,-1,-.15],[.97,-1.8,-.03],[.2,-2.,-.15]]
 elif model=='mond':
  def pred(x):
   w=bary(x)
   q=np.maximum(w,1e-14);den=-np.expm1(-np.sqrt(q*scale*scale/(r*a0)))
   return np.where(w>0,q/den,w)
  lo=[];hi=[];starts=[[]]
 else:
  def pred(x):
   p,s=x[nml:];R=10**s
   z=r/R
   return bary(x)+4*np.pi*g*(10**p)*(R**3)*(np.log1p(z)-z/(1+z))/r/scale**2
  lo=[-3,np.log10(r[0]/30)];hi=[8,np.log10(30*r[-1])]
  starts=[[6,np.log10(r[-1]*.6)],[7,np.log10(r[-1]*.2)],[3,np.log10(r[-1]*3)]]
 def norm(x):
  p=pred(x)
  # Penalize mathematically invalid negative squared speeds.
  return np.where(p>=0,np.sqrt(np.maximum(p,0.)),-10*np.sqrt(np.maximum(-p,0.)))
 def loss(x):return (norm(x)[:cut]-v[:cut])/E[:cut]
 X=[least_squares(loss,[.5]*nml+list(s),bounds=([0]*nml+lo,[10]*nml+hi),max_nfev=70,ftol=1e-7,gtol=1e-7,xtol=1e-7) for s in starts]
 x=min(X,key=lambda z:z.cost).x
 d=(norm(x)-v)/E
 return list(map(float,[np.mean(d[:cut]**2),np.mean(d[cut:]**2),np.median(np.abs(d[cut:])),np.mean((norm(x)[cut:]-v[cut:])*scale),*x]))
if __name__=='__main__':
 keys=sorted(Z)
 signed='signed' in sys.argv
 cut_fraction=float(sys.argv[1]); noise=float(sys.argv[2])
 fn='holdout-results.jsonl'
 with open(fn,'w') as f:
  for name in keys:
   a=get(Path('sparc')/(name+'_rotmod.dat'))
   a[:,2]=np.hypot(a[:,2],noise)
   cut=int(len(a)*cut_fraction)
   w={m:fit(a,cut,signed,m) for m in ('cyl','nfw','mond')}
   print(json.dumps({'name':name,'n':len(a),'cut':cut,'fits':w},separators=(',',':')),file=f,flush=True)
 rows=[json.loads(line) for line in open(fn)]
 for m in ('cyl','nfw','mond'):
  z=np.array([a['fits'][m][:4] for a in rows])
  print(m,'median training/outer chi-squared, outer median abs residual in sigma, outer signed bias in km/s:',np.median(z,axis=0))
 for m in ('nfw','mond'):
  print('cyl beating',m,sum(a['fits']['cyl'][1]<a['fits'][m][1] for a in rows),'of',len(rows))
