from compare import *
from window import zz,Y,S
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from numpy.polynomial.legendre import leggauss
from scipy.signal import find_peaks
from scipy.special import gammaln
P=doc[4]
sample=[]
for d in P.get_drawings():
 if not d['color'] or abs((d['width'] or 0)-.4923)>.0001 or len(d['items'])!=1:continue
 t,a,b=d['items'][0]
 if t!='l' or a.x!=b.x or not(64<a.x<284):continue
 y=(a.y+b.y)/2
 x=(a.x-64.03271484375)*2.5/(284.89227294921875-64.03271484375)
 if 40<y<114:
  sample.append(('H',x,(80.05653-y)*5/(80.05653-63.15962),abs(a.y-b.y)*2.5/(80.05653-63.15962)))
 if 193<y<262 and a.x<85:
  sample.append(('D',x,(227.35269-y)*.2/(227.35269-216.08809),abs(a.y-b.y)*.1/(227.35269-216.08809)))
assert len([q for q in sample if q[0]=='H'])==14
assert len([q for q in sample if q[0]=='D'])==22
sample.extend(zip(['V']*len(zz),zz,Y,S))
gf=lambda z: -H*ez(z)*fz(z)*Gr(z)/(1+z)
gis=CubicSpline(Zr,gf(Z)).antiderivative()
szi=CubicSpline(Zr,Z)
ga,gw=leggauss(24)
gx=(ga+1)/2;gw=gw/2
rlist=[];jlist=[]
for mode in ('point','sphere','lightcone'):
 xs=[];ws=[];jl=[]
 for kind,z,y,s in sample:
  r=R(z)
  if kind in ('H','D'):
   xs.append(np.array([r]));ws.append(np.array([-H*fz(z)*Gr(z)/3 if kind=='H' else Gr(z)]))
  else:
   x=gx*r
   if mode=='point': w=gf(z)*gw*x*x/r
   if mode=='sphere': w=gf(z)*3*gw*x*x*(r-x)/r**2
   if mode=='lightcone': w=3*gw*x*x*(gis(r)-gis(x))/r**2
   xs.append(x);ws.append(w)
 starts=np.r_[0,np.cumsum([len(x) for x in xs])]
 N=len(ws);M=int(starts[-1]);A=np.zeros((N,M))
 for i,w in enumerate(ws):A[i, starts[i]:starts[i+1]]=w
 x=np.concatenate(xs)
 distances=abs(x[:,None]-x[None,:])
 y=np.array([q[2] for q in sample])
 er=np.array([q[3] for q in sample])
 vs=np.array([q[0]=='V' for q in sample]); ds=np.array([q[0]=='D' for q in sample]); hs=~(vs|ds)
 def K(dist,amp,length):
  q=dist/length
  return amp**2*np.exp(-3*q)*(1+3*q+27*q*q/7+18*q**3/7+27*q**4/35)
 for variant in ('fixed_like_paper','retuned','fixed_CFfloor100','fixed_hold_cf','fixed_hold_K','fixed_hold_H'):
  use=~(vs if variant=='fixed_hold_cf' else ds if variant=='fixed_hold_K' else hs if variant=='fixed_hold_H' else np.zeros(N,dtype=bool))
  e=er.copy()
  if variant=='fixed_CFfloor100':e[vs]=np.sqrt(e[vs]**2+100**2)
  W=A[use]/e[use,None]; yy=y[use]/e[use]
  def lik(p,keep=False):
   c=W@K(distances,*np.exp(p))@W.T+np.eye(len(W))
   F=cho_factor(c)
   alpha=cho_solve(F,yy)
   if keep:return alpha
   return .5*yy@alpha+np.log(F[0].diagonal()).sum()
  prm=np.log([.18,253.87])
  if variant=='retuned':
   fit=minimize(lik,prm,method='L-BFGS-B',bounds=[(np.log(.025),np.log(2)),(np.log(30),np.log(2500))]);prm=fit.x
  amp,l=np.exp(prm)
  alpha2=W.T@lik(prm,True)
  predicted=A@K(distances,amp,l)@alpha2
  zz0=np.arange(0,.501,.001)
  delta=K(abs(R(zz0)[:,None]-x[None,:]),amp,l)@alpha2
  h=-H*fz(zz0)*Gr(zz0)*delta/3
  Rde=1-om+ez(zz0)**2*h/H*(2+h/H)
  app=-1+(1+zz0)*CubicSpline(zz0,Rde).derivative()(zz0)/3/Rde
  peaks=find_peaks(h)[0]; pp=peaks[(peaks<130)&(peaks>10)]
  pp=list(zip(zz0[pp],h[pp]))
  out=[np.sum(((predicted-y)/e)[group]**2) for group in [hs,vs,ds]]
  ix={z:float(h[round(z/.001)]) for z in [0,.05,.1,.15,.2,.4]}
  sg=sum((app[1:]<-1)!=(app[:-1]<-1))
  print(mode,variant,'amp/length',np.round([amp,l],4),'chi2 H/CF/K',np.round(out,2),'h', {z:round(v,3) for z,v in ix.items()},'nearby peaks',pp,'min w within .15',round(float(app[:151].min()),3),'crossings <=.5',sg)
