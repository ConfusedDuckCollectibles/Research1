import math,numpy as np
from scipy.optimize import minimize_scalar
from audit import response,cosm,y,s,f,g
from profile import v,ids,dm,de
p0=70.;b0=.67;d0=10.93;vh=v.copy();vh[ids]=p0*dm
cs=cosm(vh/299792.458);s0=s*s
M=(np.arange(12)!=0)*(~np.isin(np.arange(12),ids))
rng=np.random.default_rng(120405)
for emin in [1e3,3e3,1e4]:
 C=response(emin,1e6,ndec=np.rad2deg(de)); C=C/C[0]
 def problem(H,b,d):
  x=C*(f/f[0])**b*(np.where(np.arange(12)==0,d,cs/H)/d)**(2*b-2)
  q=.25**2+(2*(1-b)*250/vh)**2*M
  def terms(a):
   mu=a*x;V=s0+q*mu*mu;r=y-mu
   return mu,V,r
  def loss(a):
   _,V,r=terms(a);return (.5*(r*r/V+np.log(V))).sum()
  def score(a):
   mu,V,r=terms(a)
   return np.sum(-x*r/V + q*mu*x*(1/V-r*r/V**2))
  l,u=np.min(y/x)*1e-6,np.max(y/x)*1.01
  def root():
   p,q=l,u
   for _ in range(55):
    m=np.sqrt(p*q)
    if score(m)<0:p=m
    else:q=m
   return np.sqrt(p*q)
  def robust():
   yy=np.linspace(np.log(l),np.log(u),101); vals=[loss(np.exp(j)) for j in yy]
   cand=[vals[0],vals[-1]]
   for j in range(1,len(yy)-1):
    if vals[j]<=min(vals[j-1],vals[j+1]):
     cand.append(minimize_scalar(lambda t:loss(np.exp(t)),bounds=(yy[j-1],yy[j+1]),method='bounded',options={'xatol':1e-12}).fun)
   return min(cand)
  return x,terms,loss,score,root,robust
 for H in [49,70]:
  x,t,l,q,r,rb=problem(H,b0,d0)
  a=(x*y/s0).sum()/(x*x/s0).sum()
  for i in range(60):
   _,w,_=t(a);a=(x*y/w).sum()/(x*x/w).sum()
  m=r()
  fd=(l(a+1e-4)-l(a-1e-4))/(2e-4)
  assert abs(fd-q(a))<1e-7
  print(emin,H,'published iteration A, maximum A, score, delta-2ll',a,m,q(a),2*(l(a)-l(m)))
 er=0
 for i in range(300):
  H=rng.uniform(1,150); b=rng.uniform(.1,3); d=rng.uniform(8,14)
  x,t,l,q,r,rb=problem(H,b,d);er=max(er,l(r())-rb())
 print('largest loss gap if only one stationary point is sought (300 controls):',er)
