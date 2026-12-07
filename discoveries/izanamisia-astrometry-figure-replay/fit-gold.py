import numpy as np
from scipy.optimize import least_squares
from jplephem.spk import SPK
AU=149597870.7
K=SPK.open('de432s.bsp')
A=np.loadtxt('recovered-gold.txt');G=np.loadtxt('gold-phot.txt')
t,w,s,ux,uy=A.T; tg,g,sg=G.T
assert np.max(abs(t-tg))<.00001
ra,dec=np.deg2rad([281.488209538151,16.96680868263056])
east=np.array([-np.sin(ra),np.cos(ra),0.])
north=np.array([-np.cos(ra)*np.sin(dec),-np.sin(ra)*np.sin(dec),np.cos(dec)])
def earth(t,dt=0):
 j=2451545.+(t-2000)*365.25+dt
 e=-(K[0,3].compute(j)+K[3,399].compute(j))/AU
 return np.column_stack((east@e,north@e))
U=np.stack((ux,uy),axis=-1)
def fit(which=None,mass=None,dt=0,prior=False):
 if which is None:which=np.ones(len(t),bool)
 wt=t[which]-2016;wv=w[which];ws=s[which];wu=U[which];gv=g[which];gs=sg[which]
 P=earth(t[which],dt)
 L=np.column_stack((wu[:,0],wu[:,1],wt*wu[:,0],wt*wu[:,1],(wu*P).sum(1)))
 d0,s0=np.array([2016.5,.28,.65,.1,0.]),np.array([1.,1.,1.,1.,1.])
 def solve(p, output=False):
  t0,te,b,ph,pi=p
  e=np.array([np.cos(ph),np.sin(ph)])
  v=np.array([-e[1],e[0]])
  r=(wt+2016-t0)[:,None]/te*e+b*v-pi*P
  r2=np.sum(r*r,axis=1)
  Mag=-2.5*np.log10((r2+2)/np.sqrt(r2*(r2+4)))
  Gb=np.average(gv-Mag,weights=gs**-2)
  mr=(gv-Gb-Mag)/gs
  al=(r*wu).sum(1)/(r2+2)
  if mass is None:
   LL=np.column_stack((L,al));rhs=wv
  else:
   LL=L;rhs=wv-8.144*mass*pi*al
  lin=np.linalg.lstsq(LL/ws[:,None],rhs/ws,rcond=None)[0]
  ar=(rhs-LL@lin)/ws
  if output:
   theta=lin[-1] if mass is None else 8.144*mass*pi
   return theta,theta/(8.144*pi),Gb,lin,float(mr@mr),float(ar@ar)
  if prior:
   return np.r_[mr,ar,50*min(0,lin[4]),50*min(0,lin[-1]) if mass is None else 0]
  return np.r_[mr,ar]
 best=None
 for ph in np.linspace(-np.pi,np.pi,10,endpoint=False):
  for sign in (-1,1):
   p=np.array([2016.60,.285,sign*.60,ph,.103])
   R=least_squares(solve,p,bounds=([2016,.09,-2,-10,.001],[2017.1,.9,2,10,.8]),max_nfev=400)
   c=np.dot(R.fun,R.fun)
   # positive Einstein radius is necessary in full fit.
   val=solve(R.x,True)
   if val[0]<=0:continue
   if best is None or c<best[0]:best=c,R.x,val
 return best
for mass in (None,2,3,4,5.44,7):
 o=fit(mass=mass)
 print('entire approx ephemeris','fixed mass',mass,'best',o,flush=True)
for m in (2015,2016,2017,2018,2019):
 print('deleting calendar year',m,fit(t.astype(int)!=m),flush=True)
for days in (-2,2):
 print('ephemeris shift',days,fit(dt=days),flush=True)
