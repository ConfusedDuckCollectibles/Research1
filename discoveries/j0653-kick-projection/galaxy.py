import numpy as np
from scipy.special import gammainc
from math import *
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
# Axes +X toward Galactic anticenter at Sun, +Y Galactic rotation, +Z north.
# Velocities in km/s, positions kpc, integration time Myr.
Q=np.diag([-1,1,1])@np.array([[-.0548755604,-.8734370902,-.4838350155],[.4941094279,-.4448296300,.7469822445],[-.8676661490,-.1980763734,.4559837762]])
ra=radians(15*(6+53/60+4.57459/3600)); dec=radians(4+43/60+16.349/3600)
n=Q@np.array([cos(dec)*cos(ra),cos(dec)*sin(ra),sin(dec)])
u=Q@np.array([-sin(ra),cos(ra),0])
w=Q@np.array([-sin(dec)*cos(ra),-sin(dec)*sin(ra),cos(dec)])
# MWPotential2014 (Bovy 2015), using the input reference scale of 8 kpc, 220 km/s.
rref=8.; vref=220.; A=3.; D=.28; rc=1.9; rs=16.
gm_b=.05*vref**2*rref/gammainc(.6,(rref/rc)**2)
def m_n(y): return np.log1p(y)-y/(1+y)
gm_n=.35*vref**2*rref/m_n(rref/rs)
gm_d=.60*vref**2*(rref**2+(A+D)**2)**1.5/rref**2
k=.001022712165
Sun=np.array([8.122,0,.0208])
def acceleration(p):
 x,y,z=np.moveaxis(p,-1,0)
 zprime=np.sqrt(z*z+D*D)
 r=np.sqrt(x*x+y*y+z*z)
 bulge=-(gm_b*gammainc(.6,(r/rc)**2)+gm_n*m_n(r/rs))/r**3
 disk=-gm_d/(x*x+y*y+(A+zprime)**2)**1.5
 return p*bulge[...,None]+np.stack((x,y,z*(A+zprime)/zprime),axis=-1)*disk[...,None]
def vcirc(p):
 R=np.hypot(*p[...,:2].T)
 x,y,z=np.moveaxis(p,-1,0)
 cv=np.sqrt(-R*acceleration(np.stack((R,R*0,R*0),axis=-1))[...,0])
 return np.stack((-y*cv/R,x*cv/R,z*0),axis=-1)
Vsun=vcirc(Sun)+np.array([-11.1,12.24,7.25])
def init(d,vr):
 vr=np.asarray(vr)
 return (Sun+d*n+vr[...,None]*0,
         Vsun+4.74047*d*(-10*u-4*w)+vr[...,None]*n)
def grid(d,vr,age=1000,step=.25):
 p,v=init(d,vr)
 N=round(age/step); h=-age/N*k
 for _ in range(N):
  v+=h/2*acceleration(p)
  p+=h*v
  v+=h/2*acceleration(p)
 return p,v
def precise(d,vr,age=1000):
 p,v=init(d,vr)
 def rhs(t,y): return np.r_[k*y[3:],k*acceleration(y[:3])]
 y=solve_ivp(rhs,[0,-age],np.r_[p,v],rtol=1e-10,atol=1e-10,max_step=3).y[:,-1]
 return y[:3],y[3:]
