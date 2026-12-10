import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root
from math import pi
P1,P2=9.4883,9.4835
P=(P1+P2)/2
f=np.array([10.13,11.69])/21.82
mu=8.6029e-5
n=2*pi/P
pol=lambda z:-np.cos(z)+1/np.sqrt(2-2*np.cos(z))
theta=np.radians(174.96)
speed=2*pi*(1/P2-1/P1)
SEP=np.sqrt(6*mu*n*n*(1.5-pol(theta)))
print('observed max abs rad/d',speed,'sep speed',SEP,'sep percent',speed/SEP,'dP sep min',SEP*P**2/(2*pi)*1440,'mass cutoff earth',21.82*(speed/SEP)**2)
print('angle max distance from opposition at fixed speed deg',180-np.degrees(brentq(lambda z:3*mu*n*n*(1.5-pol(z))-.5*speed**2, np.deg2rad(150),pi)))
def av(t,Y):
 z,w=Y
 return [w,-3*mu*n*n*(1-(2-2*np.cos(z))**-1.5)*np.sin(z)]
for a in [theta,np.deg2rad(178.5),pi]:
 for v in [speed,-speed]:
  s=solve_ivp(av,[0,3000],[a,v],rtol=3e-11,atol=3e-13,max_step=5); z=s.y[0]
  print('averaged',np.degrees(a),v,np.degrees([z.min(),z.max()]),max(abs(.5*s.y[1]**2+3*mu*n*n*pol(z)-(.5*v*v+3*mu*n*n*pol(a)))))
def init(theta,P1=P1,P2=P2):
 # Heliocentric circular osculating elements, G*Mstar=1, nbar=1.
 ang=np.array([theta,0.])
 mm=mu*f
 om=P/np.array([P1,P2])
 R=((1+mm)/om**2)**(1/3)
 pos=R[:,None]*np.stack([np.cos(ang),np.sin(ang)],axis=1)
 vel=(R*om)[:,None]*np.stack([-np.sin(ang),np.cos(ang)],axis=1)
 return np.concatenate([pos.ravel(),vel.ravel()])
def fun(t,Y):
 x=Y[:4].reshape(2,2); v=Y[4:]
 R=np.linalg.norm(x,axis=1); D=x[::-1]-x; d=np.linalg.norm(D[0])
 mm=mu*f
 acc=-(1+mm[:,None])*x/R[:,None]**3+mm[::-1,None]*(D/d**3-x[::-1]/R[::-1,None]**3)
 return np.concatenate([v,acc.ravel()])
for a in [theta, np.deg2rad(178.5),pi]:
 for tol in [2e-9,2e-11]:
  s=solve_ivp(fun,[0,3000*n],init(a),rtol=tol,atol=tol*.08,method='DOP853',max_step=.6)
  x=s.y[:4].T.reshape(-1,2,2)
  angle=np.remainder(np.arctan2(x[:,0,1],x[:,0,0])-np.arctan2(x[:,1,1],x[:,1,0]),2*pi)
  print('nbody',np.degrees(a),tol,np.degrees([angle.min(),angle.max()]),'nfev',s.nfev)
