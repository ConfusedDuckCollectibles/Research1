import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root, least_squares
from svg import parse
import sys
Ecc=float(sys.argv[1])
from math import pi
P=np.array([9.4883,9.4835]); T=np.array([3351.5788,3346.7031])
mid=(np.mean(T)+3.25*np.mean(P)); n=2*pi/np.mean(P)
mu=8.6029e-5
mm=mu*np.array([10.13,11.69])/21.82
window,reported,errors=parse()
ang0=(mid-T)*2*pi/P
def model(t,Y):
 x=Y[:4].reshape(2,2); v=Y[4:]
 R=np.linalg.norm(x,axis=1); D=x[::-1]-x; d=np.linalg.norm(D[0])
 a=-(1+mm[:,None])*x/R[:,None]**3+mm[::-1,None]*(D/d**3-x[::-1]/R[::-1,None]**3)
 return np.concatenate([v,a.ravel()])
def init(ang,op):
 e=np.array([Ecc,Ecc]); w=np.array([np.pi/2,-np.pi/2])
 om=2*pi/op/n
 R=((1+mm)/om**2)**(1/3)
 M=ang-w; E=M.copy()
 for _ in range(8): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 u=R*np.stack([np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)])
 v=R*om/(1-e*np.cos(E))*np.stack([-np.sin(E),np.sqrt(1-e*e)*np.cos(E)])
 def rotate(p):return np.stack([np.cos(w)*p[0]-np.sin(w)*p[1],np.sin(w)*p[0]+np.cos(w)*p[1]],axis=1)
 pos=rotate(u);vel=rotate(v)
 return np.r_[pos.ravel(),vel.ravel()]
def ev1(t,y):return y[1]
def ev2(t,y):return y[3]
def seq(x,tol=2e-10,raw=False):
 y=init(ang0+x[:2]*n,P+x[2:])
 times=[[],[]]
 for t1 in [-45,45]:
  s=solve_ivp(model,[0,t1*n],y,events=[ev1,ev2],rtol=tol,atol=tol*.08,max_step=.58,method='DOP853')
  for j,a in enumerate(s.t_events):
   times[j].extend(mid+a[s.y_events[j][:,2*j]>0]/n)
 X=np.array([[min(times[j],key=lambda q:abs(q-t)) for t in window[:,j]] for j in range(2)]).T
 off=X-window
 b=np.array([np.polyfit(np.arange(7)-3,off[:,j],1) for j in range(2)])
 if raw:return X, b
 return np.r_[b[:,1],b[:,0]]

sigma=errors.mean(axis=2)
def res(x):
 calc,_=seq(x,raw=True)
 return ((calc-window)*1440/sigma).ravel()
fit=least_squares(res,np.r_[[2*Ecc/n,-2*Ecc/n],np.zeros(2)],diff_step=1e-4,xtol=1e-9,gtol=1e-6)
print('epic SVG conditioned',Ecc,fit.success,'chisq',sum(res(fit.x)**2),'phase',np.rad2deg((ang0[0]-ang0[1]+(fit.x[0]-fit.x[1])*n)%(2*pi)), 'params',fit.x)
assert fit.success

mass=np.r_[1,mm]
rel=init(ang0+fit.x[:2]*n,P+fit.x[2:])
xy=np.vstack([np.zeros(2),rel[:4].reshape(2,2)])
vv=np.vstack([np.zeros(2),rel[4:].reshape(2,2)])
xy-=np.sum(mass[:,None]*xy,axis=0)/mass.sum()
vv-=np.sum(mass[:,None]*vv,axis=0)/mass.sum()
def bary(t,Y):
 p=Y[:6].reshape(3,2); q=Y[6:]
 a=np.zeros_like(p)
 for i,j in [(0,1),(0,2),(1,2)]:
  d=p[j]-p[i];g=d/(d@d)**1.5
  a[i]+=mass[j]*g;a[j]-=mass[i]*g
 return np.r_[q,a.ravel()]
def mlong(r,v,G):
 Q=np.linalg.norm(r,axis=1)
 vv=np.sum(v*v,axis=1);rv=np.sum(r*v,axis=1)
 a=1/(2/Q-vv/G)
 EV=((vv-G/Q)[:,None]*r-rv[:,None]*v)/G
 ec=np.linalg.norm(EV,axis=1)
 E=np.arctan2(rv/np.sqrt(G*a),1-Q/a)
 long=np.arctan2(EV[:,1],EV[:,0])+E-ec*np.sin(E)
 near=ec<1e-11;long[near]=np.arctan2(r[near,1],r[near,0])
 return long
R=solve_ivp(bary,[0,3000*n],np.r_[xy.ravel(),vv.ravel()],method="RK45",rtol=2e-10,atol=1.5e-11,max_step=.18)
x=R.y[:6].T.reshape(-1,3,2);v=R.y[6:].T.reshape(-1,3,2)
m= [mlong(x[:,j]-x[:,0],v[:,j]-v[:,0],1+mm[j-1]) for j in (1,2)]
z=np.rad2deg(np.remainder(m[0]-m[1],2*pi))
print('bary RK45 mean longitude range',z.min(),z.max(),'crossings',sum(np.diff(z>180)!=0),'multi-cycle',np.quantile(z,[0,.05,.5,.95,1]))
