from cases import *
import numpy as np
from scipy.integrate import solve_ivp
t=np.load('truth.npz');x=t['x'][12:16,100::49].reshape(-1,8);y=t['y'][12:16,100::49].reshape(-1,256)
zz=np.zeros_like(x);a=[]
for i in range(8):
 z=zz.copy();z[:,i]=1
 q=tangent(x,y,z).reshape(-1,8,32)[:,i].mean(-1)
 b=((held(x+.001*z,y)-held(x-.001*z,y))/.002).reshape(-1,8,32)[:,i].mean(-1)
 assert np.max(abs(q-b))<3e-11
 a.append(q)
 if i in (0,1,7):
  for k in (0,49,149):
   def f(X):
    sol=solve_ivp(lambda _,Y:dy(X,Y),[0,.005],y[k],method='DOP853',rtol=1e-12,atol=1e-13)
    return sol.y[:,-1].reshape(8,32)[i].mean()
   exact=(f(x[k]+.001*z[k])-f(x[k]-.001*z[k]))/.002
   assert abs(exact-q[k])<2e-9
a=np.stack(a,-1);print('truth mean / interval',a.mean(),np.quantile(a,[0,.01,.5,.99,1]),'matched integrated tangent, finite difference and adaptive RK')
