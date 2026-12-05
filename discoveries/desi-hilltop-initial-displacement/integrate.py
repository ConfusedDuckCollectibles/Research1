import numpy as np
from scipy.integrate import solve_ivp
from math import log,exp,sqrt
m=2950.
V0,v=2.27,10**(-1.41)
def V(p):return V0-.5*m*p*p+.25*m/v**2*p**4
def force(p):return m*p-m/v**2*p**3
def H(a,p,u):return sqrt(.32/a**3+9e-5/a**4+(u*u/2+V(p))/3)
pinit=10**(-46.1)
for ai in [1e-2,1e-3,1e-4]:
 def ef(N,w):
  p,u=w; h=H(exp(N),p,u)
  return [u/h,-3*u+force(p)/h]
 one=solve_ivp(ef,[log(ai),0],[pinit,0.],method='DOP853',rtol=1e-10,atol=1e-60)
 def proper(t,w):
  a,p,u=w; h=H(a,p,u)
  return [a*h,u,-3*h*u+force(p)]
 def stop(t,w):return w[0]-1
 stop.terminal=True
 two=solve_ivp(proper,[0,1.2],[ai,pinit,0.],method='RK45',rtol=1e-9,atol=[1e-12,1e-60,1e-60],events=stop)
 p,u=one.y[:,-1]; a,pp,uu=two.y[:,-1]
 assert abs(a-1)<1e-10 and abs(pp/p-1)<2e-6 and abs(uu/u-1)<2e-6
 assert p<1e-19 and V(p)==V0
 print(ai,p,pp,u,uu,V(p),H(1,p,u))
