import importlib.util
from scipy.special import lpmv,gammaln
import numpy as np
from scipy.linalg import solve
s=importlib.util.spec_from_file_location('a','alias-audit.py');a=importlib.util.module_from_spec(s);s.loader.exec_module(a)
m=a.data(190)
lat,lon=m.lat_x.to_numpy(),m.lon_x.to_numpy()
theta=np.radians(90-lat);phi=np.radians(lon)
B=[]
mx=30
for l in range(mx+1):
 for k in range(-l,l+1):
  ma=abs(k)
  z=np.sqrt((2*l+1)/(4*np.pi)*np.exp(gammaln(l-ma+1)-gammaln(l+ma+1)))*lpmv(ma,l,np.cos(theta))
  f=1 if k==0 else np.sqrt(2)*(np.cos(k*phi) if k>0 else np.sin(-k*phi))
  B.append(f*z)
V=np.array(B).T
A=a.makeA(lat,lon,mx)
assert np.max(abs(A-V))<2e-13
L,F=a.n['lm_arrays'](mx);ix=np.where((L==2)&(abs(F)==1))[0]
lam=3.*L*(L+1);lam[0]=3.
Y=(m.state_y-m.state_x).to_numpy()
direct=solve(V.T@V+np.diag(lam),V.T@Y,assume_a='pos')
calc=(V@solve(V.T@V+np.diag(lam),np.eye(len(L))[:,ix],assume_a='pos')).T@Y
assert np.allclose(calc,direct[ix],atol=1e-12)
print('Independent real harmonic and direct ridge replay',np.max(abs(A-V)),flush=True)
for filtered,mx in [(False,30),(False,45),(True,45),(False,55)]:
 print('sensitivity',filtered,mx,flush=True)
 a.alias(a.data(190,filtered),190,mx=mx,B=1024)
