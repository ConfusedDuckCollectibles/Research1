from bao import *
a=.92; q,w,e=Q(a,True); v=d+L@w
g=H@v; m=np.empty(n);m[0]=(M@v)[0]
m[1:]=m[0]+np.cumsum(dz*(g[:-1]+g[1:])/(2*a))
u=np.stack([m,g],axis=1).ravel()
u=.97*v+.03*u # moves into strict interior without consuming 95% data radius
x=np.linalg.solve(L,u-d)
print('Explicit continuous C-infinity witness chi2',x@x,u.tolist())
assert x@x < chi2.ppf(.95,12)
g=H@u; m=M@u; zmean=(a*np.diff(m)/dz-g[1:])/(g[:-1]-g[1:])
assert np.all((zmean>0)&(zmean<1))
# Symmetric normalized bump for -dg/dt is C-infinity, supported in
# (mu-r,mu+r); the symmetry makes its first moment mu; g's mean follows
# by Fubini. The integrated relation also extends down to zero: alpha M0/z0 > G0;
# choose arbitrary larger G(0) and a similar bump.
gx=[]
for mu,gl,gr in zip(zmean,g[:-1],g[1:]):
 r=min(mu,1-mu)/2
 f=lambda t: np.exp(-1/max(1-((t-mu)/r)**2,np.finfo(float).tiny)) if abs(t-mu)<r else 0.
 area=quad(f,mu-r,mu+r,epsabs=1e-12)[0]
 mm=quad(lambda t:t*f(t),mu-r,mu+r,epsabs=1e-12)[0]/area
 gx.append(gr+(gl-gr)*mm)
assert np.allclose(gx,a*np.diff(m)/dz,atol=1e-10)
assert a*m[0]/z[0]>g[0]
print('Exact integral witness verified numerically by first moments',zmean)
def fit(k):
 A0=H[:-1]-H[1:]
 v0=Q(.92,True)[1]
 def vv(w):
  x=d+L@w; h=A0@x
  u=a*A@x
  return np.r_[H@x,h,k*dz-h,u-lo@x-h*h/(2*k),hi@x-u-h*h/(2*k)]
 def jj(w):
  h=A0@(d+L@w)
  return np.vstack((H,A0,-A0,a*A-lo-h[:,None]*A0/k,hi-a*A-h[:,None]*A0/k))@L
 s=minimize(lambda w:w@w,v0,jac=lambda w:2*w,constraints=[{'type':'ineq','fun':vv,'jac':jj}],method='SLSQP',options={'ftol':1e-11,'maxiter':1000})
 assert np.min(vv(s.x))>-1e-6
 return s.fun
for k in [8,10,12,13,14,15,20,30,60]:print('decay slope cap',k,'chi2',fit(k))
print('minimum slope cap for simultaneous 95% data ellipsoid',brentq(lambda k:fit(k)-chi2.ppf(.95,12),8,30))
