#!/usr/bin/env python3
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.stats import chi2
from scipy.integrate import quad
rows=[(float(z),float(v),l) for z,v,l in [r.split() for r in Path('mean.txt').read_text().splitlines() if not r.startswith('#')]]
ix=sorted([i for i,x in enumerate(rows) if x[2] in ('DM_over_rs','DH_over_rs')],key=lambda i:(rows[i][0],rows[i][2]!='DM_over_rs'))
z=np.array([rows[i][0] for i in ix[::2]])
assert all(rows[i][0]==rows[j][0] for i,j in zip(ix[::2],ix[1::2]))
d=np.array([rows[i][1] for i in ix]); C=np.loadtxt('cov.txt')[np.ix_(ix,ix)]
L=np.linalg.cholesky(C); n=len(z); dz=np.diff(z)
M=np.eye(2*n)[::2]; H=np.eye(2*n)[1::2]
A=np.diff(M,axis=0)
lo=dz[:,None]*H[1:]; hi=dz[:,None]*H[:-1]
m=A@d; GL=lo@d; GH=hi@d
print('bins',z); print('D_M diff',m)
print('central-data interval bounds',list(zip(GL/m,GH/m)))
def Q(alpha, alt=False):
  E=np.vstack((alpha*A-lo,hi-alpha*A,H))
  t=E@d; B=E@L
  if alt:
   # Independent scaled primal solver.
   v=minimize(lambda w:w@w,np.zeros(2*n),jac=lambda w:2*w,
      constraints=[{'type':'ineq','fun':lambda w:B@w+t,'jac':lambda w:B}],
      method='SLSQP',options={'ftol':1e-12,'maxiter':500})
   assert v.success or np.min(B@v.x+t)>-1e-7
   return v.fun,v.x,np.min(B@v.x+t)
  else:
   K=B@B.T
   sol=minimize(lambda u: .5*u@K@u+t@u,np.zeros(len(t)),
       jac=lambda u:K@u+t,bounds=[(0,None)]*len(t),method='L-BFGS-B',
       options={'ftol':1e-14,'gtol':1e-10,'maxiter':3000})
   w=B.T@sol.x
   assert np.min(E@(d+L@w))>-1e-6
   return w@w,w,np.min(E@(d+L@w))
def ramp(alpha):
  E=alpha*A-(lo+hi)/2
  r=E@d
  return r@np.linalg.solve(E@C@E.T,r)
for a in [.90,.92,.95,1,1.05,1.1]:
 q,w,e=Q(a);qp,wp,ep=Q(a,True)
 assert abs(q-qp)<1e-6 and np.max(np.abs(w-wp))<2e-5
 print('alpha',a,'profile distance',q,'chi12 conservative p',chi2.sf(q,12),'trap conditional chi5 p',chi2.sf(ramp(a),5),'trap chi2',ramp(a))
from scipy.optimize import minimize_scalar
s=minimize_scalar(ramp,bounds=(.7,1.3),method='bounded'); f=s.fun; m0=s.x
print('trapezoid profile estimate',m0,'minimum chisq',f,'profile 95% range',[brentq(lambda a:ramp(a)-f-chi2.ppf(.95,1),a,b) for a,b in [(.7,m0),(m0,1.3)]])
R=chi2.ppf(.95,len(d))
print('monotone no-smoothing 95% ellipsoid inversion',[brentq(lambda a:Q(a)[0]-R,a,b) for a,b in [(.5,.95),(1,1.7)]])
# Witness for alpha=.92: positive continuous monotone g between endpoints, choose
# each power so the integral hits the exact alpha-scaled transverse increment.
a=.92; _,w,_=Q(a,True)
v=d+L@w
mt=M@v; gt=H@v
for zl,zu,ml,mr,gl,gr in zip(z[:-1],z[1:],mt[:-1],mt[1:],gt[:-1],gt[1:]):
 t=a*(mr-ml)/(zu-zl); mix=(t-gr)/(gl-gr)
 print('witness interval',zl,zu,gl,gr,t,'interior mix',mix)
 if 1e-6<mix<1-1e-6:
  p=1/mix-1
  q=quad(lambda u:gr+(gl-gr)*(1-u)**p,0,1)[0]
  assert abs(q-t)<1e-7
