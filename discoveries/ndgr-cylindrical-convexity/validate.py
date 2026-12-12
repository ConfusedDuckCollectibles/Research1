"""Direct ODE and slopes check for the response used in predict.py."""
import numpy as np
from scipy.integrate import solve_ivp
from predict import transit
from scipy.special import i0,k0,i1,k1
from pathlib import Path
for label in ['NGC2403','DDO154','NGC3198','CamB','NGC3109','UGC01281','ESO563-G021']:
 r,v,s,g,d,b=np.loadtxt('rot/'+label+'_rotmod.dat').T[:6]
 B=np.c_[g*abs(g),d*d,b*b]
 for m in [1.,3.47,10.]:
  L=m*r[-1];K,f,h=transit(r,B,L)
  def deriv(t,y):
   src=np.array([np.interp(t,r,B[:,i]) for i in range(3)])
   return np.r_[y[3:],(y[:3]+src)/(t*L)]
  # Integrate each catalogue interval separately, independent of Green quadrature.
  Y=[np.zeros(6)]
  for x0,x1 in zip(r[:-1],r[1:]):
   sol=solve_ivp(deriv,(x0,x1),Y[-1],rtol=2e-12,atol=1e-11)
   Y.append(sol.y[:,-1])
  Y=np.asarray(Y)[:,:3]
  err=np.max(abs(Y-(K-B)))/max(1.,np.max(abs(Y)))
  assert err<4e-9,(label,m,err)
  x=2*np.sqrt(r/L);q=-.27
  y0=[(f+q*h)[0],2*(i0(x[0])-q*k0(x[0]))/L]
  hom=solve_ivp(lambda t,y:[y[1],y[0]/(t*L)],(r[0],r[-1]),y0,t_eval=r,rtol=2e-12,atol=1e-11).y[0]
  assert np.max(abs(hom-f-q*h))<1e-9
  print(label,m,err)
