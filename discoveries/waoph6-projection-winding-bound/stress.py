"""Forward models of the changing image-space spiral crest."""
import numpy as np
from scipy.optimize import differential_evolution
from geometry import cases,simulated_shear,shear,true
# Two independently sourced physical orientations: joint fit and gas fit.
for label,ph in [('joint',true),('gas',(47.56,174.80))]:
 for name,ps in cases.items():
  m=[]
  for kind in (0,1):
   low=min(simulated_shear(ps,k,phi,kind,ph) for k in (11.5,-11.5)
          for phi in np.arange(0,360,1.))
   high=max(simulated_shear(ps,k,phi,kind,ph) for k in (11.5,-11.5)
           for phi in np.arange(0,360,1.))
   m.append([round(low,4),round(high,4)])
  print(label,name,'orientation-only apparent shear',m[0],
        'range of spurious shift on genuine Keplerian winding',m[1],flush=True)
# Allow both wind directions and 10–20 degree arm pitches; vary rotation angle
# and the common orientation. This is a numerical sensitivity test, not an
# interval or a confidence level.
for name,ps in cases.items():
  out=[]
  for kind in (0,1):
    for sign in (1,-1):
      fun=lambda v:-abs(simulated_shear(ps,sign*v[0],v[1],kind,v[2:4],v[4]))
      opt=differential_evolution(fun,[(10,20),(0,360),(47,48),(173,175),(0,10)],
                                 seed=5415,popsize=8,tol=1e-6)
      out.append(-opt.fun)
  print(name,'maximum shifts for rigid +/- pitch, Keplerian +/- pitch:',
        np.round(out,5).tolist(),'vs true shear',shear,flush=True)
