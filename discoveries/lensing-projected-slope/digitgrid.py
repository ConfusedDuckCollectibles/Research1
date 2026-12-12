import numpy as np
from extract import trace
from scipy.interpolate import PchipInterpolator
for z,fn in [(.123,'cm_B1938_A.png'),(.222,'cm_J0946_H_z0.222.png'),(.243,'cm_J0946_H_z0.222.png')]:
 x=np.linspace(7,13,901); p=x<=11.8
 f=trace(fn)
 for i,ms in enumerate((.961,1.8,2.3)):
  yes=f[i](x[p])
  cc=np.r_[yes,np.interp(x[~p],[x[p][-1],13],[yes[-1],.746 if z==.123 else .720])]
  for sl in (.9,):
   np.savez(f'digit-5-{ms}-{z}.npz',logm=x,c=cc,n=10**(-sl*x))
