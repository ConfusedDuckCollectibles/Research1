"""Independent NFW projection from the 3-D density, not the closed expression."""
import math
import numpy as np
from scipy.integrate import quad
from nfw import D,lens,morph
def projection(x):
 def r(z):return math.hypot(x,z)
 def den(z):
  t=r(z)
  return 1/(t*(1+t)**2)
 s=quad(den,0,np.inf,epsabs=1e-11,epsrel=1e-11)[0]
 d=quad(lambda z:-(x/r(z))**2*den(z)*(1+2*r(z)/(1+r(z))),0,np.inf,
        epsabs=1e-11,epsrel=1e-11)[0]
 # Shell fraction lying inside the projected cylinder.
 extra=quad(lambda t:(x/t)**2/(1+math.sqrt(1-(x/t)**2))*t/(1+t)**2,
            x,np.inf,epsabs=1e-11,epsrel=1e-11)[0]
 g=quad(lambda t:t/(1+t)**2,0,x,epsabs=1e-11,epsrel=1e-11)[0]+extra
 return g,d/s,x*x*s/g-2
for x in (.005,.015,.03,.1,.3,.7,1.,1.2,3.,8.):
 g,loc,avg=projection(x)
 ge,se=morph(x)
 assert abs(ge-g)<1e-8*max(1,g)
 assert abs(x*x*se/ge-2-avg)<1e-7
 h=1e-3
 p=[math.log(float(morph(x*math.exp(k*h))[1])) for k in (-2,-1,1,2)]
 assert abs((p[0]-8*p[1]+8*p[2]-p[3])/(12*h)-loc)<1e-7
 print(f'x={x:g} local={loc:.6f} weighted={avg:.6f}')
