"""Equation-sign verification for drag; not the paper's astrophysical model."""
from math import pi,sqrt,cos
from scipy.integrate import quad,solve_ivp
import numpy as np
# Set gravitational parameter and initial semimajor axis to 1 in test units.
# Any positive epsilon suffices for the sign argument. Choose a weak
# radius-dependent drag to get nonzero changes in both a and e.
gamma=7/3
g=1.e-8
for e in (0., .3, .886):
    def eqs(f):
        q=1+e*cos(f)
        w=1+e*e+2*e*cos(f)
        r=(1-e*e)/q
        ep=g*r**(-gamma)
        return ep/(q*q*sqrt(w)), (e+cos(f))*ep/(q*q*w**1.5)
    # Printed Eqs. (9)-(10), with a=n=1.
    da=(1-e*e)**2/pi*quad(lambda f:eqs(f)[0],0,2*pi,epsabs=1e-16)[0]
    de=(1-e*e)**3/pi*quad(lambda f:eqs(f)[1],0,2*pi,epsabs=1e-16)[0]
    def ode(t,y):
        r,v=y[:2],y[2:]
        R,V=np.linalg.norm(r),np.linalg.norm(v)
        dv=-r/R**3-g*R**(-gamma)*v/V**3
        return np.r_[v,dv]
    y0=[-(1+e),0,0,-sqrt((1-e)/(1+e))]
    y=solve_ivp(ode,(0,2*pi),y0,rtol=1e-12,atol=1e-13).y[:,-1]
    r,v=y[:2],y[2:]
    E=np.dot(v,v)/2-1/np.linalg.norm(r)
    ecc=np.linalg.norm((np.dot(v,v)-1/np.linalg.norm(r))*r-np.dot(r,v)*v)
    directa=(-1/(2*E)-1)/(2*pi)
    directe=(ecc-e)/(2*pi)
    def display(x): return format(x if abs(x)>=1e-12 else 0., "+.3g")
    print(f"e={e:.3f} printed da {display(da)}; direct da {display(directa)}; "
          f"printed de {display(de)}; direct de {display(directe)}")
    assert abs(directa/da+1)<.01
    if e: assert abs(directe/de+1)<.01
