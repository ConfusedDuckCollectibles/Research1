"""Independent parsec/solar-mass/Julian-year replay; no lensing code imported."""
from math import exp, pi, sqrt, erf
import numpy as np

D = 1000.0
m = 3.5e-12
pcKm = 3.0856775814913673e13
tYear = 31557600.0
v0k = 240.0
v0 = v0k*tYear/pcKm
solar_rgrav_km = 1.4766250385 # GM_sun/c^2
re0 = sqrt(4*solar_rgrav_km/pcKm*m*D)
rMid = re0/2
assert 398.9 < rMid*pcKm <399.7
def rho(x,side):
    return 6.2e10/(4*pi*3860**3)*exp(-((8330+side*D*x)/3860)**.91)
def closed(rh,Y,accept=1):
    # Integral_0^1 sqrt(x(1-x)) dx = pi/8.
    return accept*sqrt(pi)*v0*D*rh/m*re0*(pi/8)*Y
def gated(y,T,side=0,n=500):
    P = sqrt(pi)*v0*D*re0/m
    Q = y/n
    total=0.
    for i in range(n):
        x=(i+.5)/n
        g=sqrt(x*(1-x))
        bracket=0.0
        for j in range(n):
            impact=(j+.5)*Q
            k=2*re0*pcKm*g*sqrt(y*y-impact*impact)/(v0k*T)
            bracket+=erf(k)-2*k*exp(-k*k)/sqrt(pi)
        total+=g*rho(x,side)*bracket
    return .6*P*Q/n*total

r0=rho(0,0);rmax=rho(1,-1)
print('density solar masses per pc^3 local/max anywhere in 1kpc',r0,rmax)
print('max projected Einstein radius km, typical crossing seconds',rMid*pcKm,rMid*pcKm/v0k)
tau = pi*D*(r0/m)*re0**2/6
identity = tau*(3*sqrt(pi)/8)*v0/rMid
assert abs(identity/closed(r0,1)-1)<1e-14
print('tau (constant local density, y<=1)',tau,'independent crossing rate',identity)
for y in [1.189,2.,10.]:
    b=closed(rmax,y)
    print('f=1, no gates, density upper, y=',y,'events per year',b,'f90 lower',-np.log(.1)/b)
print('Published f90=.35 requires events per year at f=1',-np.log(.1)/.35)
print('Effective y needed even ignoring all duration cuts and losses',
      (-np.log(.1)/.35)/closed(rmax,1))
for n in [240,500]:
    for T in [10.,30.]:
        print('independent midpoint bins',n,'seconds',T,'gated rate',gated(1.189,T,0,n))
