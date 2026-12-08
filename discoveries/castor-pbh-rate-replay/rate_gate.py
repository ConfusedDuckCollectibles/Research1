"""Exact velocity-CDF integration of the published duration cut."""
from wave_model import rule, waves, density, DS,M,V0,S_YEAR,c,G
from scipy.special import gammainc
import numpy as np
from math import sqrt,pi
def rate(T,ymax,side,n=64):
    xx,wx=rule(n,0,1);yy,wy=rule(n,0,ymax)
    r=np.sqrt(4*G*M*DS*xx*(1-xx)/c**2)
    if T:
        umax=2*r[:,None]*np.sqrt(ymax*ymax-yy[None,:]**2)/(T*V0)
        surv=gammainc(1.5,umax**2)@wy
    else:
        surv=ymax
    rho=np.array([density(x,side) for x in xx])
    return .60*sqrt(pi)*V0*DS*S_YEAR/M*np.sum(wx*r*rho*surv)
if __name__=='__main__':
    for mode in ('hard','rj'):
        u,mu=waves(mode)
        sel=np.flatnonzero(mu>=1.7)
        j=sel[-1]
        y=np.interp(1.7,mu[j:j+2][::-1],u[j:j+2][::-1])
        print(mode,'on-axis',mu[0],'largest threshold y',y,flush=True)
        for y0 in (y,1.5,2):
            for T in (0,1,10,20,30):
                vals=[rate(T,y0,p) for p in (-1,0,1)]
                print('y',round(y0,4),'seconds',T,'events for f=1',*map(lambda s:f'{s:.6f}',vals),
                      'best f90',2.302585093/max(vals),flush=True)
