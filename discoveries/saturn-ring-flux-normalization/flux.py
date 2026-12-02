from math import asin,sqrt,pi,exp
from scipy.integrate import quad
# Radius in units of Saturn equatorial radius; speeds in km/s.
GM=37931207.8; RS=60268.0
def F(z):
    z=min(1,max(0,z))
    return (asin(z)+z*sqrt(max(0,1-z*z)))/pi
def f_loc(r,u,inner=1.24,outer=2.27,planet=True,prior=True):
    a=GM/(RS*u*u)
    factor=1+2*a/r
    # G=1/2 over the incoming directions. Uniform, Lambert-weighted angular measure.
    muP=sqrt(max(0,1-(1+2*a)/(r*(r+2*a)))) if planet else 1
    frac=.5+F(muP)
    if prior:
        h=2+r/a
        p1=2*inner/(r+inner)
        p2=2*outer/(r+outer)
        lo=sqrt(max(0,1-p2/h))
        hi=min(muP,sqrt(max(0,1-p1/h)))
        frac-=max(0,F(hi)-F(lo))
    return factor*frac
def mean(r1,r2,u,*args):
    return quad(lambda r: f_loc(r,u,*args)*2*r,r1,r2,epsabs=2e-10)[0]/(r2*r2-r1*r1)
def ep(r,u):
    a=GM/(RS*u*u)
    return (.5+.82*a/r)*(1-.34*exp(-(r-1)/.21))
def enf(r,u,pg):
    rin=1 if pg else 1e-10
    return quad(lambda s: f_loc(s,u,rin,r,pg,True)*2*s,rin,r,epsabs=1e-8)[0]
def deriv(r,u,pg):
    h=1e-5
    return (enf(r+h,u,pg)-enf(r-h,u,pg))/(4*r*h)
if __name__ == "__main__":
    for u in [1.,4.3,6.8,14.4,300.,1e5]:
        for r in [1.24,1.52,1.8,1.95,2.27]:
            plate=f_loc(r,u,1.24,2.27)
            sole=f_loc(r,u,1.24,2.27,True,False)
            spherical=1+2*GM/(RS*u*u*r)
            dc=deriv(r,u,True)
            dn=deriv(r,u,False)
            print('r,v',r,u,'first-hit',round(plate,5),'all allowed crossings',round(sole,5),'all no shadow',round(spherical,5),'planet+disk derivative (plate norm)',round(dc,5),'unshielded unique disk (spherical norm)',round(dn/2,5),'RC planar expression (spherical norm per Eq. 6)',round(ep(r,u),5))
    for u in [4.3,6.8,14.4]:
        for a,b in [(1.24,1.52),(1.52,1.95),(1.95,2.27),(1.24,2.27)]:
            m=mean(a,b,u)
            print('fixed opaque disk ring annulus',u,a,b,'plane-normalized',round(m,6),'kg/s at high Cassini flux',round(2*2.7e-16*pi*((b*RS*1e3)**2-(a*RS*1e3)**2)*m,5))
