import math as m
from statistics import NormalDist
from scipy.integrate import quad
from scipy.optimize import brentq
n=NormalDist()
mass,h0,om,G=1e11,67.4,.315,4.30091e-6
lam=.05*m.exp(.5*n.inv_cdf(.01))
arc=180/m.pi*3600
psf=.07
limit=29+2.5*m.log10(2*m.pi*psf**2)
def E(z):return m.sqrt(om*(1+z)**3+1-om)
def calc(z,fixed=False):
    dc=299792.458/h0*quad(lambda x:1/E(x),0,z)[0]
    dl=(1+z)*dc
    da=dc/(1+z)
    r=.3 if fixed else lam/m.sqrt(2)*(G*mass/(100*(h0/1000*E(z))**2))**(1/3)
    rad=arc*r/(da*1000)
    apparent0=-19+5*m.log10(dl*100000)
    apparent1=apparent0-2.5*m.log10(1+z)
    intrinsic=2.5*m.log10(2*m.pi*rad**2)
    smoothed=2.5*m.log10(2*m.pi*(rad**2+psf**2))
    return (r*1000,apparent0+intrinsic,apparent1+intrinsic,apparent1+smoothed,apparent1,apparent0)
def surface_without_distance(z,r_pc):
    return -19 + 5*m.log10(r_pc*arc/10) + 2.5*m.log10(2*m.pi) + 10*m.log10(1+z)

for z in (2,5,7.5,8,9,12):
    row=calc(z)
    assert abs(surface_without_distance(z,row[0])-row[1])<1e-10
    assert abs(row[1]-row[2]-2.5*m.log10(1+z))<1e-10
assert calc(8)[3] < limit < calc(8)[1]
assert calc(8,True)[3] < limit

if __name__ == '__main__':
    print('size pc, intrinsic raw & matched AB, PSF matched AB, point matched AB & raw')
    for fixed in [False,True]:
        for z in (5,7.5,8,9,10,12):
            print(fixed,z,*[round(x,6) for x in calc(z,fixed)])
        print('cross redshifts raw, matched, PSF matched, point matched, point raw',*[round(brentq(lambda z:calc(z,fixed)[i]-(limit if i<=3 else 29),.03,100),6) for i in range(1,6)])
