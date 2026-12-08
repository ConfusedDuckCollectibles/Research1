"""Continuous box relaxation dual: no assumption of a profile knot grid."""
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
from pathlib import Path
from math import sqrt
from profile import base,lo,z0,S,fid,u,mu,M,V,kern,p1,delta0,taufid

def integ(g,z):
    return quad(g,6,30,points=z[1:-1],limit=600,epsabs=1e-10,epsrel=1e-9)[0]

for t in (.075,.087,.09,.096):
    z,y=np.loadtxt(f'candidate-0.125-{t:g}.txt').T
    yfn=lambda x:np.interp(x,z,y)
    yfid=lambda x:np.interp(x,z0,fid)
    Sfunc=[lambda x,j=j:np.interp(x,z0,S[:,j])/24 for j in range(5)]
    B_y=np.array([integ(lambda x: f(x)*yfn(x),z) for f in Sfunc])
    m=B_y-np.array([integ(lambda x:f(x)*yfid(x),z) for f in Sfunc])
    grad=2*M@(m-mu)
    f_y=(m-mu)@M@(m-mu)
    a=lambda x:np.interp(x,z0,S@grad)/24
    def linear(dual):
        return dual*(t-lo)+base*integ(lambda x:min(a(x)-dual*kern(x),0),z0)
    opt=minimize_scalar(lambda d:-linear(d),bounds=(-100,5000),method='bounded')
    d=opt.x
    lower=f_y-grad@B_y+linear(d)
    coarse=max(0,t-(delta0+base*p1)-(taufid+u@mu))**2/(u@V@u)
    print('target, optical-depth replay, continuous tangent lower, spline upper, simple lower, dual',t,lo+integ(lambda x:kern(x)*yfn(x),z),lower,f_y,coarse,d)
    assert coarse<=lower<=f_y+1e-6
    # Positive slope gives same lower bound for every higher tau.
    assert d>0
