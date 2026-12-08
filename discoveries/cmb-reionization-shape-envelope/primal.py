"""Construct verifiable bounded profiles from the continuous dual solution."""
import re
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from profile import base,lo,z0,S,fid,mu,M,kern,om,orad,pref

def integ(f,a,b):return quad(f,a,b,points=[t for t in z0 if a<t<b],limit=400,epsabs=1e-11)[0]
def qvec(a,b):return np.array([integ(lambda z:np.interp(z,z0,S[:,i])/24,a,b) for i in range(5)])
fidpcs=np.array([integ(lambda z:np.interp(z,z0,S[:,i])*np.interp(z,z0,fid)/24,6,30) for i in range(5)])
log=Path('direct-dual.log').read_text()
values=[list(map(float,v.split())) for v in re.findall(r'^dual coordinates (.+)$',log,re.M)]
for t,e in zip((.075,.087,.09,.096),values,strict=True):
    q,l=np.array(e[:5]),1000*e[5]
    F=lambda z:2*np.interp(z,z0,S@q)/24-l*kern(z)
    # k(z) is strictly concave for z >= 6: multiplying k'' by
    # 4(A+B t^3+C t^4)^(5/2)/pref gives
    # 8A^2-20ABt^3-40ACt^4-B^2t^6-4BCt^7, t=1+z.
    A=1-om-orad
    assert 8*A*A-20*A*om*7**3<0
    def derivative(z):
        t=1+z
        g=A+om*t**3+orad*t**4
        dg=3*om*t*t+4*orad*t**3
        return pref*(2*t*g-.5*t*t*dg)/g**1.5
    vals=S@q/12
    roots=[]
    for j,(a,b) in enumerate(zip(z0,z0[1:])):
        slope=(vals[j+1]-vals[j])/(b-a)
        fprime=lambda z:slope-l*derivative(z)
        # F is convex on each PC segment; split at its sole stationary
        # point, if any, before looking for every sign-changing root.
        cuts=[a,b]
        if fprime(a)<0<fprime(b):
            cuts.insert(1,brentq(fprime,a,b,xtol=1e-13))
        for i,k in zip(cuts,cuts[1:]):
            if F(i)*F(k)<0:roots.append(brentq(F,i,k,xtol=1e-13))
            assert F(i)!=0 and F(k)!=0
    edges=[6,*roots,30]
    def intervals(edges):
        return [(a,b) for a,b in zip(edges,edges[1:]) if F((a+b)/2)<0]
    optimum_upper=float('inf');chosen=None
    for i in range(1,len(edges)-1):
        # Preserve original interval sign sequence while moving this threshold.
        signs=[F((a+b)/2)<0 for a,b in zip(edges,edges[1:])]
        def ret(v):
            E=edges[:i]+[v]+edges[i+1:]
            return [(a,b) for a,b,yes in zip(E,E[1:],signs) if yes]
        def mismatch(v):
            return lo+base*sum(integ(kern,*I) for I in ret(v))-t
        a,b=edges[i-1],edges[i+1]
        if mismatch(a)*mismatch(b)>0:continue
        sol=brentq(mismatch,a,b,xtol=1e-11)
        I=ret(sol)
        m=base*sum(map(lambda p:qvec(*p),I))-fidpcs
        val=(m-mu)@M@(m-mu)
        if val<optimum_upper:
            optimum_upper=val;chosen=I
    L=-2*q@fidpcs-2*q@mu-q@np.linalg.solve(M,q)+l*(t-lo)+base*sum(integ(F,*I) for I in intervals(edges))
    print('tau, verified lower, feasible upper, gap',t,L,optimum_upper,optimum_upper-L)
    print('ionized intervals',chosen)
    assert chosen and 0<=optimum_upper-L<.01
    assert abs(lo+base*sum(integ(kern,*I) for I in chosen)-t)<1e-10
