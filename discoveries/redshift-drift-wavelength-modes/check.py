#!/usr/bin/env python3
"""Calibration-free upper bound on drift in the published forest windows."""
from math import log, exp, sqrt
from fractions import Fraction

H0=67.4
M,R=.315,9.2e-5
D=1-M-R
LAM=121.567
# cm s^-1 yr^-1 per dimensionless difference in the FLRW formula.
K=29979245800*H0/(3.08567758149137e19)*31557600
def signal(x):
    return K*(1-sqrt(M*exp(x)+D*exp(-2*x)+R*exp(2*x)))
def slope(x):
    m,d,r=M*exp(x),D*exp(-2*x),R*exp(2*x)
    return -K*(m-2*d+2*r)/(2*sqrt(m+d+r))
def by_slope(a,b):
    sa,sb=signal(a),signal(b)
    d=(sb-sa)/(b-a)
    c0,k=a,b
    assert slope(c0)>d>slope(k)
    for _ in range(75):
        mid=(c0+k)/2
        if slope(mid)>d: c0=mid
        else: k=mid
    x=(c0+k)/2
    e=(signal(x)-(sa+(x-a)*d))/2
    # Independent lower bound given by the necessary alternating-point
    # residual and constructive optimum weights, not sampled equal spacing.
    t=(x-a)/(b-a)
    w=((1-t)/2,.5,t/2)
    assert abs(sum(w)-1)<1e-14
    errors=(sa-(sa+e),signal(x)-(sa+(x-a)*d+e),sb-(sa+(b-a)*d+e))
    assert max(abs(sum(wi*ri for wi,ri in zip(w,errors))),
               abs(sum(wi*ri*xx for wi,ri,xx in zip(w,errors,(a,x,b)))))<1e-13
    # Upper bound directly by concavity, checked on dense grid.
    for i in range(10001):
        u=a+(b-a)*i/10000
        assert abs(signal(u)-(sa+(u-a)*d+e)) <= e+2e-14
    return sa,sb,d,x,e,w

def independent(a,b):
    # Maximise signed secant gap using only evaluations (golden-section),
    # independent of the first calculation's derivative.
    sa,sb=signal(a),signal(b)
    d=(sb-sa)/(b-a)
    f=lambda x: signal(x)-sa-(x-a)*d
    lo,hi=a,b;u=(sqrt(5)-1)/2
    for _ in range(78):
        c=hi-(hi-lo)*u; z=lo+(hi-lo)*u
        if f(c)>f(z): hi=z
        else: lo=c
    return f((lo+hi)/2)/2

for name,low,high in [('SB1',502.29,595.31),('SB2',509.,603.),('both',502.29,603.)]:
    a,b=log(low/LAM),log(high/LAM)
    sa,sb,d,x,e,w=by_slope(a,b)
    assert abs(independent(a,b)-e)<1e-13
    off=(sa-sb)/2
    minabs=min(abs(sa),abs(sb))
    print(name,'window',low,high)
    print(f'  endpoints {sa:.9f} {sb:.9f}; center {signal((a+b)/2):.9f}')
    print(f'  constant-free {off:.9f}; affine-free {e:.9f}; extremum wavelength {LAM*exp(x):.6f}')
    print(f'  relative to minimum absolute drift: {100*e/minabs:.6f}%; info fraction ≤ {(e/minabs)**2:.9g}')
    print(f'  5 sigma target for an offset-rate prior alone (near center) {abs(signal((a+b)/2))/5:.9f} cm/s/yr')
    print(f'  sharp example weights {w[0]:.6f} {w[1]:.6f} {w[2]:.6f}')
    if name=='SB1':
        # First-epoch benchmark; second perfect and no template noise.
        for T in (2,50):
            print(f'  {T} yr, first epoch alone: offset-free SNR ≤ {off*T/764:.9g}, affine-free SNR ≤ {e*T/764:.9g}')
