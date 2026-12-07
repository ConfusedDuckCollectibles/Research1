"""Separate construction with synthetic orthogonal rows, never participant records."""
from math import fsum,sqrt

# Orthogonal ±1 columns over 32 rows; each arm has exactly 16 rows.
t=[1-2*(i&1) for i in range(32)]
m=[1-2*((i>>1)&1) for i in range(32)]
e=[1-2*((i>>2)&1) for i in range(32)]
avg=lambda x:fsum(x)/32
dot=lambda x,y:avg(a*b for a,b in zip(x,y))
assert dot(t,m)==dot(t,e)==dot(m,e)==0
for F,r,q in [(4.95,.36,.71),(10.18,.42,1.17),(8.75,.41,1.07),(6.29,.37,.81)]:
    a=(1+30/F)**-.5
    # Solve the linear equation for the standardized total independently.
    c=(r*a*.55)/(a*a*.55+(1-a*a)*q)
    k=(r-a*c)/sqrt(1-a*a)
    M=[a*T+sqrt(1-a*a)*U for T,U in zip(t,m)]
    H=[sqrt(1-c*c-k*k)*V for V in e]
    b=k/sqrt(1-a*a)
    ref=None
    for beta in [b,0,-b]:
        Y=[(c-a*beta)*T+beta*M_i+(b-beta)*sqrt(1-a*a)*U+V
           for T,M_i,U,V in zip(t,M,m,H)]
        assert abs(dot(t,Y)-c)<1e-13
        assert abs(dot(M,Y)-r)<1e-13
        assert abs(dot(Y,Y)-1)<1e-13
        if ref is None: ref=Y
        else: assert max(abs(y-z) for y,z in zip(Y,ref))<1e-13
    # Conventional product estimate, converted to the paper's MoCA scale.
    assert abs(.55*a*b/c-q)<1e-12
print("12 synthetic structural models, with positive/zero/negative paths and identical observations, verified.")
