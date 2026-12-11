#!/usr/bin/env python3
from fractions import Fraction as F

def cprod(x,y):
    a,b=x;c,d=y
    return a*c-b*d, a*d+b*c-b*d

def cconj(x):
    a,b=x
    return a-b,-b

def mul(x,y):
    a,b=x[:2],x[2:];c,d=y[:2],y[2:]
    r,t=cprod(a,c),cprod(b,cconj(d))
    s,u=cprod(a,d),cprod(b,cconj(c))
    return tuple(i-5*j for i,j in zip(r,t))+tuple(i+j for i,j in zip(s,u))

def tr(x):
    return 2*x[0]-x[1]

def jconj(x):
    return *cconj(x[:2]),-x[2],-x[3]

def norm(x):
    y=mul(jconj(x),x)
    assert y[1:]==(0,0,0)
    return y[0]

one,w,wj,s=(1,0,0,0),(0,1,0,0),(0,0,0,1),tuple(F(k,3) for k in (1,2,1,2))
for u,tu in [(s,(-2,0,-5,-4)),(w,(-3,0,0,-1))]:
    c=(u[0]-1,*u[1:])
    assert norm(c)==3 and tuple(tr(mul(c,b)) for b in (one,w,wj,s))==tu
    assert 9-norm(c)==6
    print('norm',norm(u),'cross traces',*tu,'degree-matrix determinant',9-norm(c))
