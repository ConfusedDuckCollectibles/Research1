"""Reconstruct the paper's physical toy system (arXiv:2612.03601 Section 2)."""
import numpy as np
from pathlib import Path

def dx(x,y):
    return -np.roll(x,1,axis=-1)*(np.roll(x,2,axis=-1)-np.roll(x,-1,axis=-1))-x+20-y.reshape(y.shape[:-1]+(8,32)).sum(-1)

def dy(x,y):
    return -100*np.roll(y,-1,axis=-1)*(np.roll(y,-2,axis=-1)-np.roll(y,1,axis=-1))-10*y+np.repeat(x,32,axis=-1)

def both(x,y,h=.001):
    a,b=dx(x,y),dy(x,y)
    u,v=x+a*h/2,y+b*h/2
    c,d=dx(u,v),dy(u,v)
    u,v=x+c*h/2,y+d*h/2
    e,f=dx(u,v),dy(u,v)
    u,v=x+e*h,y+f*h
    g,i=dx(u,v),dy(u,v)
    return x+h*(a+2*c+2*e+g)/6,y+h*(b+2*d+2*f+i)/6

def held(x,y,h=.001,n=5):
    for _ in range(n):
        a=dy(x,y);b=dy(x,y+a*h/2);c=dy(x,y+b*h/2);d=dy(x,y+c*h)
        y=y+h*(a+2*b+2*c+d)/6
    return y

def tangent(x,y,z,h=.001,n=5):
    def deriv(y,q):
        a,b,c=(np.roll(y,k,axis=-1) for k in (-1,-2,1))
        da,db,dc=(np.roll(q,k,axis=-1) for k in (-1,-2,1))
        return -100*(da*(b-c)+a*(db-dc))-10*q+np.repeat(z,32,axis=-1)
    q=np.zeros_like(y)
    for _ in range(n):
        a=dy(x,y);b=deriv(y,q)
        c=dy(x,y+a*h/2);d=deriv(y+a*h/2,q+b*h/2)
        e=dy(x,y+c*h/2);f=deriv(y+c*h/2,q+d*h/2)
        g=dy(x,y+e*h);k=deriv(y+e*h,q+f*h)
        y=y+h*(a+2*c+2*e+g)/6;q=q+h*(b+2*d+2*f+k)/6
    return q

if __name__=='__main__':
    rng=np.random.default_rng(261203601)
    x=rng.normal(0,1,(16,8));y=rng.normal(0,.2,(16,256))
    X=[];Y=[]
    for i in range(3300):
        if i>=700:X.append(x.copy());Y.append(y.copy())
        for j in range(5):x,y=both(x,y)
    X=np.stack(X,axis=1);Y=np.stack(Y,axis=1)
    assert np.isfinite(Y).all()
    np.savez_compressed('truth.npz',x=X,y=Y)
    print(X.shape,Y.shape,X.var(),Y.var(),flush=True)
