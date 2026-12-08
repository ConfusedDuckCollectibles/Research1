"""Four-short-mark alternative for the six-component transfer.

New chosen marks have modulus <= N^(1/3), hence at least four belong to
each six-component source. Counting over exact quartets gives a second-moment
source cost K4*E4. Bonferroni for two marked hits uses A E2 - 2 E3.
"""
from fractions import Fraction as Q
from math import isqrt
def isq_up(z,scale=10**10):
    assert z>=0
    n=(z*scale*scale)//1
    i=isqrt(n)
    return Q(i,scale) if Q(i*i,scale*scale)==z else Q(i+1,scale)
def iroot(n,b):
    a=1;c=n+1
    while c-a>1:
        m=(a+c)//2
        if m**b<=n:a=m
        else:c=m
    return a
def cost(c,h,cutoff,a0,a1,mass,whole):
    if a1<=(c-2)/3 or a0>=(7-c)/7 or c>=Q(7,2):return Q(0)
    w=max(c-3,c-2-2*a1,c-6+6*a0)
    cap,target=1-a0,c-1+a0
    short=min(a1,cap)
    last=target-cap-4*short
    v2=max(w*w,cap*last)
    v6=max(w**6,cap*short**4*last)
    K4=(mass*mass+2*(h-mass)*mass)/(2*v2)
    U=min(whole,(mass**6+6*(h-mass)*mass**5)/(720*v6))
    A,B=1-Q(1,iroot(max(30030,cutoff),3)),Q(2)
    if not K4 or not U:return Q(0)
    for r0 in map(Q,['3/5','13/20','7/10','3/4','4/5']):
        right=max(Q(5,6),3*r0/2)
        f=lambda x:(x-Q(1,2))/2*(A-B*x/3)
        ceiling=min(right,Q(1))
        if min(f(r0),f(ceiling),f(1) if right<=1 else (A-B*right/3)/4)>=whole:
            break
    else:
        raise ValueError('four-short large marked mass not ruled out')
    assert B*r0<2*A
    X=min(r0*r0/2,isq_up(6*U/K4))
    up=min(r0/3,isq_up(2*X)/3)
    assert A>B*up
    return K4*X/(6*(A-B*up))
