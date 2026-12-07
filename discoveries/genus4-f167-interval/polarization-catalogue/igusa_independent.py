"""Independent Igusa-Clebsch check by root differences in F_(167^5)."""
import itertools as it
from math import prod
from sympy import Poly,symbols
from igusa import inv,mod,bases
p=167
x=symbols('x')
def pairings(l):
    if not l:
        yield ()
    else:
        a,*r=l
        for b in r:
            for y in pairings([x for x in r if x!=b]): yield ((a,b),)+y
def sums(f):
    fs=Poly(sum(a*x**i for i,a in enumerate(f)),x,modulus=p).factor_list()[1]
    assert [(g.degree(),e) for g,e in fs]==[(1,1),(5,1)]
    a=-int(fs[0][0].nth(0))%p
    h=tuple(int(fs[1][0].nth(i))%p for i in range(5))
    one=(1,0,0,0,0)
    zero=(0,)*5
    def mul(x,y):
        r=[0]*9
        for i,a in enumerate(x):
            for j,b in enumerate(y):r[i+j]+=a*b
        for j in range(8,4,-1):
            for i,b in enumerate(h):r[j-5+i]-=r[j]*b
        return tuple(z%p for z in r[:5])
    def power(x,n):
        r=one
        while n:
            if n&1:r=mul(r,x)
            x=mul(x,x);n>>=1
        return r
    def add(x,y):
        return tuple((a+b)%p for a,b in zip(x,y))
    R=[(a,0,0,0,0),(0,1,0,0,0)]
    for i in range(4):R.append(power(R[-1],p))
    assert len(set(R))==6 and power(R[-1],p)==R[1]
    ds={(i,j):power(tuple((a-b)%p for a,b in zip(R[i],R[j])),2) for i,j in it.combinations(range(6),2)}
    def ps(pairs):
        r=one
        for i,j in pairs:r=mul(r,ds[tuple(sorted((i,j)))])
        return r
    i2=i4=i6=zero
    for paired in pairings(list(range(6))):i2=add(i2,ps(paired))
    for lhs in it.combinations(range(6),3):
        if 0 not in lhs:continue
        rhs=[j for j in range(6) if j not in lhs]
        tri=tuple(it.combinations(lhs,2))+tuple(it.combinations(rhs,2))
        m=ps(tri);i4=add(i4,m)
        for r in it.permutations(rhs):i6=add(i6,mul(m,ps(zip(lhs,r))))
    i10=ps(ds)
    K=(i2,i4,i6,i10)
    assert all(z[1:]==zero[1:] for z in K)
    T=[z[0] for z in K]
    a,b,c,d=T
    return b*c*pow(d,-1,p)%p,a**3*b*pow(d,-1,p)%p,a*a*c*pow(d,-1,p)%p
if __name__=='__main__':
    for f in bases('../g2bases.txt'):
        expected=tuple(map(mod,inv(f))); found=sums(f)
        assert expected==found,(expected,found)
        print(found)
