"""Reduce Kohel's two quartic-CM invariant orbits and compare with the four F167 bases."""
from fractions import Fraction as F
from math import factorial,comb
from pathlib import Path
p=167
def tv(f,g,k):
    m,n=len(f)-1,len(g)-1
    o=[F(0)]*(m+n-2*k+1)
    def fall(a,s): return factorial(a)//factorial(a-s) if a>=s else 0
    for i,a in enumerate(f):
        for j,b in enumerate(g):
            if not a or not b:continue
            t=i+j-k
            if not 0<=t<len(o):continue
            v=sum((-1)**s*comb(k,s)*fall(i,k-s)*fall(m-i,s)*fall(j,s)*fall(n-j,k-s) for s in range(k+1))
            o[t]+=a*b*v
    unit=F(factorial(m-k)*factorial(n-k),factorial(m)*factorial(n))
    return [unit*u for u in o]
def inv(f):
    i=tv(f,f,4); Dlt=tv(i,i,2)
    y1=tv(f,i,4);y2=tv(i,y1,2);y3=tv(i,y2,2)
    A=tv(f,f,6)[0];B=tv(i,i,4)[0];C=tv(i,Dlt,4)[0];D=tv(y3,y1,2)[0]
    I2=-120*A; I4=-720*A*A+6750*B
    I6=8640*A**3-108000*A*B+202500*C
    I10=-62208*A**5+972000*A**3*B+1620000*A*A*C-3037500*A*B*B-6075000*B*C-4556250*D
    return (I4*I6/I10,I2**3*I4/I10,I2**2*I6/I10)
def mod(q):
    q=F(q)
    return q.numerator*pow(q.denominator,-1,p)%p
def val(f,x):
    s=0
    for y in f[::-1]:s=(s*x+y)%p
    return s
def orbits(path):
    A=iter(map(int,Path(path).read_text().split()))
    norb=next(A)
    for i in range(norb):
        d=next(A); h=[next(A) for k in range(d+1)]
        g2=[next(A) for k in range(d)]; n2=next(A)
        g3=[next(A) for k in range(d)]; n3=next(A)
        assert n2*n3*h[-1]%p
        roots=[x for x in range(p) if not val(h,x)]
        dh=[k*h[k] for k in range(1,d+1)]
        print("orbit",i+1,"H mod 167",list(map(mod,h)),"roots",roots)
        yield [(x,val(g2,x)*pow(n2*val(dh,x),-1,p)%p,
                   val(g3,x)*pow(n3*val(dh,x),-1,p)%p) for x in roots]
    assert next(A,None) is None
def bases(path):
    for row in Path(path).read_text().splitlines():
        a=tuple(map(int,row.split()))
        if a[-1]==217:yield a[:-1]
def main():
    assert inv([0,-1,0,0,0,1,0])==(100,-20000,-2000)
    assert inv([1,-3,-6,2,3,-1,0])==(150660,28343520,9762768)
    O=list(orbits('Igusa35525.txt'))
    B=[tuple(map(mod,inv(a))) for a in bases('../g2bases.txt')]
    print("roots by orbit",O)
    print("four reduced curves",B)
    assert len(set(B))==4 and all(sum(r.count(b) for r in O)==1 for b in B)
if __name__=='__main__':main()
