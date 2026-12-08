"""Direct small extension counts on a genus-four curve over F5."""
from itertools import product
import sys
from sympy import Poly, symbols
X=symbols('X')
p=5
def model(n):
    # This is deterministic, and Poly.is_irreducible verifies the choice.
    if n==1:return (0,)
    for a in product(range(p),repeat=n):
        if not a[0]:continue
        if Poly(X**n+sum(x*X**j for j,x in enumerate(a)),X,modulus=p).is_irreducible:return a
    raise AssertionError()
def field(n):
    q=p**n; f=model(n)
    digs=[tuple((a//p**i)%p for i in range(n)) for a in range(q)]
    def pack(u):return sum((x%p)*p**j for j,x in enumerate(u))
    def add(a,b):return pack([x+y for x,y in zip(digs[a],digs[b])])
    def mul(a,b):
        z=[0]*(2*n-1)
        for i,x in enumerate(digs[a]):
            for j,y in enumerate(digs[b]):z[i+j]+=x*y
        for i in range(2*n-2,n-1,-1):
            c=z[i]%p
            for j,b in enumerate(f):z[i-n+j]-=c*b
        return pack(z[:n])
    def power(x,k):
        y=1
        while k:
            if k&1:y=mul(y,x)
            x=mul(x,x);k//=2
        return y
    return q,f,add,mul,power
def count(n,ab):
    q,f,add,mul,power=field(n)
    # Mark squares directly rather than trusting the polynomial factorization.
    squares={mul(x,x) for x in range(1,q)}
    vals=[add(power(x,5),mul(4,x)) for x in range(q)]
    def char(x):return 0 if x==0 else (1 if x in squares else -1)
    return f,[q+2+sum(char(add(add(mul(x,x),mul(a,x)),b)) for x in vals) for a,b in ab]
if __name__=='__main__':
    cand=[(a,b) for a,b in product(range(5),(2,3)) if (a*a-4*b)%5]
    ts=[2,1]
    for n in range(2,8):ts.append(ts[-1]-5*ts[-2])
    for n in range(1,5):
        f,nums=count(n,cand); target=5**n+1-4*ts[n]
        print(n,f,target,dict(zip(cand,nums)),flush=True)
        cand=[ab for ab,N in zip(cand,nums) if N==target]
    assert cand
    print('Pure trace +1 witness candidates:',cand,'trace seventh',ts[7],'point count',5**7+1-4*ts[7])
    if '--large' in sys.argv:
        print('Direct F78125 count:',count(7,cand[:1]))
