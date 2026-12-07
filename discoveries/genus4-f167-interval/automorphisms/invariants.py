"""Exact arithmetic checks for the remaining 266-point Weil type over F167."""
from sympy import Poly, discriminant, factor, factorint, isprime, symbols, resultant
x,w=symbols('x w')
p=167
W=x**4+49*x**3+933*x*x+8183*x+p*p
f=Poly(W,x)
assert f.is_irreducible and f.nth(2)%p
h=w*w-w-1
D=-49*w-42
assert resultant(h,D,w)==1421==7**2*29
d7=Poly(h,w,modulus=7)
assert d7.is_irreducible
d29=Poly(h,w,modulus=29)
factors=d29.factor_list()[1]
assert len(factors)==2 and all(poly.degree()==1 and e==1 for poly,e in factors)
assert (Poly(D,w,modulus=29).gcd(d29)).degree()==1
assert 5**2*1421==35525
assert discriminant(W,x)==35525*p*p
assert Poly(W,x,modulus=2)==Poly(1+x+x*x+x**3+x**4,x,modulus=2)
assert Poly(W,x,modulus=2).is_irreducible
assert W.subs(x,1)==37055
assert factorint(266)=={2:1,7:1,19:1} and factorint(p-1)=={2:1,83:1}
assert isprime(83) and 82>2*4
print('W:',W, '; discr W:', discriminant(W,x), '; field discr:', 35525)
print('relative discriminant primes over 29:',factors)
print('2-torsion annihilated by irreducible Phi5; #J(F_167) =',37055**2)
# Check the exact table of 217-point quotients shipped with the earlier scanner.
import re
from pathlib import Path
source=Path(__file__).parent.parent/'cover-summaries.txt'
if source.exists():
    rows=[tuple(map(int,v)) for v in re.findall(
      r'base 217;.*?classes (\d+);.*?max points (\d+); target (\d+)',
      source.read_text())]
    assert len(rows)==4 and all(num+1==37055 and n<=264 and t==0 for num,n,t in rows)
    print('All four 217-point quotient classes in archived scan:',rows)
