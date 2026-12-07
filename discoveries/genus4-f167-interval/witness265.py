"""Exact witness: genus 4, 265 rational points, over F_167."""
from sympy import Poly, symbols
q=167
x=symbols('x')
F=Poly(x**3+5*x+126,x,modulus=q)
A=Poly(71*x**3+53*x*x+53*x+73,x,modulus=q)
B=Poly(x+82,x,modulus=q)
R=A*A-B*B*F
assert R.degree()==6 and R.gcd(R.diff()).degree()==0
assert F.gcd(F.diff()).degree()==0
squares={y*y%q for y in range(1,q)}
d=5
assert d not in squares
chi=lambda z: 0 if not z%q else (1 if z%q in squares else -1)
base=1+sum(1+chi(int(F.eval(t))) for t in range(q))
assert base==193
fibers=[0,0,0]
for t in range(q):
    ys=[y for y in range(q) if (y*y-int(F.eval(t)))%q==0]
    for y in ys:
        fibers[1+chi(d*int(A.eval(t)+B.eval(t)*y))]+=1
fibers[1+chi(d*71)]+=1 # local coefficient with t=x/y at infinity
assert sum(fibers)==193 and sum(n*c for n,c in enumerate(fibers))==265
print('Norm and derivative are coprime.',fibers)
print('Genus 4; exactly 265 points.')
