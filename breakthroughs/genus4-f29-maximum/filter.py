from collections import Counter
import sympy as s
import re
x=s.Symbol('x')
poly=lambda f:s.Poly(f,x,modulus=29)
counts=Counter()
for l in open('candidates.txt'):
 if l.startswith('done'): print(l.strip());continue
 a,b,n,t,c0,c1,c2,c3,c4,c5=map(int,re.findall(r'=?(\d+)',l))
 A=poly(c0+c1*x+c3*x**2+c5*x**3)
 B=poly(c2+c4*x); E=poly(x**3+a*x+b)
 G=s.gcd(A,B)
 R=(A*A-B*B*E).exquo(G*G)
 if s.gcd(G,G.diff()*1).degree() or s.gcd(G,R*E).degree() or s.gcd(R,R.diff()).degree():continue
 counts[a,b,n]+=1
 print('SQUAREFREE',l.strip())
print(counts)

assert not counts
