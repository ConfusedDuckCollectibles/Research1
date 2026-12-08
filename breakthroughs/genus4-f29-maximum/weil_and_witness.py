import sympy as s
z,x=s.symbols('z x')
L=s.Rational(22967038,10**8);U=s.Rational(22967039,10**8)
assert (11-L)**2>116>(11-U)**2
polys=[]
for a in range(14):
 for b in range(14):
  for c in range(6):
   p=s.Poly(z**4-6*z**3+a*z*z-b*z+c,z)
   ir=p.intervals(eps=s.Rational(1,10**10))
   if sum(m for _,m in ir)!=4:continue
   assert not any(l<U and u>L for (l,u),_ in ir)
   if any(u<L for (_,u),_ in ir):continue
   polys.append(s.factor(p.as_expr().subs(z,x+11)))
assert set(polys)=={(x+10)**2*(x*x+18*x+78),(x*x+19*x+89)**2,
 (x+10)**2*(x*x+18*x+79),(x+9)*(x+10)*(x*x+19*x+89),
 (x+8)*(x+10)**3,(x+9)**2*(x+10)**2}
print('Six possible real root polynomials:',*polys,sep='\n')
Q=x**3-3*x+18;A=7*x**3+6*x**2+2*x-10
poly=lambda t:s.Poly(t,x,modulus=29)
E=poly(Q);B=poly(A*A-Q)
assert s.gcd(E,E.diff()).degree()==s.gcd(B,B.diff()).degree()==0
squares={k*k%29 for k in range(29)}
N=sum(sum(1 if t==0 else (2 if t in squares else 0)
   for t in [(b+int(A.subs(x,a)))%29])
  for a in range(29) for b in range(29) if (b*b-int(Q.subs(x,a)))%29==0)
N+=2 if 7 in squares else 0
assert N==67
print('Howe witness: squarefree branch norm of degree six,',N,'points')
