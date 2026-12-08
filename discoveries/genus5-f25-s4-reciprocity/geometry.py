# Verify the invariant birational change directly and test projective smoothness.
import sympy as S
x,t,X,Y,Z=S.symbols('x t X Y Z')
f=S.Poly((t+x*(2*t**3+t))**2-x**3-4*x-1,x,domain=S.QQ[t])
g=X**3*Z-X**2*Y**2-X**2*Z**2+X*Y**2*Z+X*Z**3+Y**4-Y**2*Z**2
a=-t*t*x-x-1;b=t*a;c=-t**4*x+2*t*t-x-2
assert S.Poly((S.Poly(g.subs(dict(zip([X,Y,Z],[a,b,c]))),x,domain=S.QQ[t])%f).as_expr(),x,t,modulus=5).is_zero
for v in [X,Y,Z]:
 w=[p for p in [X,Y,Z] if p!=v]
 assert list(S.groebner([q.subs(v,1) for q in [g,*[g.diff(r) for r in [X,Y,Z]]]],*w,modulus=5))==[1]
print('birational identity and projective smoothness verified')
