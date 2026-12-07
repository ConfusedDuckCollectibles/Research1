from sympy import Poly,symbols
p=167
x=symbols('x')
A=x**3+x+18
B=A.subs(x,8*x+65)
F,G=Poly(A,x,modulus=p),Poly(B,x,modulus=p)
assert F.gcd(G).degree()==F.gcd(F.diff()).degree()==G.gcd(G.diff()).degree()==0
S={i*i%p for i in range(1,p)}
N=lambda a:1 if a%p==0 else 2 if a%p in S else 0
n=sum(N(int(F.eval(i)))*N(int(G.eval(i))) for i in range(p))
assert n==262 and 8 in S
assert Poly(A,x,modulus=p).degree()==Poly(B,x,modulus=p).degree()==3
print('Squarefree coprime branch polynomials, 262 affine points and 2 at infinity.')
