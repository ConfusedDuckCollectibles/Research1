from sympy import Poly, symbols
x=symbols('x')
N=x**3+50*x**2+2*x+24
f=Poly(N*(N**2+8*x**4),x,modulus=101)
assert f.degree()==9 and f.gcd(f.diff()).degree()==0
squares={x*x%101 for x in range(1,101)}
def count_rhs(g):
    return sum(1 if (a:=int(g.eval(x))%101)==0 else (2 if a in squares else 0)
               for x in range(101))
assert count_rhs(f)+1==165
assert count_rhs(Poly(x**3+8*x,x,modulus=101))+1==122
print(f.as_expr())
print("Squarefree degree 9; smooth model has 165 points; elliptic target has 122.")
