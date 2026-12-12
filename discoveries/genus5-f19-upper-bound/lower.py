import itertools as it
import sympy as S
x=S.symbols('x'); p=19
H=x**5+3*x**3+x**2+1; P=x**4+5*x**3+2*x**2+8*x+5
h=S.Poly(H,x,modulus=p); norm=S.Poly(P**2-H,x,modulus=p)
assert h.gcd(h.diff()).degree()==0
assert sum(f.degree() for f,e in norm.factor_list()[1] if e%2)==4
assert h.gcd(norm).degree()==0
sq={y*y%p:tuple(v for v in range(p) if v*v%p==y*y%p) for y in range(p)}
N=sum(len(sq.get((y+int(P.subs(x,j)))%p,())) for j in range(p) for y in sq.get(int(H.subs(x,j))%p,()))+2
Nbis=2+sum((y*y-j**5-3*j**3-j*j-1)%19==0 and (z*z-y-j**4-5*j**3-2*j*j-8*j-5)%19==0 for j,y,z in it.product(range(p),repeat=3))
assert N==Nbis==55
print('Lower witness: genus five by 4 branch points, 55 rational points')
l=[]
for a,b in it.product(range(p),repeat=2):
 if (4*a**3+27*b*b)%p==0:continue
 N=1+sum(len(sq.get((r**3+a*r+b)%p,())) for r in range(p))
 if N==25:l.append((a,b))
classes=[]
for a,b in l:
 if not any(any((a-u**4*c)%19==0 and (b-u**6*d)%19==0 for u in range(1,19)) for c,d in classes):classes.append((a,b))
assert classes==[(1,14),(2,11)];print('Both E25 classes',classes)
