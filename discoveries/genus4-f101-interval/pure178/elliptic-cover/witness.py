"""Direct check for an F101 genus-four curve with 176 points."""
p=101
sq={z*z%p for z in range(1,p)}
def f(x):return (x**3+x+35)%p
def g(x):return (x**3+38*x*x+98*x+32)%p
def r(v):return 1 if v==0 else 2 if v in sq else 0
assert not any(f(x)==0 for x in range(p))
# The two monic cubics are coprime: f is irreducible, and f != g.
assert (38**2*98**2-4*98**3-4*38**3*32-27*32**2+18*38*98*32)%p!=0
# x = infinity is a branch point of both double covers; their leading
# coefficients agree. Thus the normalized fiber product has two points there.
E=1+sum(r(f(x)) for x in range(p))
C=2+sum(r(f(x))*r(g(x)) for x in range(p))
assert (E,C)==(121,176)
print("base",E,"cover",C)
