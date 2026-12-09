"""Direct triple enumeration of the 84-point witness; no census code."""
from itertools import product
from collections import Counter
F = tuple(product(range(5), repeat=2))
o, one, t = (0, 0), (1, 0), (0, 1)
def add(u, v):
    return ((u[0]+v[0])%5, (u[1]+v[1])%5)
def mul(u, v):
    a, b = u
    c, d = v
    return ((a*c+2*b*d)%5, (a*d+b*c)%5)
def cubes(u):
    return mul(mul(u,u),u)
def f(y):
    return add(add(mul((3,0),mul(y,y)),mul(t,y)),(3,0))

special = [y for y in F if f(y)==o]
assert len(special)==2 and (1,0) not in special and (4,0) not in special
# For y in special, x^3=y^2-1 has three distinct geometric roots.
# Since y != 0, y-y0 vanishes simply there (dx/dy need not be defined globally).
assert o not in special
roots=Counter(cubes(z) for z in F)
section=Counter()
count=0
for x,y in product(F,repeat=2):
    if mul(y,y)==add(cubes(x),one):
        n=sum(cubes(z)==f(y) for z in F)
        assert n==roots[f(y)]
        section[n]+=1
        count+=n
# At O the pole order of f is 6; leading coefficient 3 is a cube.
count+=roots[(3,0)]
assert section=={3:27,0:8}
assert count==84
print('finite fibres', sorted(section.items()), 'infinite fibre', roots[(3,0)], 'points',count)
