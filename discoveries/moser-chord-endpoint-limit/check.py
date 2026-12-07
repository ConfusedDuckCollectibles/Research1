"""Exact bound margins plus deterministic checks of the scaling formulas."""
import math
import random
from fractions import Fraction as Q

t=Q(189,200)
assert (1+t)**2*(1-t*t)/16 < Q(7,44)**2
assert Q(7071,5000)**2 < 2         # sqrt(2) > 1.4142
assert Q(49,20)**2 > 6             # sqrt(6) < 2.45
r0=Q(7071,10000)-Q(49,80)-Q(1,70)  # lower bound for h - M - ell
assert r0 > Q(803,10000)
assert Q(803,10000)**3 > Q(49,20)/4900
assert Q(803,10000)**3 > Q(1,2000)
print('Exact rational margin checks passed.')
print(f'Constant interval: [{1/math.sqrt(6)+1/140:.9f}, {1/math.sqrt(2):.9f}]')
print(f'R(0.945)={float((1+t)/4)*math.sqrt(1-float(t*t)):.9f} < 7/44')

# Independent checks: start from the polygonal prototype graph, construct
# a unit arc with the prescribed chord, and test all sign combinations.
rng=random.Random(113049)
count=0
for n in [3,5,11,37]:
    for j in range(50):
        values=[0.0]+[rng.uniform(-1,1) for _ in range(n-1)]+[0.0]
        energy=n*sum((y-x)**2 for x,y in zip(values,values[1:]))
        values=[v*math.sqrt(2/energy) for v in values]
        assert n*sum((y-x)**2 for x,y in zip(values,values[1:])) <= 2+1e-12
        u=rng.uniform(-4,4)
        for eps in [1e-2,1e-3,1e-5,1e-7]:
            t=1-eps
            original=[(t*i/n,math.sqrt(eps*t)*v) for i,v in enumerate(values)]
            length=sum(math.dist(x,y) for x,y in zip(original,original[1:]))
            assert t-1e-13<=length<=1+1e-13
            L=max(x for x,y in original)-min(x for x,y in original)
            W=max(y for x,y in original)-min(y for x,y in original)
            assert L <= (1+t)/2+1e-13
            assert W <= math.sqrt(1-t*t)/2+1e-13
            r=math.sqrt(1-eps*u*u)
            for a in [-1,1]:
                for b in [-1,1]:
                    O=(a*r,-a*b*math.sqrt(eps)*u,math.sqrt(eps)*u,b*r)
                    assert abs(O[0]*O[1]+O[2]*O[3])<1e-13
                    assert abs(O[0]*O[0]+O[2]*O[2]-1)<1e-13
                    assert abs(O[1]*O[1]+O[3]*O[3]-1)<1e-13
                    for i,(x,y) in enumerate(original):
                        transformed=(O[0]*x+O[1]*y,(O[2]*x+O[3]*y)/math.sqrt(eps))
                        shear=(a*i/n,u*i/n+b*values[i])
                        assert math.dist(transformed,shear)<30*eps
                    count+=1
print(f'{count} polygonal scaling and orthogonality checks passed.')
