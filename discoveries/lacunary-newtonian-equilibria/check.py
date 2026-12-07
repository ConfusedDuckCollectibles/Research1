"""Exact rational inequalities for the large-gap force-degree proof."""
from fractions import Fraction as Q

n,q=3,Q(80)
r1,r2=Q(101,100),Q(24,5)
eta=Q(11,50)
def error(s):
    return (n-1)*s/((q-1)*(1-s/q)**n)

for thickness in (Q(1),Q(1001,1000)):
    inside_norm=(r2-thickness)**(1-n)
    inside_inward=(r1+thickness)**(1-n)
    low=inside_norm+error(r2)
    high=inside_inward-error(r1)
    assert 0<thickness<r1<r2<q
    assert low<eta<high
    print(f'outer radius bound {thickness}: {float(low):.12f} < {float(eta):.12f} < {float(high):.12f}')
    if thickness==1:
        assert low<Q(215558,10**6)<eta<Q(220955,10**6)<high

for d in (-1,1):
    for boundary_a in (0,d):
        for boundary_b in (0,d):
            for poles in range(2,11):
                assert boundary_b-boundary_a != poles*d

# Independent derivative numerator check: factorization at worst t=u.
for dim in range(2,11):
    for u in (Q(0),Q(1,5),Q(1),Q(1001,1000)):
        lhs=(dim-1)*r1*r1-u*u-(dim-2)*r1*u
        assert lhs==(r1-u)*((dim-1)*r1+u)>0
print('Boundary degree signs and radial derivative checks agree.')
