"""Exact finite arithmetic supporting the genus-six proof."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd
from sympy import Matrix, Poly, symbols

x = symbols("x")
EXPECTED = {
    4: {(1,-4), (1,-4,1), (1,-4,2), (1,-4,3), (1,-4,4),
        (1,-4,4,-1), (1,-4,5,-2), (1,-4,6,-4,1)},
    5: {(1,-5), *((1,-5,c) for c in range(1,7)), (1,-5,5,-1),
        (1,-5,6,-1), (1,-5,6,-2), (1,-5,7,-2), (1,-5,7,-3),
        (1,-5,8,-4), (1,-5,8,-5,1), (1,-5,9,-7,2),
        (1,-5,10,-10,5,-1)},
}
def candidates(s):
    for d in range(1,s+1):
        caps = [int(comb(d,j)*Fraction(s,d)**j) for j in range(2,d+1)]
        for tail in product(*(range(1,b+1) for b in caps)):
            yield (1,-s,*((-1)**j*c for j,c in enumerate(tail,2)))

def all_positive_sturm(a, s):
    p = Poly.from_list(a, x)
    return sum(q.count_roots(0,s)*e for q,e in p.sqf_list()[1])==p.degree()

def all_positive_hermite(a):
    # With alternating signs, no real root can be nonpositive.
    # The Hermite trace form of the root multiset is PSD iff every root is real.
    d = len(a)-1
    ps = [d]
    for k in range(1,2*d-1):
        v = -sum(a[j]*ps[k-j] for j in range(1,min(k-1,d)+1))
        ps.append(v-k*a[k] if k<=d else v)
    for m in range(1,d+1):
        for i in combinations(range(d),m):
            if Matrix([[ps[r+c] for c in i] for r in i]).det()<0:
                return False
    return True

for s,expected in EXPECTED.items():
    pool=list(candidates(s))
    sturm={a for a in pool if all_positive_sturm(a,s)}
    hermite={a for a in pool if all_positive_hermite(a)}
    assert sturm==hermite==expected
    print(f"Defect {s}: both exact root tests retain {len(sturm)} of {len(pool)} candidates")
    for a in sorted(sturm,key=lambda a:(len(a),a)): print(a)

p=5
# Frobenius-degree and resultant bounds in the text.
assert [(5**2*c) for c in (2,4)]==[50,100]
assert [k for k in range(1,101) if gcd(100,k*k)==k*k and (k&(k-1))==0]==[1,2]
assert [n for n in range(1,21) if 20%(n*n)==0]==[1,2]
assert [n for n in range(1,26) if 25%(n*n)==0]==[1,5]
assert 2*32<82 and 2*35<82 and 2*34<81 and 2**4>4

def v_p(n):
    v=0
    while n%p==0: v,n=v+1,n//p
    return v

z=(625,375,105,15,1)
pv=tuple(map(v_p,z))
assert pv==(4,3,1,1,0)
def slope(a,b): return Fraction(pv[b]-pv[a],b-a)
assert slope(0,2)<slope(2,4) and slope(0,1)>slope(0,2) and slope(2,3)>slope(2,4)
assert (-slope(0,2)/2,-slope(2,4)/2)==(Fraction(3,4),Fraction(1,4))
assert all(2 % q.denominator for q in (-slope(0,2)/2,-slope(2,4)/2))
assert v_p((-5)**2+5*(-5)+25)-v_p(25)//2==1
print("Exact kernel, valuation and Newton polygon checks passed.")
