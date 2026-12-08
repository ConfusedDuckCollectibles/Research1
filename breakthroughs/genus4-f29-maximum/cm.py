from itertools import product
def mul(a,b):return (a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1])
for p in [2,3,7]:
 assert all((w*w-w-1)%p for w in range(p))
for p in [2,3]:
 roots=[x for x in product(range(p),repeat=2) if all((a+b+c)%p==0 for a,b,c in zip(mul(x,x),mul(x,(9,1)),(29,0)))]
 assert not roots
assert [w for w in range(5) if (w*w-w-1)%5==0]==[3]
assert all((x*x+12*x+29)%5 for x in range(5))
assert 34**2-34*19-19**2==149
print('CM discriminant and residue checks passed')
