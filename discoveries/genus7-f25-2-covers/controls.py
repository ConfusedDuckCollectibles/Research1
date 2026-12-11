"""Replay branch-pattern completeness, plus literal examples for both ranks."""
from itertools import product
def partitions(n,m=1):
    if not n: yield ()
    for d in range(m,n+1):
        for tail in partitions(n-d,d): yield (d,)+tail
# Full support with at least 3 independent squareclasses requires >=4 closed
# places (one parity equation). Exactly one odd-degree place is impossible.
classes=[p for p in partitions(7) if len(p)>=4 and sum(d%2 for d in p)>=3]
assert set(classes)=={(1,)*7,(1,)*5+(2,),(1,)*4+(3,),(1,)*3+(2,2),(1,)*3+(4,),(1,1,2,3)}
assert all((6%(2**(r-2))) != 0 for r in range(4,12))
def a(x,y): return (x%5+y%5)%5+5*((x//5+y//5)%5)
def mul(x,y): return (x%5*(y%5)+2*(x//5)*(y//5))%5+5*((x%5*(y//5)+(y%5)*(x//5))%5)
def neg(x): return next(y for y in range(25) if not a(x,y))
def ev(p,x):
    z=0
    for c in p[::-1]: z=a(c,mul(z,x))
    return z
rt={x:sum(mul(u,u)==x for u in range(25)) for x in range(25)}
# Rank 2: h=x^2-1 and the two monic quartics in the note.
two=4
for x in range(25):
    h=ev([4,0,1],x); q=ev([1,0,1,0,1],x); r=ev([1,5,1,5,1],x)
    if h: two+=rt[mul(h,q)]*rt[mul(h,r)]
    else:
        assert q and r
        two+=sum(mul(mul(y,y),q)==r for y in range(25))
assert two==84
# Rank 3, all branch points rational. Only independent local unramified
# quadratic equations are imposed; solve their residues by brute field roots.
masks=(65,114,108); twists=(5,5,5); roots=(0,1,2,3,4,5)
three=0
for x in list(range(25))+[None]:
    lab=[]; units=[]
    for mask,tw in zip(masks,twists):
        at=6 if x is None else (roots.index(x) if x in roots else None)
        lab.append(0 if at is None else (mask>>at)&1)
        z=tw
        if x is not None:
            for i,y in enumerate(roots):
                if (mask>>i)&1 and x!=y: z=mul(z,a(x,neg(y)))
        units.append(z)
    for j in range(1,8):
        if sum(lab[k] for k in range(3) if (j>>k)&1)%2:continue
        u=1
        for k in range(3):
            if (j>>k)&1:u=mul(u,units[k])
        if not any(mul(v,v)==u for v in range(25)):break
    else:
        three+=4 if any(lab) else 8
assert three==84
print('Branch partitions and literal rank-two and rank-three witnesses verified.')
