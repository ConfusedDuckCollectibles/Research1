from fractions import Fraction as Q
from itertools import combinations, permutations

Id = tuple(range(4))
def mul(a,b):
    return tuple(a[i] for i in b)

G = {p for p in permutations(Id)
     if sum(p[i]>p[j] for i,j in combinations(Id,2))%2==0}
a = (1,0,3,2)   # (01)(23)
b = (1,2,0,3)   # (012)
A = {Id,a}
B = {Id,b,mul(b,b)}
V = {p for p in G if mul(p,p)==Id}

def cosets(H):
    return {frozenset(mul(g,h) for h in H) for g in G}

def fixed(H,I,f):
    def act(g,c):
        return frozenset(mul(g,h) for h in c)
    orbits = {frozenset(act(i,c) for i in I) for c in cosets(H)}
    return sum(frozenset(act(f,c) for c in orb)==orb for orb in orbits)

cases = [({Id},Id),({Id},a),({Id},b),(A,Id),(A,next(iter(V-A))),(B,Id)]
rows = [tuple(fixed(H,I,f) for H in [B,V,{Id}]) for I,f in cases]
assert rows==[(4,3,12),(0,3,0),(1,0,0),(2,3,6),(0,3,0),(2,1,4)]
for c,x,z in rows:
    assert z==x+3*(c-1)
    print('fiber C,X,Z:',c,x,z,'  excess X-(C-1):',x-c+1)

def upper(b,n):
    return 640+50*b-Q((n-32)**2,b)-n

for b,n in [(2,40),(3,42),(4,49)]:
    assert upper(b,n)<720
    print('b, n, bound on X2-X1:',b,n,upper(b,n))

for extra in [False,True]:
    tr1=[-6]*3+([-10] if extra else [])
    tr2=[t*t-50 for t in tr1]
    x1,x2=26-sum(tr1),626-sum(tr2)
    z1,z2=x1+120,x2-600
    assert z2<z1
    print('prior X1,X2,Z1,Z2:',x1,x2,z1,z2)
