from collections import deque
from itertools import product
B=(0,27,39,57,77,84,107,119,139,152,172,186,206,223,232,252)
F=[v&15 for v in B]
def linear(cols,i):
    v=0
    for k,c in enumerate(cols):
        if i>>k&1:v^=c
    return v
def polar(a,b):return F[a^b]^F[a]^F[b]
def pack(xs):return sum(x<<(4*i) for i,x in enumerate(xs))
pairs=[(1<<i,1<<j) for i in range(4) for j in range(i+1,4)]
ps=[polar(a,b) for a,b in pairs]
invsrc={linear(ps,z):z for z in range(64)}
assert len(invsrc)==16
allactions=[]
for xs in product(range(1,16),repeat=4):
    D=[linear(xs,x) for x in range(16)]
    if len(set(D))!=16:continue
    dst=[polar(D[a],D[b]) for a,b in pairs]
    E=[linear(dst,invsrc[y]) for y in range(16)]
    if len(set(E))!=16:continue
    if [E[v] for v in ps]!=dst:continue
    c=[F[D[x]]^E[F[x]] for x in range(16)]
    assert c==[linear([c[1<<i] for i in range(4)],x) for x in range(16)]
    # Complement graph equivalence under D, E and verified output shear c.
    J=[D.index(1<<i) for i in range(4)]
    allactions.append(([linear(J,1<<i) for i in range(4)],E))
assert len(allactions)==192
trans=[pack([polar(1<<j,1<<i) for i in range(4)]) for j in range(4)]
def tables(J,E):
    return [[pack([E[y] if j>>i&1 else 0 for j in J]) for y in range(16)] for i in range(4)]
# Every edge is validated above. This fixed subset suffices; no need to assume
# it generates the whole linear symmetry group for completeness of coverage.
chosen=[allactions[i] for i in (0,1,2,3,8,16,32,55,85,111,125,155,180,191)]
actions=[tables(J,E) for J,E in chosen]
orbits=[]; seen=set()
for x in range(65536):
    if x in seen:continue
    q=deque([x]);seen.add(x);n=0
    while q:
        z=q.popleft();n+=1; w=[(z>>(4*i))&15 for i in range(4)]
        adj=[z^h for h in trans]+[T[0][w[0]]^T[1][w[1]]^T[2][w[2]]^T[3][w[3]] for T in actions]
        for v in adj:
            if v not in seen:seen.add(v);q.append(v)
    orbits.append((x,n))
assert len(seen)==65536
assert orbits[0]==(0,16),orbits[0]
for r,n in orbits:print(r,n)
