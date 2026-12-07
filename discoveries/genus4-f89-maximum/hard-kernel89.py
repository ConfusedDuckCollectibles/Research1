"""Explicit (4,4,4,4) kernel for the unique hard F89 polarization."""
from itertools import product
from pathlib import Path
import json
Z=json.loads(Path('orthobasis89-n2.json').read_text())
H,U=Z['H'],Z['vectors']
D=json.loads(Path('hermitian89-r4-rankgate.json').read_text())
i=D.index(H)
C=next(list(map(int,l.split()[2:])) for l in Path('short-r4.out').read_text().splitlines() if l.startswith(f'left {i} '))
A=[sum((H[j][k][0]%2)<<j for j in range(4)) for k in range(4)]
def xor(xs):
 o=0
 for x in xs:o^=x
 return o
def act(A,x):return xor(A[j] for j in range(4) if x>>j&1)
def move(w,ts):
 v=[]
 for j in range(4):
  a=sum(x*U[i][j][0]-2*y*U[i][j][1] for i,(x,y) in enumerate(w))
  b=sum(x*U[i][j][1]+y*U[i][j][0] for i,(x,y) in enumerate(w))
  if a%2 or b%2:return
  v.append((a//2,b//2))
 re,im=[sum((q[k]&1)<<j for j,q in enumerate(v)) for k in range(2)]
 return act(A,im)==act(C,re)
Q=list(product(range(4),repeat=2))
K=[w for w in product(Q,repeat=4) if move(w,0)]
assert len(K)==256
def add(u,v):return tuple(((a+c)%4,(b+d)%4) for (a,b),(c,d) in zip(u,v))
O=((0,0),)*4
S={O};gens=[]
for w in sorted(K,key=lambda w:add(w,w)==O):
 if w in S:continue
 gens.append(w)
 T=S.copy()
 for i in range(3):
  T={add(w,t) for t in T};S|=T
assert S==set(K)
# Weil pairing of the torsion group in the product complex basis (1,ω).
def sym(w,v):return sum(a*d-b*c for (a,b),(c,d) in zip(w,v))%4
assert not any(sym(w,v) for w in gens for v in gens)
# Recompute the scaled-product Hermitian identity and graph matrix.
from sympy import Matrix,I,sqrt,simplify
G=Matrix([[a+b*I*sqrt(2) for a,b in row] for row in H])
UU=Matrix([[U[j][i][0]+U[j][i][1]*I*sqrt(2) for j in range(4)] for i in range(4)])
assert (UU.conjugate().T*G*UU).applyfunc(simplify)==2*Matrix.eye(4)
P,Q=[Matrix([[w[i][u] for w in gens] for i in range(4)]) for u in range(2)]
T=(P*Q.inv_mod(4)).applyfunc(lambda x:int(x)%4)
assert T.tolist()==[[1,1,1,1],[1,0,2,3],[1,2,0,1],[1,3,1,3]]
print('symmetric period graph matrix',T.tolist(),flush=True)
print('matrix index',i,'C',C,'generator orders',[2 if add(w,w)==O else 4 for w in gens],flush=True)
print('generators',gens,flush=True)
Path('hard-kernel89.json').write_text(json.dumps(dict(H=H,orthogonal_basis=U,C=C,generators=gens))+'\n')
