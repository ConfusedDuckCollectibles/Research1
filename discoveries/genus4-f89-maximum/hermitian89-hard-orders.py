"""Preliminary exact involutions on representatives of saturated O-lattices."""
from itertools import product
from collections import Counter
from math import isqrt
import runpy,json,sys
from sympy import Matrix,I,sqrt
from pathlib import Path
A=runpy.run_path('hermitian89-enum.py')
N,mul,co,add=[A[k] for k in ('N','mul','co','aplus')]
z=(0,0)
def inn(U,V):return tuple(map(sum,zip(*(mul(co(a),b) for a,b in zip(U,V)))))
def action(H,v):return tuple(inn(tuple(map(co,r)),v) for r in H)
def prodcol(U,V):return tuple(inn(tuple(map(co,r)),V) for r in zip(*U))
def mat_to_bits(U):return tuple((sum((a%2)<<i for i,(a,b) in enumerate(x)),sum((b%2)<<i for i,(a,b) in enumerate(x))) for x in U)
def combine(cols,b):return reduce_xor(cols[i] for i in range(4) if b>>i&1)
def reduce_xor(v):
 r=0
 for x in v:r^=x
 return r
def shell(H,lengths):
 M=Matrix([[a+I*sqrt(2)*b for a,b in row] for row in H]).inv()
 G={}
 for n in lengths:
  L=[int(n*M[i,i].expand().simplify()) for i in range(4)]
  P=[[(j,k) for j in range(-isqrt(x),isqrt(x)+1) for k in range(-isqrt(x//2),isqrt(x//2)+1) if N((j,k))<=x] for x in L]
  G[n]=[(v,action(H,v)) for v in product(*P)]
  G[n]=[(v,w) for v,w in G[n] if inn(v,w)==(n,0)]
 return G
def iso(H,G,S,cols=()):
 j=len(cols)
 if j==4:
  yield cols;return
 n=G[j][j][0]
 for P,HP in S[n]:
  if all(inn(Q,HP)==G[i][j] for i,Q in enumerate(cols)):
   yield from iso(H,G,S,cols+(P,))
def Hrow(m):return tuple(tuple(tuple(c) for c in row) for row in m)
def run(H,left):
 L=tuple(sum((a%2)<<j for j,(a,b) in enumerate(row)) for row in H)
 S=shell(H,{1,2,3})
 equivalent=[G for G in left if next(iso(H,G,S),None) is not None]
 roots=[mat_to_bits((P,)*4)[0] for P,HP in S[2]]
 Id=tuple(tuple((int(i==j),0) for i in range(4)) for j in range(4))
 inv=Counter();autos=[]
 negId=tuple(tuple((-a,-b) for a,b in row) for row in Id)
 for U in iso(H,H,S):
  V=U; order=1
  while V!=Id and order<=60:V=tuple(prodcol(U,P) for P in V);order+=1
  assert order<=60
  if order in (1,2):
   sq=tuple(prodcol(U,P) for P in U)
   assert sq==Id
   tr=tuple(map(sum,zip(*(U[i][i] for i in range(4)))))
   if abs(tr[0])==4:continue
   kind=('involution',tr[0])
  elif order==4 and tuple(prodcol(U,P) for P in U)==negId:
   kind=('hyperelliptic',4)
  else:kind=('other',order)
  a,b=zip(*mat_to_bits(U));autos.append((a,b,kind));inv[kind]+=1
 print('representative',H,'equivalent',len(equivalent),'involutions',dict(inv),flush=True)
 bucket=Counter()
 for C in product(range(16),repeat=4):
  if any(((L[i]&C[j]).bit_count()+(L[j]&C[i]).bit_count()+H[i][j][1])%2 for i in range(4) for j in range(i)):
   continue
  if any(combine(C,u) in (v,v^u) for u,v in roots):continue
  psi=set()
  for a,b,tr in autos:
   if all(b[j]^combine(a,C[j])==combine(C,a[j]) for j in range(4)):psi.add(tr)
  bucket[tuple(sorted(psi))]+=1
 print('remaining W',dict(bucket),flush=True)
 return equivalent
D=[Hrow(H) for H,o,t,k in json.loads(Path('hermitian89-r4-summary.json').read_text()) if k.get('not-covered') and t==32]
while D:
 H=min(D,key=lambda G:sum(G[i][i][0] for i in range(4)))
 eq=set(run(H,D));assert H in eq
 D=[k for k in D if k not in eq]
