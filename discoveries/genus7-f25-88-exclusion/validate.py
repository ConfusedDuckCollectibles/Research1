from init import O,o,oi,m,cb,bt
from sympy import Matrix,eye,zeros
z=iter(map(int,open('principal.txt').read().split()));N=next(z);n=16
assert N==8
G0=Matrix(4,4,lambda i,j:bt(o[i],o[j]))
V=G0.inv()
for h in range(N):
 G,*U=[Matrix(n,n,[next(z) for _ in range(n*n)]) for j in range(4)]
 R=[eye(n),*U]
 assert G.T==G and G.det()==25**4 and all(G[i,i]%2==0 for i in range(n))
 assert all(G[:i,:i].det()>0 for i in range(1,n+1))
 for i in range(4):
  adj=oi*cb(o[i])
  assert R[i].T*G==G*sum((adj[t]*R[t] for t in range(4)),zeros(n))
  for j in range(4):
   a=oi*m(o[i],o[j])
   assert R[j]*R[i]==sum((a[t]*R[t] for t in range(4)),zeros(n))
 cols=[r.T*G for r in R]
 for i in range(n):
  for j in range(n):
   assert all(x.q==1 for x in V*Matrix([r[i,j] for r in cols]))
 print('valid principal hermitian lattice',h)
