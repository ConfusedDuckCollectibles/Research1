from itertools import product
from collections import Counter
from pathlib import Path
def mul(a,b):
 c=0
 while b:
  if b&1:c^=a
  b>>=1
  a<<=1
  if a&32:a^=37
 return c
M=[[mul(a,b) for b in range(32)] for a in range(32)]
iv=[0]+[M[a].index(1) for a in range(1,32)]
sq=lambda a:M[a][a]
O=None; T=(0,1)
P=[O]+[(x,y) for x,y in product(range(32),repeat=2) if sq(y)^M[x][y]==M[x][sq(x)]^1]
assert len(P)==44
def neg(p):
 return None if p is None else (p[0],p[0]^p[1])
def add(p,q):
 if p is None:return q
 if q is None:return p
 x,y=p;u,v=q
 if x==u:
  if y!=v or x==0:return None
  L=x^M[y][iv[x]]
 else:L=M[y^v][iv[x^u]]
 w=sq(L)^L^x^u
 return w,M[L][x^w]^y^w
def F(p):
 return None if p is None else tuple(map(sq,p))
def V(p):
 return neg(add(p,F(p)))
for p in P:
 assert F(V(p))==add(p,p)
 if p not in (O,T):
  assert V(p)[0]==p[0]^iv[p[0]]
def regs(p,side):
 x,y=p
 return (1,x,y,sq(x),M[x][y]) if side==0 else (1,x,y,iv[x],M[y^1][iv[x]])
def outer(a,b):
 return [M[x][y] for x in a for y in b]
A=[outer(regs(V(p),0),regs(F(p),1)) for p in P if p not in (O,T)]
assert len(A)==42
piv=[]
for i in range(25):
 k=next((k for k in range(len(piv),len(A)) if A[k][i]),None)
 if k is None:continue
 j=len(piv); piv.append(i); A[k],A[j]=A[j],A[k]
 A[j]=[M[v][iv[A[j][i]]] for v in A[j]]
 for k in range(len(A)):
  if k==j or not A[k][i]:continue
  A[k]=[v^M[w][A[k][i]] for v,w in zip(A[k],A[j])]
B=[]
for i in range(25):
 if i in piv:continue
 v=[0]*25;v[i]=1
 for j,k in enumerate(piv):v[k]=A[j][i]
 B.append(v)
assert len(B)==5
def xor(it):
 ans=0
 for a in it:ans^=a
 return ans
# Sparse Laurent series; coefficients above MAX are unnecessary when extracting
# at orders in [-7,1] given pole bounds and the exact support multiplicities.
MAX=18
def ps(a,b):
 c=a.copy()
 for k,v in b.items():c[k]=c.get(k,0)^v
 return {k:v for k,v in c.items() if v}
def pm(a,b):
 c={}
 for i,v in a.items():
  for j,w in b.items():
   if i+j<=MAX:
    c[i+j]=c.get(i+j,0)^M[v][w]
 return {k:v for k,v in c.items() if v}
def shift(a,i):
 return {k+i:v for k,v in a.items()}
def pi(a):
 i=min(a);c={0:iv[a[i]]}
 for n in range(1,MAX-3):
  c[n]=M[c[0]][xor(M[a.get(i+j,0)][c[n-j]] for j in range(1,n+1))]
 return {k-i:v for k,v in c.items() if v}
one={0:1}
def jets(p):
 if p is None:
  U={0:1}
  for n in range(1,MAX+1):
   residual=ps(ps(pm(pm(U,U),ps(one,{1:1})),pm(pm(U,U),U)),{6:1})
   if residual.get(n):U[n]=1
  return shift(U,-2),shift(U,-3)
 x,y=p
 if x:
  X={0:x,1:1};Y={0:y} if y else {}
  for n in range(1,MAX+1):
   residual=ps(ps(pm(Y,Y),pm(X,Y)),ps(pm(pm(X,X),X),one))
   if residual.get(n):Y[n]=M[residual[n]][iv[x]]
 else:
  X={};Y={0:1,1:1}
  for n in range(1,MAX+1):
   residual=ps(ps(pm(Y,Y),pm(X,Y)),ps(pm(pm(X,X),X),one))
   if residual.get(n):X[n]=residual[n]
 assert not ps(ps(pm(Y,Y),pm(X,Y)),ps(pm(pm(X,X),X),one))
 return X,Y
J={}
for p in P:
 x,y=jets(p);inv=pi(x)
 J[p]=((one,x,y,pm(x,x),pm(x,y)),(one,x,y,inv,pm(ps(y,one),inv)))
F1=Path("eval32.txt").open("w")
coords=[];zero=[];lineord=Counter()
for p,q in product(P,repeat=2):
 d3=F(p)==neg(V(q));d3p=F(p)==V(q)
 supp=int(p is None)+int(q is None)+d3
 lo=d3+d3p-4*int(p is None)-2*int(q is None)-2*int(q==T)
 x,y=jets(p)[0],jets(q)[0]
 L=ps(ps(pm(x,x),y),pi(y))
 assert min(L)==lo,(p,q,lo,L)
 coeff=[pm(a,b).get(lo-supp,0) for a,b in product(J[p][0],J[q][1])]
 e=[xor(M[b][c] for b,c in zip(v,coeff)) for v in B]
 if not any(e):zero.append((p,q))
 lineord[lo,supp]+=1
 print(*e,file=F1)
 coords.append((p,q))
F1.close()
print('basis',B,'point count',len(coords),'basepoints',zero,'jet orders',lineord)
def powm(c,k):
 if k<0:return powm(iv[c],-k)
 r=1
 for _ in range(k):r=M[r][c]
 return r
G=Path("jet32.txt").open("w")
for p,q in coords:
 d3=F(p)==neg(V(q));d3p=F(p)==V(q)
 supp=int(p is None)+int(q is None)+d3
 lo=d3+d3p-4*int(p is None)-2*int(q is None)-2*int(q==T)
 val=[]
 for c in (1,2,3,4,5):
  bset=[{k:M[t][powm(c,k)] for k,t in b.items()} for b in J[q][1]]
  raw=[pm(a,b) for a,b in product(J[p][0],bset)]
  for offset in (0,1,2):
   v=[s.get(lo-supp+offset,0) for s in raw]
   val += [xor(M[b][c] for b,c in zip(w,v)) for w in B]
 print(*val,file=G)
G.close()
