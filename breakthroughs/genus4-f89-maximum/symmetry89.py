"""Exact action of translations by a rational order-three point on the cubic sections."""
from data89 import *
import data89 as db

def solve(a,b):
    a=[list(u)+[w] for u,w in zip(a,b)]
    for j in range(len(a)):
      k=next(k for k in range(j,len(a)) if a[k][j])
      a[k],a[j]=a[j],a[k]
      s=pow(a[j][j],-1,p);a[j]=[x*s%p for x in a[j]]
      for k in range(len(a)):
       if k!=j:a[k]=[(x-a[k][j]*y)%p for x,y in zip(a[k],a[j])]
    return [r[-1] for r in a]

def matmul(a,b):return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(6))%p for j in range(6)) for i in range(6))
def normalize(M):
    scale=pow(next(x for r in M for x in r if x),-1,p)
    return tuple(tuple(x*scale%p for x in row) for row in M)

def action(a,b,which):
 db.A,db.B=a,b
 rational=[(S(x),S(y)) for x in range(p) for y in range(p) if (y*y-x*(x*x+a*x+b))%p==0]+[O]
 T=next(R for R in rational if R and group(group(R,R,a,b),R,a,b)==O)
 N=T[0],neg(T[1])
 ty=div(add(add(mul(S(3),mul(N[0],N[0])),mul(S(2*a),N[0])),S(b)),mul(S(2),N[1]))
 if which:
  triple={group(group(R,R,a,b),R,a,b) for R in rational}
  P=next(R for R in rational if R and R[1]!=z and R not in triple and swap(R,b)[0]!=R[0])
  ev,M,F=newbase(a,b,P)
  u=ordinary_uv(P,N)
  du=div(sub(ty,u),sub(N[0],P[0]))
  K=lin_kernel([[1,N[0][0],u[0]],[0,1,du[0]]])
  assert len(K)==1
  rr=lambda R:contract(ev(R)[3:],K[0])
  Pc=group(P,N,a,b)
  assert rr(N)==rr(Pc)==z
 else:
  ev,M,F=base0(a,b)
  rr=lambda R:sub(sub(R[1],N[1]),mul(ty,sub(R[0],N[0])))
  assert rr(N)==z
 old=[]; new=[]
 for R in rational:
  U=group(R,T,a,b)
  if any(J in M or swap(J,b) in M for J in (R,U)):continue
  r,rs=rr(R),rr(swap(R,b))
  if not all((r!=z,rs!=z)):continue
  f=ev(R);g=ev(U);w=div(mul(r,r),rs)
  old.append([c[0] for c in f])
  new.append([mul(w if i<3 else r,c)[0] for i,c in enumerate(g)])
 out=[[0]*6 for j in range(6)]
 for j in [0,3]:
  # choose independent evaluation triples
  for k in __import__('itertools').combinations(range(min(35,len(old))),3):
   a0=[old[i][j:j+3] for i in k]
   try:v=[solve(a0,[new[i][c] for i in k]) for c in range(j,j+3)]
   except StopIteration:continue
   for c in range(3):
    for r in range(3):out[j+r][j+c]=v[c][r]
   break
  else: raise AssertionError
 for u,v in zip(old,new):
  assert all(sum(x*y for x,y in zip(u,c))%p==r for c,r in zip(zip(*out),v))
 Lie=normalize(tuple(map(tuple,out)))
 Id=tuple(tuple(int(i==j) for j in range(6)) for i in range(6))
 assert normalize(matmul(Lie,matmul(Lie,Lie)))==Id and Lie!=Id
 gens=[Lie]
 if not which:
  J=tuple(tuple((-1 if i==j and i in (2,5) else int(i==j))%p for j in range(6)) for i in range(6))
  gens+=[J]
 G={Id}; todo=[Id]
 while todo:
  x=todo.pop()
  for y in gens:
   w=normalize(matmul(x,y))
   if w not in G:G.add(w);todo.append(w)
  assert len(G)<=6
 assert len(G)==(3 if which else 6)
 print('translations',a,b,which,'point',T,'group',len(G),'certified evaluations',len(old))
 return sorted(G)
if __name__=='__main__':
 for i,ab in enumerate(BASES):
  for j in [0,1]:
   G=action(*source(ab),j)
   with open(f'sym{i}{j}.txt','w') as f:
    print(len(G),file=f)
    for g in G:
     for row in g:print(*row,file=f)
