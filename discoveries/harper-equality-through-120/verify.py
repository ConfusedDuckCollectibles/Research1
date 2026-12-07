from profiles import *
def check(n):
 S=[K0(n)+a for a in O[:8]]
 T=top(n,S+sorted(2**n+1-H(n)-k for k in S))
 m=n-3;k,q,p,r,l,u=T[0]
 assert (T[1][0],T[2][:3],T[3][:3],T[4])==(k+1,(k+3,q+1,p),(k+4,q+1,p),(k+10,q+2,p+1,r+1,l,u))
 assert all(k<=z[0]<=k+H(n) for z in T)
 cs=lambda kk:pred(0,kk//2,lambda c:F(n-1,c)+c<=kk)
 assert cs(k+3)==cs(k+1)+1
 P={(j,p) for k,j,p,r,l,u in T}|{(p,u) for k,j,p,r,l,u in T}
 # Neighborhood at any prefix has upper section exactly its lower section.
 # Two pairs with same output force a section count equality up front.
 assert {(q,p),(q+1,p),(q+2,p+1),(p,u),(p+1,u)}<=P
 N=2**m
 R={q-1}|{a for pair in P for a in pair}
 R=sorted(R|{N-a for a in R})
 L={s:max(0,s-N//2) for s in R};U={s:min(N//2,s//2) for s in R}
 def up(s,l,u):
  L[s]=max(L[s],l);U[s]=min(U[s],u)
  assert L[s]<=U[s]
 for a,b in P:
  mx=pred(L[a],U[a],lambda c:F(m-1,c)+c<=a)
  mn=-pred(-U[a],-L[a],lambda c:F(m-1,a+c)+a+c<=b)
  up(a,mn,mx)
 for _ in range(100):
  old=L.copy(),U.copy()
  for a,b in zip(R,R[1:]):
   up(b,L[a],U[a]+b-a);up(a,L[b]-(b-a),U[b])
  for a,b in P:
   up(b,a-U[a],a-L[a]);up(a,a-U[b],a-L[b])
  for a in R:up(N-a,N//2-a+L[a],N//2-a+U[a])
  if old==(L,U):break
 else:raise ArithmeticError('no converge')
 if L[q]!=U[q]:
  print('unknown',n,L[q],U[q]);return False
 a=L[q];b=q-a
 assert F(m-1,a+1)==b
 assert b>=1
 # The q-th mask omits bit m: if it contained m it would have same lower count
 # as its predecessor; prove via the preceding rank's upper count to certify.
 assert L[q-1]==U[q-1]==a
 # The lower dimensions' necessary upper section equality for each exact neighborhood
 # gives c(q+1)=a+1,c(p+1)=b+1,c(q+2)=a+1, and exact identical neighborhoods
 # for the projected ranks b,b+1, so both contain m-1 after gap=3 argument.
 return n,q,b,a
if __name__=='__main__':
 import sys
 for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
  x=check(n)
  if not x:break
  print(x,flush=True)
