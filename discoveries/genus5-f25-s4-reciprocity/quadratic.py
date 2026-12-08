from reciprocity import *
bs=next(x for x in K if not roots[x])
def S4(x,y):return A[x%625][y%625]+625*A[x//625][y//625]
def N4(x):return N[x%625]+625*N[x//625]
def P4(x,y):
 a,b=x%625,x//625;c,d=y%625,y//625
 return A[M[a][c]][M[bs][M[b][d]]]+625*A[M[a][d]][M[b][c]]
def pr4(*w):
 a=1
 for b in w:a=P4(a,b)
 return a
def sm4(*w):
 a=0
 for b in w:a=S4(a,b)
 return a
def norm4(x):return A[M[x%625][x%625]][N[M[bs][M[x//625][x//625]]]]
def cd4(a,b):return P4(a,P4(b%625+625*N[b//625],I[norm4(b)]))
def root4(d):
 if d==0:return [0]
 if roots[d]:return roots[d]
 x=roots[M[d][I[bs]]][0]
 return [625*x,625*N[x]]
def quad4(a,b,c):
 if not a:return [cd4(N4(c),b)]
 d=sm4(P4(b,b),N4(pr4(4,a,c)));u=pr4(2,a)
 return [cd4(S4(N4(b),s),u)for s in root4(d)]
def canonical(x,y,t):
 s=pr4(t,t)
 h= (N4(sm4(pr4(x,S4(s,1)),1)), N4(pr4(t,sm4(pr4(x,S4(s,1)),1))), sm4(N4(pr4(x,sm4(pr4(s,s),1))),pr4(2,s),3))
 if any(h):return [h]
 assert max(x,y,t)<625 and y
 y1=cd4(sm4(pr4(3,x,x),4),P4(2,y))
 yh=cd4(sm4(P4(3,x),N4(P4(y1,y1))),P4(2,y))
 ans=[]
 for u in quad4(pr4(x,t),S4(s,1),N4(yh)):
  a=N4(sm4(s,1,pr4(2,x,t,u)))
  c=sm4(N4(sm4(P4(s,s),1)),P4(sm4(N4(pr4(4,x,s,t)),P4(4,t)),u))
  assert a or c
  ans.append((a,P4(a,t),c))
 return ans
def sub(a,b):return A[a][N[b]]
def fibres(x,y):
 a=M[2][x];b=A[1][x];c=N[y]
 ts=[t for t in K if A[M[t][A[M[a][M[t][t]]][b]]][c]==0]
 if not ts:return []
 if len(ts)==3:return [canonical(x,y,t)[0]for t in ts]
 if len(ts)==2:
  r,s=ts
  if A[M[x][M[s][s]]][b]==0:r,s=s,r
  assert A[M[x][M[r][r]]][b]==0
  v=canonical(x,y,r)+canonical(x,y,s)
  assert len(v)==3;return v
 assert len(ts)==1
 r=ts[0]
 rr=quad4(a,M[a][r],A[M[a][M[r][r]]][b])
 assert len(rr)==2 and all(t>=625 for t in rr)
 return [canonical(x,y,t)[0]for t in [r,*rr]]
def lin4(l,p):return sm4(*(pr4(a,b)for a,b in zip(l,p)))
def constraints2(DD):
 choices=[(1<<i)|(1<<j) for i,j in combinations(range(len(ps)),2)]
 for l,m in sections:
  ch=0
  for d,P in DD:
   if d==2:
    w=linear(l,P,A,M);refv=cache.get((2,P))
    if refv is None:cache[2,P]=refv=refE(P,2)
    assert w
    v=p2(m2(w,refv),312)
   else:
    w=lin4(l,P);v0=lin4(ref,P)
    assert w and v0
    v=p2(norm4(P4(w,v0)),312)
   assert v in [1,4];ch^=(v==4)
  choices=[a for a in choices if (a&m).bit_count()%2==ch]
  if not choices:return []
 return choices
cy=Counter();matched=[]
for x in K:
 if not x:continue
 for y in roots[A[M[x][A[M[x][x]][4]]][1]]:
  if (x,y)<=(p2(x,25),p2(y,25)):continue
  assert x>=25 or y>=25
  P=fibres(x,y)
  if not P:cy[0]+=1;continue
  cy[sum(max(r)<625 for r in P)]+=1
  for i,T in enumerate(P):
   if max(T)>=625:continue
   u,v=[r for k,r in enumerate(P)if k!=i]
   if max(u)<625:DD=[(2,u),(2,v)]
   else:
    assert max(v)>=625
    DD=[(4,u)]
   ans=constraints2(DD)
   if ans:matched.append(((x,y),i,ans))
print('degree two E fibres',cy, 'remaining branches',len(matched),matched)
assert not matched
assert 2*sum(p*n for p,n in cy.items())+5+3*(18+7)==668
