import sys,json
p=17
def rank(M):
 M=[r.copy() for r in M]; n=len(M[0]); piv=[]
 for c in range(n):
  k=len(piv); i=next((i for i in range(k,len(M)) if M[i][c]),None)
  if i is None: continue
  piv.append(c); M[k],M[i]=M[i],M[k]; m=pow(M[k][c],-1,p)
  M[k]=[(x*m)%p for x in M[k]]
  for j in range(len(M)):
   if j!=k and M[j][c]:
    a=M[j][c];M[j]=[(x-a*y)%p for x,y in zip(M[j],M[k])]
 return piv,M
def basis(M):
 piv,V=rank(M);n=len(M[0]);X=[]
 for j in range(n):
  if j in piv:continue
  u=[0]*n;u[j]=1
  for c,v in zip(piv,V):u[c]=(-v[j])%p
  X.append(u)
 return list(map(list,zip(*X))) if X else [[] for i in range(n)]
def decode(s):
 n=ord(s[0])-63; r=n//2
 assert len(s)==1+(n*(n-1)//2+5)//6
 a=[[0]*r for i in range(r)]; k=0
 for y in range(n):
  for x in range(y):
   v=((ord(s[1+k//6])-63)>>(5-k%6))&1;k+=1
   if v:
    assert x<r<=y
    a[x][y-r]=1
 assert all(sum(v)==3 for v in a) and all(sum(v)==3 for v in zip(*a))
 assert all(sum(x*y for x,y in zip(a[i],a[j]))<=1 for i in range(r) for j in range(i))
 return a
def verify(rows):
 hist={};hits=[]
 for line in rows:
  A=decode(line);k=len(A)-len(rank(A)[0]);hist[k]=hist.get(k,0)+1
  if k>=3:
   W=basis(A);V=basis(list(map(list,zip(*A))))
   hits.append({'graph6':line,'W':W,'V':V})
 return {'n':len(rows),'nullities':hist,'hits':hits}
for path in sys.argv[1:]:
 r=verify([line.strip() for line in open(path) if line.strip()]);print(path,json.dumps(r))
