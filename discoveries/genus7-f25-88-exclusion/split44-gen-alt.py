from itertools import product
import struct
Q=25
def M0(a,b):return (a%5*(b%5)+3*(a//5)*(b//5))%5+5*((a%5*(b//5)+a//5*(b%5))%5)
M=[[M0(a,b) for b in range(Q)] for a in range(Q)]
A=[[(a%5+b%5)%5+5*((a//5+b//5)%5) for b in range(Q)] for a in range(Q)]
N=[(-a%5)%5+5*((-(a//5))%5) for a in range(Q)]
I=[0]+[M[a].index(1) for a in range(1,Q)]
S=sorted({M[a][a] for a in range(1,Q)})
def ev(f,x):
 a=0
 for c in f[::-1]:a=A[M[a][x]][c]
 return a
def sm(a):return (sum(v%5 for v in a)%5)+5*(sum(v//5 for v in a)%5)
def ptrim(a):
 a=list(a)
 while a and a[-1]==0:a.pop()
 return a
def pmul(a,b):
 c=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]=A[c[i+j]][M[x][y]]
 return ptrim(c)
def padd(a,b):
 c=[0]*max(len(a),len(b))
 for d in (a,b):
  for i,e in enumerate(d):c[i]=A[c[i]][e]
 return ptrim(c)
def pmod(a,b):
 a=ptrim(a)
 while len(a)>=len(b):
  s=M[N[a[-1]]][I[b[-1]]];d=len(a)-len(b)
  for i,x in enumerate(b):a[i+d]=A[a[i+d]][M[s][x]]
  a=ptrim(a)
 return a
def pad(a,n):return list(a)+[0]*(n-len(a))
def rref(a,n):
 a=[list(row) for row in a]
 row=0; piv=[]
 for col in range(n):
  j=next((i for i in range(row,len(a)) if a[i][col]),None)
  if j is None:continue
  a[j],a[row]=a[row],a[j]
  a[row]=[M[I[a[row][col]]][t] for t in a[row]]
  for j in range(len(a)):
   if j==row or not a[j][col]:continue
   c=N[a[j][col]]
   a[j]=[A[x][M[c][y]] for x,y in zip(a[j],a[row])]
  piv.append(col);row+=1
  if row==len(a): break
 return a,piv
def ker(eq,n):
 a,p=rref(eq,n)
 b=[]
 for j in range(n):
  if j in p:continue
  w=[0]*n;w[j]=1
  for i,k in enumerate(p):w[k]=N[a[i][j]]
  b.append(w)
 return b
def dot(a,b):return sm([M[x][y] for x,y in zip(a,b)])
f=[1,0,0,0,2,0,1]
P=[(x,y) for x in range(Q) for y in range(Q) if M[y][y]==ev(f,x)]
P.reverse()
D=[([1],[],1,1),([1],[],2,0),([1],[],0,2)]
for x,y in P:
 u=[N[x],1]
 D.extend([(u,[y],1,0),(u,[y],0,1)])
for c,d in product(range(Q),repeat=2):
 u=[c,d,1];fu=pmod(f,u)
 for a,b in product(range(Q),repeat=2):
  v=ptrim([a,b])
  if pmod(pmul(v,v),u)==fu:
   D.append((u,v,0,0))
assert len(P)==42 and len(D)==1225, (len(P),len(D))
assert all(pmod(f,u) for u,_,_,_ in D if len(u)>1)
def lifted(u,v,k):
 if k==1 or len(u)==1:return v
 r=len(u)-1; U=pmul(u,u);F=pmod(f,U)
 for t0 in product(range(Q),repeat=r):
  w=padd(v,pmul(u,t0))
  if pmod(pmul(w,w),U)==F:return w
 raise ValueError((u,v))
# y=±x³ (1+2/x²+1/x⁶)^1/2
Y=[1]
for k in range(1,9):
 Y.append(M[3][A[{2:2,6:1}.get(k,0)][N[sm([M[Y[j]][Y[k-j]] for j in range(1,k)])]]])
def sections(u,v,np,nm,k):
 r=len(u)-1;d=k*(1+max(np,nm)+r); nd=d+1; nb=max(d-2,0); n=nd+nb
 eq=[]
 if r:
  U=u if k==1 else pmul(u,u)
  w=lifted(u,v,k)
  cols=[]
  for j in range(n):
   h=([0]*j+[1]) if j<nd else [0]*(j-nd)+[N[c] for c in w]
   cols.append(pad(pmod(h,U),k*r))
  eq.extend(zip(*cols))
 for s,i in [(1,np),(4,nm)]:
  for p in range(k*(1+i+r)+1,d+1):
   eq.append([int(p==j) for j in range(nd)]+[M[s][Y[3+j-p]] if 3+j>=p else 0 for j in range(nb)])
 return ker(eq,n),nd,nb
def vectors(P,u,nd,nb,k):
 V=[]
 for x,y in P:
  c=ev(u,x)
  if c==0:continue
  p=[1]
  for _ in range(nd-1):p.append(M[p[-1]][x])
  w=I[c] if k==1 else M[I[c]][I[c]]
  V.append([M[w][h] for h in p]+[M[M[w][y]][h] for h in p[:nb]])
 return V
with open('systems-alt.bin','wb') as out, open('divisors-alt.txt','w') as divs:
 for u,v,np,nm in D:
  B,n,m=sections(u,v,np,nm,2); C,n1,m1=sections(u,v,np,nm,1)
  assert (len(B),len(C))==(7,3), (u,v,np,nm,len(B),len(C))
  V=[[dot(row,w) for w in B] for row in vectors(P,u,n,m,2)]
  W=[[dot(row,w) for w in C] for row in vectors(P,u,n1,m1,1)]
  _,p=rref(list(map(list,zip(*V))),len(V)); assert len(p)==7
  other=[j for j in range(len(V)) if j not in p]
  E=[V[j] for j in p]
  e,piv=rref([v+[int(i==j) for j in range(7)] for i,v in enumerate(E)],7)
  assert piv==list(range(7))
  inv=[w[7:] for w in e]
  R=[[dot(V[j], v) for v in zip(*inv)] for j in other]
  # Use low-support tests first.
  R.sort(key=lambda x:sum(v!=0 for v in x))
  sq=set()
  for coef in [(1,b,c) for b,c in product(range(Q),repeat=2)]+[(0,1,b) for b in range(Q)]+[(0,0,1)]:
   a=[dot(w,coef) for w in W]
   if 0 in a:continue
   x=[M[I[a[p[0]]]][a[i]] for i in p]
   x=[M[v][v] for v in x]
   h=0
   for v0 in x[1:]:h=h*Q+v0
   sq.add(h)
  divs.write(str((u,v,np,nm))+'\n')
  out.write(struct.pack('<BBH',len(R),0,len(sq)))
  out.write(bytes(sum(R,[])))
  out.write(struct.pack('<'+'I'*len(sq),*sorted(sq)))
print('wrote',len(D),'systems')

