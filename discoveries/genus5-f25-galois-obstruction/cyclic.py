from elliptic import *
A0=lambda x,y:plus[x][y]
A1=lambda x,y:mul[x][y]
sub=lambda x,y:plus[x][neg[y]]
sq=lambda x:mul[x][x]
fourth={power(x,4) for x in range(1,25)}
twist=[]
for x in range(1,25):
 if x not in {mul[z][y] for z in twist for y in fourth}:twist.append(x)
assert len(twist)==4
def rows(P,R,A):
 Q=point_add(P,negate(R),A)
 if Q is O:return ([0,0,0,1],[0,0,1,0])
 x,y=Q
 if y:
  y1=mul[plus[mul[3][sq(x)]][A]][inv[mul[2][y]]]
  d=[0,1,y1,mul[2][x]]
 else:d=[0,0,1,0]
 return [1,x,y,sq(x)],d
def ns(m):
 m=[a[:] for a in m];piv=[]
 for i in range(4):
  p=next((j for j in range(len(piv),len(m)) if m[j][i]),None)
  if p is None:continue
  k=len(piv);piv.append(i);m[k],m[p]=m[p],m[k]
  m[k]=[mul[a][inv[m[k][i]]] for a in m[k]]
  for j in range(len(m)):
   if j!=k:
    lam=m[j][i];m[j]=[sub(a,mul[lam][b]) for a,b in zip(m[j],m[k])]
 free=[i for i in range(4) if i not in piv]
 assert len(free)==1,(m,piv)
 u=free[0];v=[0]*4;v[u]=1
 for i,k in enumerate(piv):v[k]=neg[m[i][u]]
 return v
def sumf(z):
 r=0
 for v in z:r=plus[r][v]
 return r
def dot(a,b):return sumf(mul[x][y] for x,y in zip(a,b))
def extension_rows(a,rad,R,A):
 # Work in the quadratic algebra k[w]/(w^2-rad). Here rad is nonsquare.
 def ap(a,b):return (plus[a[0]][b[0]],plus[a[1]][b[1]])
 def op(a):return tuple(neg[v] for v in a)
 def mp(a,b):return (plus[mul[a[0]][b[0]]][mul[rad][mul[a[1]][b[1]]]],plus[mul[a[0]][b[1]]][mul[a[1]][b[0]]])
 if R is O: z=[(1,0),(a,0),(0,1),(sq(a),0)]
 else:
  x,y=R
  assert a!=x
  sc=inv[sub(a,x)]
  lam=(mul[y][sc],sc) # (w + y)/(a - x) for (a,w)+(-R)
  X=ap(mp(lam,lam),(neg[plus[a][x]],0))
  Y=ap(mp(lam,ap((x,0),op(X))),(y,0))
  z=[(1,0),X,Y,mp(X,X)]
 return [list(row) for row in zip(*z)]
def p_lead(P,R,A,coeff):
 a,b,c,d=coeff
 Q=point_add(P,negate(R),A)
 if Q is O:return b # regularized double zero: x has a double pole
 x,y=Q
 dF=plus[mul[3][sq(x)]][A]
 if not y:return mul[plus[b][mul[mul[2][x]][d]]][inv[dF]]
 y1=mul[dF][inv[mul[2][y]]]
 y2=mul[sub(mul[3][x],sq(y1))][inv[mul[2][y]]]
 return plus[mul[c][y2]][d]
def nonbranch_lead(P,R,A,coeff):
 if P==R:return coeff[3] # order -4, leading x^2 coefficient
 return dot(rows(P,R,A)[0],coeff)
seen=set(); classes=trials=0; hist=Counter()
for A,B in product(M,repeat=2):
 if (A,B) in seen:continue
 for u in range(1,q):seen.add((mul[power(u,4)][A],mul[power(u,6)][B]))
 if not plus[mul[4][power(A,3)]][mul[2][power(B,2)]]:continue
 ys=[plus[plus[power(x,3)][mul[A][x]]][B] for x in M]
 Ps=[O]+[(x,y) for x in M for y in M if mul[y][y]==ys[x]]
 if len(Ps)!=32:continue
 classes+=1
 ts=[O] # Translation sets the actual intermediate square-root bundle to O.
 for a in M:
  rad=ys[a]
  if not rad:continue
  base=sum(fchar(P,O,a,A) for P in Ps)
  if abs(base)!=10:continue
  br=[P for P in Ps if P is not O and P[0]==a]
  for R in Ps:
   twice=point_add(R,R,A)
   qr=[rows(P,R,A)[0] for P in br] if br else extension_rows(a,rad,R,A)
   for T in ts:
    P=point_add(twice,T,A)
    if P in br:continue
    vec=ns(qr+list(rows(P,R,A)))
    seed=p_lead(P,R,A,vec);assert seed
    led=[nonbranch_lead(Q,R,A,vec) for Q in Ps if Q not in br and Q!=P]
    assert 0 not in led
    for twistc in twist:
     v=mul[twistc][seed]
     middle=len(Ps)+chi[v]+sum(chi[mul[twistc][z]] for z in led)
     assert middle in (22,42),middle
     if middle!=42:continue
     N=len(br)+sum(mul[y][y]==v for y in M)+sum(sum(power(y,4)==mul[twistc][z] for y in M) for z in led)
     independent=len(br)+(2 if v in squares else 0)+4*sum(mul[twistc][z] in fourth for z in led)
     assert N==independent
     hist[N]+=1;trials+=1
     if N>=72:print('HIT',A,B,a,R,T,P,vec,twistc,N)
print(classes,trials,max(hist),sorted(hist.items()))
