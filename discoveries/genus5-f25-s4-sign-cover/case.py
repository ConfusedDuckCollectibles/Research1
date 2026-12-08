from itertools import product
from math import comb
import sys
mod=int(sys.argv[1]) if len(sys.argv)>1 else 2
LIFT=int(sys.argv[2]) if len(sys.argv)>2 else 22
assert mod in (2,3) and LIFT in (22,44)
F=range(25)
add=[[((a+b)%5)+5*((a//5+b//5)%5) for b in F] for a in F]
# low digits must sum modulo 5 independent of high; (a+b)%5 handles this
mul=[[(a%5*(b%5)+mod*(a//5)*(b//5))%5+5*((a%5*(b//5)+a//5*(b%5))%5) for b in F] for a in F]
neg=[next(b for b in F if add[a][b]==0) for a in F]
iv=[0]+[mul[a].index(1) for a in range(1,25)]
sq={mul[a][a] for a in F}
ns=next(a for a in F if a not in sq)
rr={a:[b for b in F if mul[b][b]==a] for a in F}
chi=[0 if a==0 else 1 if a in sq else -1 for a in F]
def powr(x,n):
 a=1
 while n:
  if n&1:a=mul[a][x]
  x=mul[x][x];n//=2
 return a
cube={powr(x,3) for x in F if x}
gn=next(x for x in F if x and x not in cube)
tw=[1,gn,mul[gn][gn]]
def ev(coeff,x):
 a=0
 for b in reversed(coeff):a=add[mul[a][x]][b]
 return a
def taylor(co,p): 
 return [sumf(mul[mul[co[k]][comb(k,i)%5]][powr(p,k-i)]
           for k in range(i,len(co))) for i in range(len(co))]
def sumf(xs):
 a=0
 for x in xs:a=add[a][x]
 return a
def rootseries(c,y,L):
 a=[y];d=iv[mul[2][y]]
 for j in range(1,L):
  v=sumf(mul[a[i]][a[j-i]] for i in range(1,j))
  a.append(mul[d][add[c[j] if len(c)>j else 0][neg[v]]])
 return a
def kernel(rows,n):
 rr=0;piv=[]
 for col in range(n):
  i=next((j for j in range(rr,len(rows)) if rows[j][col]),None)
  if i is None:continue
  rows[i],rows[rr]=rows[rr],rows[i]
  k=iv[rows[rr][col]]
  r=rows[rr]=[mul[k][x] for x in rows[rr]]
  for j in range(rr+1,len(rows)):
   l=rows[j][col]
   if l:
    tab=mul[neg[l]];rj=rows[j]
    for z in range(col,n):rj[z]=add[rj[z]][tab[r[z]]]
  piv.append(col);rr+=1
 v=[0]*n
 free=set(range(n))-set(piv)
 if len(free)!=1:raise AssertionError((rr,len(rows),n))
 v[free.pop()]=1
 for row,col in reversed(list(zip(rows,piv))):
  v[col]=neg[sumf(mul[row[j]][v[j]] for j in range(col+1,n))]
 return v
def curve_points(f,V=F,m=mul,ar=add,roots=rr):
 def evv(x):return ar[m[ar[m[ar[m[f[3]][x]][f[2]]][x]][f[1]]][x]][f[0]]
 return [(x,y) for x in V for y in roots[evv(m[x][x])]]+[(None,y) for y in roots[f[3]]]
def build(f,pair):
 # div(u)=LIFT*(P-Q), with P=tau(Q): tau(x,y)=(-x,y); tau flips sign of y/x^3 at infinity
 q,y=pair
 if q is None:
  a=rootseries([f[3],0,f[2],0,f[1],0,f[0]],neg[y],2*LIFT)
  rows=[[int(j==LIFT-i) for i in range(LIFT+1)]+[a[j-LIFT+3+i] if j>=LIFT-3-i else 0 for i in range(LIFT-2)] for j in range(2*LIFT)]
  v=kernel(rows,2*LIFT-1)
  return (0,v[:LIFT+1],v[LIFT+1:],0)
 p=neg[q]
 if not y:return (1,[],[],0)
 coeff=[f[0],0,f[1],0,f[2],0,f[3]]
 zz=[]
 for x,yv in [(p,y),(q,neg[y])]:
  ar=rootseries(taylor(coeff,x),yv,LIFT+1)
  tls=[
   [mul[comb(i,j)%5][powr(x,i-j)] if i>=j else 0 for j in range(LIFT+1)]
   for i in range(LIFT+1)]
  cols=tls+[[sumf(mul[tls[i][k]][ar[j-k]] for k in range(min(i,j)+1)) for j in range(LIFT+1)]for i in range(LIFT-2)]
  zz.append(cols)
 v=kernel([[col[j] for col in cs] for cs in zz for j in range(LIFT)],2*LIFT-1)
 local=sumf(mul[c[LIFT]][a] for c,a in zip(zz[1],v))
 assert local
 return (2,v[:LIFT+1],v[LIFT+1:],local)

def evalfun(qy,fdata,points,A=add,M=mul,I=iv,N=neg):
 q,y=qy
 p=N[q] if q is not None else None
 mode,a,b,loc=fdata
 def e(c,x):
  z=0
  for v in reversed(c):z=A[M[z][x]][v]
  return z
 def pw(z,n):
  y=1
  for _ in range(n):y=M[y][z]
  return y
 for x,w in points:
  if mode==0:
   if x is None:yield None;continue
   val=A[e(a,x)][M[e(b,x)][w]]
  elif mode==1:
   if x in (p,q):yield None;continue
   val=1 if x is None else pw(M[A[x][N[p]]][I[A[x][N[q]]]],LIFT//2)
  else:
   if x==q:
    if w==y:yield None;continue
    val=loc
   elif x==p and w==y:yield None;continue
   elif x is None:val=A[a[-1]][M[b[-1]][w]]
   else:val=M[A[e(a,x)][M[e(b,x)][w]]][pw(I[A[x][N[q]]],LIFT)]
  assert val
  yield val

def shapes():
 totals=[0,0,0,0]
 for a in (1,ns):
  for b,c,d in product(F,F,(x for x in F if chi[x]==-1)):
   f=(d,c,b,a)
   # retain a lexicographically first even-sextic representative
   if any((mul[d][powr(iv[h],3)],mul[c][powr(iv[h],2)],mul[b][iv[h]],a)<f for h in sq if h):continue
   totals[0]+=1
   v=[ev(f,x) for x in F]
   if sum(chi[z] for z in v)!=6:continue
   totals[1]+=1
   if sum(chi[mul[x][z]] for x,z in zip(F,v))+chi[a]!=-4:continue
   totals[2]+=1
   if any(ev([c,mul[2][b],mul[3][a]],x)==0 for x,z in zip(F,v) if not z):continue
   # A nonrational multiple root of a cubic is impossible.
   totals[3]+=1
   yield f
 print('models: normalized, E32, Eprime22, smooth',totals,flush=True)

def main():
 rat=[]
 hist={}
 for f in shapes():
  pts=curve_points(f)
  assert len(pts)==28
  pairs=[(x,y) for x,y in pts if (x is None and y<neg[y]) or (x is not None and x<neg[x])]
  assert len(pairs)==14
  for qy in pairs:
   fu=build(f,qy)
   vals=list(evalfun(qy,fu,pts))
   assert vals.count(None)==2
   for c in tw:
    n=2+3*sum(mul[c][v] in cube for v in vals if v is not None)
    hist[n]=hist.get(n,0)+1
    if n==44:rat.append((f,qy,fu,c))
 print('F25 point-count histogram',sorted(hist.items()),flush=True)
 print('rational survivors',len(rat),flush=True)
 return rat
