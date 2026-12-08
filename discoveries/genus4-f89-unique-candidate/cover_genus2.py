"""Exact double covers of the eleven genus-two bases found in search2.py."""
from itertools import combinations_with_replacement
from concurrent.futures import ProcessPoolExecutor
import sys,math
P=89
CHI=[0]+[1 if pow(i,44,P)==1 else -1 for i in range(1,P)]
DN=3
MODELS=[
 [18,0,13,0,6,0,1],[20,0,81,0,55,0,27],[56,0,52,0,8,0,1],
 [34,0,3,0,0,0,1],[70,0,1,0,81,0,27],[55,0,0,0,76,0,1],
 [50,0,79,0,53,0,1],[47,0,51,0,77,0,1],
 [19,0,39,0,16,0,1],[18,0,18,0,48,0,27],[76,0,56,0,24,0,27]]
def add(x,y):return ((x[0]+y[0])%P,(x[1]+y[1])%P)
def neg(x):return (-x[0]%P,-x[1]%P)
def sub(x,y):return add(x,neg(y))
def mul(x,y):return ((x[0]*y[0]+DN*x[1]*y[1])%P,(x[0]*y[1]+x[1]*y[0])%P)
def times(a,x):return (a*x[0]%P,a*x[1]%P)
def inv(x):
 a=pow((x[0]*x[0]-DN*x[1]*x[1])%P,-1,P)
 return (a*x[0]%P,-a*x[1]%P)
ZERO=(0,0)
ONE=(1,0)
def translate(F,x0):
 return [sum(F[i]*math.comb(i,k)*pow(x0,i-k,P) for i in range(k,7))%P for k in range(7)]
def shift2(F,x,m):
 a=[ZERO]*m
 for c in reversed(F):
  a=[add(mul(x,a[i]),a[i-1] if i else (c,0)) for i in range(m)]
 return a
def sqrtseries(a,y,n):
 b=[y]
 inv2y=inv(times(2,y))
 for k in range(1,n):
  v=a[k] if k<len(a) else ZERO
  for j in range(1,k):v=sub(v,mul(b[j],b[k-j]))
  b.append(mul(v,inv2y))
 return b
def convolution(x,y,m):
 out=[ZERO]*m
 for i,u in enumerate(x):
  for j,v in enumerate(y[:m-i]):out[i+j]=add(out[i+j],mul(u,v))
 return out
def rref_kernel(A):
 a=[list(row) for row in A if any(row)]
 i=0;piv=[]
 for j in range(5):
  k=next((k for k in range(i,len(a)) if a[k][j]),None)
  if k is None:continue
  a[i],a[k]=a[k],a[i];r=pow(a[i][j],-1,P)
  a[i]=[x*r%P for x in a[i]]
  for k in range(len(a)):
   if i==k or not a[k][j]:continue
   b=a[k][j];a[k]=[(x-b*y)%P for x,y in zip(a[k],a[i])]
  piv.append(j);i+=1
 free=[j for j in range(5) if j not in piv]
 assert len(free) in (1,2), (A,a)
 return [tuple((1 if j==s else 0) if j in free else -a[piv.index(j)][s]%P for j in range(5)) for s in free]
def run(ix):
 F=MODELS[ix]
 x0=next(x for x in (reversed(range(P)) if "--reverse" in sys.argv else range(P)) if CHI[translate(F,x)[0]]==1)
 f=translate(F,x0)[::-1] # x -> x0+1/u
 y0=next(i for i in range(1,P) if i*i%P==f[-1])
 h=sqrtseries([(a,0) for a in f[::-1]],(y0,0),14)
 polys=[[0]*i+[h[3+i-j][0] for j in range(i+1)] for i in []]
 polys=[[h[3+i-j][0] for j in range(4+i)] for i in range(4)]
 def jets(pt,m):
  x,y=pt
  if x is None:
   plus=y==y0
   g=[[(int(j==(6 if plus else 0)),0) for j in range(m)]]
   for i in range(4):
    if plus:
     g.append([times(2,h[j-(3-i)]) if 3-i<=j<=6 else h[j-(3-i)] if 6<j else ZERO for j in range(m)])
    else:
     g.append([ZERO]+[neg(h[3+i+j]) for j in range(1,m)])
   return g
  if y==ZERO:
   xpol=[x,ZERO]+([inv(shift2(f,x,2)[1])] if m>2 else [])+([ZERO] if m>3 else [])
   assert m<=4 or m==8
   if m>4:
    # For order checks of a branch divisor, at most 2*mult(D)+2=6 jet entries needed.
    aa=shift2(f,x,4);c2=inv(aa[1]);c4=neg(mul(aa[2],mul(c2,mul(c2,c2))))
    c6=neg(mul(c2,add(times(2,mul(aa[2],mul(c2,c4))),mul(aa[3],mul(c2,mul(c2,c2))))))
    xpol=[x,ZERO,c2,ZERO,c4,ZERO,c6,ZERO]
   ypol=[ZERO,ONE]+[ZERO]*(m-2) if m>=2 else [ZERO]
  else:
   xpol=([x,ONE]+[ZERO]*m)[:m]
   ypol=sqrtseries(shift2(f,x,m),y,m)
  def hpoly(A):
   v=[ZERO]*m
   for c in reversed(A):
    v=convolution(v,xpol,m);v[0]=add(v[0],(c,0))
   return v
  g=[[ONE]+[ZERO]*(m-1)]
  for i,A in enumerate(polys):
   v=convolution(hpoly([0]*i+[1]),ypol,m)
   g.append([add(a,b) for a,b in zip(v,hpoly(A))])
  return g
 sq={}
 for a in range(P):
  for b in range(P):
   z=(a,b);sq.setdefault(mul(z,z),[]).append(z)
 R=[];Q=[]
 for a in range(P):
  for b in range(P):
   x=(a,b);v=shift2(f,x,1)[0]
   for y in sq.get(v,[]):
    if b==y[1]==0:R.append((x,y))
    else:
     fr=(a,-b%P,y[0],-y[1]%P)
     if (a,b,*y)<fr:Q.append((x,y))
 R.extend([(None,y0),(None,-y0%P)])
 assert len(R)==126
 # N(Fq^2)=q^2+1−2(18^2−2q)=7630; all non-rational points here have degree 2.
 assert len(R)+2*len(Q)==7630, (ix,len(R),len(Q))
 RJ=[jets(r,8) for r in R];QJ=[jets(r,2) for r in Q]
 E=[tuple(g[0][0] for g in J) for J in RJ]
 maxv=0;hits=[];tried=0
 def masks(J,m):
  return [tuple(g[t][k] for g in J) for t in range(m) for k in range(2)]
 def candidates(K,D):
  nonlocal maxv,tried
  bb=rref_kernel(K)
  for a in bb[:1]+([tuple((u+s*v)%P for u,v in zip(bb[1],bb[0])) for s in range(P)] if len(bb)==2 else []):
   tried+=1
   arr=[sum(u*v for u,v in zip(a,vals))%P for vals in E]
   base=sum(CHI[v] for v in arr);zeros=arr.count(0)
   if abs(base)+zeros<36:continue
   gain=base; branchr=0; remainr=0
   for i,val in enumerate(arr):
    if val:continue
    J=RJ[i]
    for d in range(1,8):
     t=sum(u*g[d][0] for u,g in zip(a,J))%P
     if t:break
    else: raise AssertionError((ix,D,a,i))
    m=D.count(i)
    assert d>=2*m
    remainr+=d-2*m
    branchr+=d%2
    if d%2==0:gain+=CHI[t]
   if not (branchr==2 or (branchr==0 and remainr==0)):continue
   maxv=max(maxv,126+abs(gain))
   if abs(gain)==36:hits.append((D,a,gain))
 for i,j in combinations_with_replacement(range(len(R)),2):
  K=masks(RJ[i],4) if i==j else masks(RJ[i],2)+masks(RJ[j],2)
  candidates(K,[i,j])
 for i,J in enumerate(QJ):
  candidates(masks(J,2),[])
 return ix,len(Q),tried,maxv,hits
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=5) as pool:
  for result in pool.map(run,range(len(MODELS))):print(result,flush=True)
