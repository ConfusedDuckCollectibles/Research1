import itertools as it
from collections import Counter
import sys
p=29
F=list(range(p*p))
mul=[[((a%p*(b%p)+2*(a//p)*(b//p))%p)+p*((a%p*(b//p)+a//p*(b%p))%p) for b in F] for a in F]
ad=lambda a,b:(a%p+b%p)%p+p*((a//p+b//p)%p)
neg=lambda a:(-a%p if not a//p else (-(a%p))%p+p*(-(a//p)%p))
conj=lambda a:a%p+p*(-(a//p)%p)
def pw(a,k):
 z=1
 while k:
  if k&1:z=mul[z][a]
  a=mul[a][a];k>>=1
 return z
ivs=[0]+[pw(a,839) for a in F[1:]]
roots={}
for a in F:roots.setdefault(mul[a][a],[]).append(a)
def val(f,x):
 s=0
 for a in f[::-1]:s=ad(mul[s][x],a)
 return s
def pm(a,b,K):
 z=[0]*K
 for i,s in enumerate(a[:K]):
  if s:
   for j,t in enumerate(b[:K-i]):
    if t:z[i+j]=ad(z[i+j],mul[s][t])
 return z
def fun(f,x,K):
 z=[0]*K
 for a in f[::-1]:
  z=pm(z,x,K);z[0]=ad(z[0],a)
 return z
def extract(f,x0,y0,K):
 # At nonbranch x=x0+t; at branch y=t; use derivative of f to lift x.
 x=[x0,1]+[0]*(K-2);y=[y0]+[0]*(K-1)
 if y0:
  s=fun(f,x,K);dinv=ivs[ad(y0,y0)]
  for i in range(1,K):
   t=0
   for j in range(1,i):t=ad(t,mul[y[j]][y[i-j]])
   y[i]=mul[ad(s[i],neg(t))][dinv]
 else:
  x[1]=0;y[1]=1
  dinv=ivs[val([i*f[i]%p for i in range(1,len(f))],x0)]
  for i in range(2,K):x[i]=mul[ad(int(i==2),neg(fun(f,x,i+1)[i]))][dinv]
 return x,y
def extract_other(f,x0,y0,K):
 if not y0:return extract(f,x0,y0,K)
 # Binomial square root, independent of the coefficient-by-coefficient
 # recurrence in extract; all denominators are units since K < p.
 xx=[x0,1]+[0]*(K-2)
 a=fun(f,xx,K); a[0]=0
 a=[mul[ivs[mul[y0][y0]]][e] for e in a]
 u=[1]+[0]*(K-1); y=[y0]+[0]*(K-1)
 c=1
 for k in range(1,K):
  c=c*(ivs[2]-k+1)*ivs[k]%p
  u=pm(u,a,K)
  y=[ad(v,mul[mul[y0][c]][w]) for v,w in zip(y,u)]
 return xx,y
def basis_finite(f,x,y,Z,K,alternate):
 xx,yy=(extract_other if alternate else extract)(f,x,y,K);u=[1]+[0]*(K-1);A=[];B=[]
 for j in range(Z+1):
  A.append(u)
  if j<=Z-3:B.append(pm(u,yy,K))
  u=pm(u,xx,K)
 return list(map(list,zip(*(A+B))))
def basis_inf(f,y,Z,K):
 # t=1/x, multiply the basis by t^Z; y scaled by t^3.
 q=f[::-1]+[0]*K
 s=[y]+[0]*(K-1);di=ivs[2*y%p]
 for i in range(1,K):
  d=sum(s[j]*s[i-j] for j in range(1,i))%p
  s[i]=(q[i]-d)*di%p
 return [[int(i==Z-j) for j in range(Z+1)]+[(s[i-(Z-j-3)] if i>=Z-j-3 else 0) for j in range(Z-2)] for i in range(K)]
def null(A,n):
 A=[row.copy() for row in A if any(row)];j=0;piv=[]
 for i in range(n):
  r=next((r for r in range(j,len(A)) if A[r][i]),None)
  if r is None:continue
  A[j],A[r]=A[r],A[j]
  A[j]=[a*ivs[A[j][i]]%p for a in A[j]]
  for k,row in enumerate(A):
   if k!=j and row[i]:A[k]=[(a-row[i]*b)%p for a,b in zip(row,A[j])]
  piv.append(i);j+=1
 N=[]
 for i in range(n):
  if i in piv:continue
  v=[0]*n;v[i]=1
  for j,k in enumerate(piv):v[k]=-A[j][i]%p
  N.append(v)
 return N
def score(v,bb):
 s=0
 for rows in bb:
  for k,r in enumerate(rows):
   w=sum(a*b for a,b in zip(v,r))%p
   if w:
    s+=(0 if k%2 else (1 if len(roots[w])==2 and all(t<p for t in roots[w]) else -1))
    break
  else:raise ValueError(v)
 return s
def run(f,alternate=False):
 inf1=(-1,1);inf2=(-1,28)
 fibres={x:[(x,y) for y in roots.get(val(f,x),[])] for x in F}
 rat=[inf1,inf2]+[P for x in range(p) for P in fibres[x] if P[1]<p]
 nr=len(rat)
 ds=[Counter((P,Q)) for i,P in enumerate(rat) for Q in rat[i:]]
 for ll in fibres.values():
  for x,y in ll:
   P=x,y; Q=conj(x),conj(y)
   if P<Q:ds.append(Counter((P,Q)))
 K=12; bases={};hist=Counter(); dims=Counter(); cand=[]
 for D in ds:
  xord=Counter()
  for (x,y),m in D.items():
   if x>=0:xord[x]+=2*m
  deg=sum(xord.values())
  Z=deg+2*max(D[inf1],D[inf2])
  n=Z+1+max(0,Z-2)
  key=Z
  if key not in bases:
   b={P:basis_finite(f,*P,Z,K,alternate) for ll in fibres.values() for P in ll}
   b[inf1]=basis_inf(f,1,Z,K);b[inf2]=basis_inf(f,28,Z,K)
   bases[key]=(b,[b[P] for P in rat])
  b,br=bases[key]
  rows=[]
  for x,o in xord.items():
   for P in fibres[x]:
    l=o*(2 if P[1]==0 else 1)-2*D[P]
    for r in b[P][:l]:
     rows.append([a%p for a in r]);rows.append([a//p for a in r])
  for P in [inf1,inf2]:
   rows.extend(b[P][:(Z-deg-2*D[P]+2*int(P==(inf2 if alternate else inf1)))])
  B=null(rows[::-1] if alternate else rows,n)
  dims[len(B)]+=1
  assert len(B) in (1,2),(D,Z,B)
  seq=[B[0]] if len(B)==1 else [[(a+t*b)%p for a,b in zip(*B)] for t in range(p)]+[B[1]]
  for v in seq:
   s=abs(score(v,br));points=nr+s
   hist[points]+=1
   if points>=68 and points!=2*nr:cand.append((D,v,Z,points))
 print('base',f,'points',nr,'divisors',len(ds),'dimensions',dict(dims),'covers',dict(sorted(hist.items())),'HITS',len(cand),flush=True)
 assert not cand,cand[:10]
if __name__=='__main__':
 fs=[[0,1,5,28,18,0,1],[1,0,13,0,13,0,1],[1,1,11,8,4,0,1],[0,1,23,15,17,0,1]]
 for f in fs:run(f,alternate=len(sys.argv)>1)
