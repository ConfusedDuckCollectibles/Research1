from itertools import product
p=101
one=(1,0,0);zero=(0,0,0)
def s(a,b):return tuple((x+y)%p for x,y in zip(a,b))
def n(a):return tuple(-x%p for x in a)
def d(a,b):return s(a,n(b))
def m(a,b):
 z=[0]*5
 for i in range(3):
  for j in range(3):z[i+j]+=a[i]*b[j]
 for j in (4,3):
  z[j-2]-=z[j];z[j-3]-=z[j]
 return tuple(x%p for x in z[:3])
def pw(a,k):
 r=one
 while k:
  if k&1:r=m(r,a)
  a=m(a,a);k>>=1
 return r
def inv(a):
 assert a!=zero
 return pw(a,p**3-2)
def sc(i):return (i%p,0,0)
def cub(f,z):
 a,b,c=map(sc,f)
 return s(m(s(m(s(z,a),z),b),z),c)
def normed(M):
 u=next(x for x in M if x!=zero)
 return tuple(m(x,inv(u)) for x in M)
def mm(A,B):
 a,b,c,d=A; e,f,g,h=B
 return s(m(a,e),m(b,g)),s(m(a,f),m(b,h)),s(m(c,e),m(d,g)),s(m(c,f),m(d,h))
def std(a,b,c):
 # Sends a,b,c to 0,1,infinity.
 u=d(b,c);v=d(b,a)
 return u,n(m(u,a)),v,n(m(v,c))
def adj(M):
 a,b,c,d=M
 return d,n(b),n(c),a
def hom(M,u):
 a,b,c,d=M
 v=s(m(c,u),d)
 return (m(s(m(a,u),b),inv(v)) if v!=zero else None)
def orb(r):return r,pw(r,p),pw(r,p*p)
def score(f,g,sign,M):
 a,b,c,e=M
 # Y^2 = sgn*f*g; y' = r*y/(cx+e)^3. Compute r^2 from coefficient identity.
 a,b,c,e=[v[0] for v in M]
 out=[]
 for x in range(p):
  z=(c*x+e)%p
  y2=(sign*cub(f,sc(x))[0]*cub(g,sc(x))[0])%p
  if z:
   X=(a*x+b)*pow(z,-1,p)%p
   Y2=(sign*cub(f,sc(X))[0]*cub(g,sc(X))[0])%p
   out.append(Y2*pow(z,6,p)*pow(y2,-1,p)%p)
 assert len(set(out))==1
 ratio=out[0];lift=[s for s in range(p) if s*s%p==ratio]
 fix=[]
 for r in lift:
  k=0
  for x in range(p):
   z=(c*x+e)%p
   if z and (a*x+b-x*z)%p==0 and (r-z**3)%p==0:
    y2=(sign*cub(f,sc(x))[0]*cub(g,sc(x))[0])%p
    k+=1+(-1 if pow(y2,50,p)==100 else pow(y2,50,p))
  if c==0 and (r-a**3)%p==0:k+=2 if pow(sign%p,50,p)==1 else 0
  fix.append(k)
 return lift,fix
f=(0,1,1);u=(0,1,0);F=orb(u)
cands=[tuple(map(int,r.split()[1:])) for r in open('genus2.out') if r.startswith('candidate')]
# Find all roots of the nine cubics in one pass via minimal polynomials.
def coeff(z):
 a,b,c=orb(z)
 return n(s(s(a,b),c))[0],s(s(m(a,b),m(a,c)),m(b,c))[0],n(m(m(a,b),c))[0]
roots={tuple(row[:3]):orb(tuple(row[3:])) for row in (list(map(int,z.split())) for z in open("roots.out"))}
for a,b,c,t in cands:
 g=(a,b,c);G=roots[g]
 B=F+G
 assert all(cub(f,z)==zero or cub(g,z)==zero for z in B)
 V=[]
 for z in B:
  M=normed(mm(adj(std(*orb(z))),std(*F)))
  assert all(x[1:]==(0,0) for x in M)
  if any(hom(M,x) not in B for x in B):continue
  k=1;P=M;identity=(one,zero,zero,one)
  while P!=identity:P=normed(mm(P,M));k+=1
  V.append((k,tuple(x[0] for x in M),score(f,g,1 if t>0 else 2,M)))
 print(g,V)
