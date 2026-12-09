import itertools as it
def add(a,b):return (a%5+b%5)%5+5*((a//5+b//5)%5)
def mul(a,b):return (a%5*(b%5)+2*(a//5)*(b//5))%5+5*((a%5*(b//5)+a//5*(b%5))%5)
A=[[add(a,b) for b in range(25)] for a in range(25)]
M=[[mul(a,b) for b in range(25)] for a in range(25)]
S={M[x][x] for x in range(1,25)}
T={1,4}
P=[[1,x] for x in range(25)]
for x in range(25):
 for k in range(5): P[x].append(M[x][P[x][-1]])
def ev(f,x):
 a=0
 for c in f[::-1]:a=A[M[a][x]][c]
 return a
def count(f,q):
 s=T if q==5 else S
 return sum(1 if a==0 else 2 if a in s else 0 for a in (ev(f,x) for x in range(q))) + (1 if len(f)==6 else 2 if f[-1] in s else 0)
def sqfree(f):
 a=list(f)
 b=[i*f[i]%5 for i in range(1,len(f))]
 while b:
  z=pow(b[-1],-1,5)
  while len(a)>=len(b):
   c=a[-1]*z%5;l=len(a)-len(b)
   for i,t in enumerate(b):a[i+l]=(a[i+l]-c*t)%5
   while a and not a[-1]:a.pop()
  a,b=b,a
 return len(a)==1
L=[]
for deg in [5,6]:
 for f0 in it.product(range(5),repeat=deg):
  for l in [1,2]:
   f=(*f0,l)
   if count(f,5)==8 and count(f,25)==44 and sqfree(f):L.append(f)
print(len(L), [(d,r,sum(len(f)==d+1 and (len(f)==6)+sum(ev(f,x)==0 for x in range(25))==r for f in L)) for d in (5,6) for r in range(7)])
# orbits over F5 PGL2, homogeneous sextics including leading zero
from math import comb
def transf(f,a,b,c,d):
 g=[0]*7
 for n,h in enumerate(f):
  for i in range(n+1):
   for j in range(7-n):g[i+j]+=h*comb(n,i)*a**i*b**(n-i)*comb(6-n,j)*c**j*d**(6-n-j)
 g=[x%5 for x in g]
 while g[-1]==0:g.pop()
 l=1 if g[-1] in T else 2
 return tuple(x*l*pow(g[-1],-1,5)%5 for x in g)
R=set(L)
while R:
 f=min(R)
 orb={transf(f,a,b,c,d) for a,b,c,d in it.product(range(5),repeat=4) if (a*d-b*c)%5}
 print(f,len(orb),'F25 roots', [x for x in range(25) if ev(f,x)==0],'infR', len(f)==6, 'rem',len(orb-R))
 R-=orb

