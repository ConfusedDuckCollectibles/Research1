from itertools import product
import re
from pathlib import Path
from collections import Counter
T=(-9,-1)
zero=(0,0); one=(1,0)
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[0],-a[1])
def mul(a,b):return (a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1])
def con(a):return(a[0]+a[1],-a[1])
def N(a):return a[0]*a[0]+a[0]*a[1]-a[1]*a[1]
def ka(a,b):return add(a[0],b[0]),add(a[1],b[1])
def kc(a):return add(a[0],mul(T,a[1])),neg(a[1])
def km(a,b):
 v=mul(a[1],b[1]);return add(mul(a[0],b[0]),mul((-29,0),v)),add(add(mul(a[0],b[1]),mul(a[1],b[0])),mul(T,v))
def real(a):return (a,zero)
def kn(a):return km(a,kc(a))[0]
def div(a,b):
 n=N(b);v=mul(a,con(b))
 if v[0]%n or v[1]%n:return None
 return (v[0]//n,v[1]//n)
def residues(a):
 n=N(a);b=con(a);d={}
 for i,j in product(range(n),repeat=2):
  key=tuple(k%n for k in mul((i,j),b))
  t=(i,j)
  if key not in d:d[key]=t
 assert len(d)==n
 return list(d.values())

def inner(a,b,c,x,y):
 u=ka(km(real(a),x),km(b,y));v=ka(km(kc(b),x),km(real(c),y))
 z=ka(km(kc(x),u),km(kc(y),v));assert z[1]==zero
 return z[0],u,v
def signed2(a,u):return all(div(mul((2,0),e),a) is not None for e in u)
forms=[]
# h_1+h_2<=sqrt(5*N(h))<8; |w coefficient|<=1.
for a in product(range(-4,6),range(-1,2)):
 if not (1<=N(a)<=12 and 0<2*a[0]+a[1]<=7 and 5*a[1]**2<=N(a)):continue
 for b in product(residues(a),repeat=2):
  c=div(add(one,kn(b)),a)
  if c is not None and N(c)>=N(a):forms.append((a,b,c))
assert len(forms)==45
certs={}
for l in Path(__file__).with_name('certs.txt').read_text().splitlines():
 v=list(map(int,re.findall(r'-?\d+',l))); t=[tuple(v[i:i+2]) for i in range(0,len(v),2)]
 a,b,c=t[0],(t[1],t[2]),t[3]
 assert (a,b,c) not in certs
 certs[a,b,c]=(l.split()[0],(t[4],t[5]),(t[6],t[7]),t[8])
co=Counter()
for a,b,c in forms:
 if N(a)==1:
  co['decomposable']+=1;continue
 typ,x,y,n=certs.pop((a,b,c))
 z,u,v=inner(a,b,c,x,y)
 assert z==n and N(z)>0
 if typ=='MINEXCLUDE':assert N(z)<N(a)
 else:
  assert typ=='CERT'
  assert all(signed2(z,km(e,kc(t))) for e,t in product((x,y),(u,v)))
 co[typ]+=1
assert not certs
print('Hermitian certificates:',dict(co))
