from fractions import Fraction
from itertools import product
import json
from collections import Counter
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
F=[(0,0),(1,0),(0,1),(1,1)]
r=lambda x:tuple(x)
def mul(a,b):
 z=[0]*4
 def put(k,i,c):
  if not c:return
  if i>=2:
   put(k,i-1,c);put(k,i-2,c)
  elif k>=2:
   put(k-1,i+1,c);put(k-1,i,-8*c);put(k-2,i,-19*c)
  else:z[2*k+i]+=c
 for (i,j),a0 in zip(F,a):
  for (k,l),b0 in zip(F,b):put(j+l,i+k,a0*b0)
 return tuple(z)
def bar(a):
 # phi fixed, pi sent to phi-8-pi
 aa,ab,ba,bb=a
 return (aa-8*ba+bb,ab+ba-7*bb,-ba,-bb)
def plus(*v):return tuple(sum(vv) for vv in zip(*v))
def pos(a):
 u,v,*_=a; return 2*u+v>0 and u*u+u*v-v*v>0
def fnorm(a):
 u,v,*_=a; return u*u+u*v-v*v
def f(a):return tuple(a)+(0,0)
def k(a):return tuple(a[0])+tuple(a[1])
def getH(a,b,c,x,y):
 q=mul(mul(bar(x),b),y)
 return plus(mul(a,mul(x,bar(x))),mul(c,mul(y,bar(y))),q,bar(q))
def rem(v,B):
 v=list(v)
 for j in (1,0):
  q=v[j]//B[j][j]
  for i in range(j+1):v[i]-=q*B[i][j]
 return tuple(v)
def reduced(b,B):return rem(b[:2],B)+rem(b[2:],B)
one=(1,0,0,0)
def pos_as():
 for u,v in product(range(-8,9),range(-2,3)):
  a=(u,v,0,0)
  if pos(a) and 2*u+v<=6 and fnorm(a)>1:yield a
A=list(pos_as());assert len(A)==6
seen=set(); stats=Counter()
Bs={a:tuple(map(tuple,hermite_normal_form(Matrix([[a[0],a[1]],[a[1],a[0]+a[1]]])).tolist())) for a in A}
for n,fl in enumerate(['cm-split.json','cm-witness.json']):
 for j in json.load(open(fl)):
  a,b,c=f(j['a']),k(j['b']),f(j['c'])
  x,y=k(j['q']['x']),k(j['q']['y'])
  assert plus(mul(a,c),tuple(-z for z in mul(b,bar(b))))==one
  val=getH(a,b,c,x,y)
  assert val==f(j['q']['value'])
  if n:assert pos(val) and fnorm(val)==4 and not any(z%2 for z in val)
  else:assert val==one
  key=(a,reduced(b,Bs[a]))
  assert key not in seen
  seen.add(key);stats[n]+=1
allkeys=set()
for a,B in Bs.items():
 V=list(product(range(B[0][0]),range(B[1][1])))
 assert len(V)==fnorm(a)
 for u,v in product(V,repeat=2):
  b=u+v
  m=plus(one,mul(b,bar(b)));assert not any(m[2:])
  if rem(m[:2],B)==(0,0):allkeys.add((a,b))
assert seen==allkeys
pi=(0,0,1,0);w=(-8,1,0,0);assert plus(mul(pi,bar(pi)))==(19,0,0,0)
e=(-9,5,-2,1);assert mul(e,bar(e))==(3,-1,0,0) and fnorm(mul(e,bar(e)))==5
assert fnorm(plus(mul(w,w),(-76,0,0,0)))==61
print(len(allkeys),stats)
