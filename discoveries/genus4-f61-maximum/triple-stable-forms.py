"""Six-dimensional stable triple-cover cubic space at all rational base fibers."""
from itertools import product
from pathlib import Path
import json
p=61
assert pow(2,30,p)==60
Z=(0,0); O=(1,0); w=(0,1)
def f(a):return (a%p,0)
def add(a,b):return tuple((x+y)%p for x,y in zip(a,b))
def neg(a):return tuple(-x%p for x in a)
def mul(a,b):
 x,y=a;u,v=b
 return ((x*u+2*y*v)%p,(x*v+y*u)%p)
def sc(a,k):return mul(a,f(k))
def frob(a):return (a[0],-a[1]%p)
def inv(a):
 x,y=a
 n=pow((x*x-2*y*y)%p,-1,p)
 return ((x*n)%p,(-y*n)%p)
def div(a,b):return mul(a,inv(b))
def sub(a,b):return add(a,neg(b))
def square(a):return mul(a,a)
def power(a,n):
 r=O
 for i in range(n):r=mul(r,a)
 return r
Q=list(product(range(p),repeat=2))
SQ={}
for y in Q:SQ.setdefault(square(y),[]).append(y)
def basis(P):
 x,y=P
 return [square(x),power(x,3),mul(x,y)], [O,x,y]
def make(a,b):
 r=next(r for r in range(p) if (r**3+a*r+b)%p==0)
 A=3*r%p;B=(3*r*r+a)%p
 U=-2*A%p;V=(A*A-4*B)%p
 # Domain of the dual of the first 2-isogeny (degree 2, rational kernel).
 assert (V*(U*U-4*V))%p
 groups={None:[None,(Z,Z)]}
 for x in Q:
  if x==Z:continue
  for y in SQ.get(mul(x,add(square(x),add(sc(x,U),f(V)))),[]):
   ip=div(f(V),x)
   tau=(ip,neg(mul(y,div(f(V),square(x)))))
   Qx=add(sc(add(add(x,f(U)),ip),pow(4,-1,p)),f(r))
   Qy=sc(mul(y,sub(O,div(f(V),square(x)))),pow(8,-1,p))
   if Qx[1] or Qy[1]:continue
   X,Y=Qx[0],Qy[0]
   assert (Y*Y-X**3-a*X-b)%p==0
   groups.setdefault((X,Y),[]).append((x,y))
 assert len(groups)==74 and all(len(v)==2 for v in groups.values())
 out=[]
 aux=[]
 for pt,orb in groups.items():
  if pt is None:
   # At the origin x~t^-2, y~t^-3; at T x~V*t²,y~-V*t.
   coeffs=[[0,1,0,0,0,0],[0,0,0,0,0,1],[0,0,0,-1,0,0],[0,0,V*V,0,0,0]]
   split=True
  else:
   P,R=orb
   x,y=P
   assert R==(div(f(V),x),neg(mul(y,div(f(V),square(x)))))
   a1,b1=basis(P); a2,b2=basis(R)
   rows=[a1+[Z]*3,[Z]*3+b1,[Z]*3+list(map(neg,b2)),list(map(neg,a2))+[Z]*3]
   split=all(i[1]==0 for i in P)
   if split:
    assert all(v[1]==0 for row in rows for v in row)
    coeffs=[[v[0] for v in row] for row in rows]
   else:
    assert tuple(map(frob,P))==R
    # Rational line coordinates after descent: (u,v)=(s+w*t,s-w*t).
    # Columns below expand u^3,u^2*v,u*v^2,v^3 by t-degree.
    T=[[O,sc(w,3),f(6),sc(w,2)],[O,w,f(-2),sc(w,-2)],
       [O,neg(w),f(-2),sc(w,2)],[O,sc(w,-3),f(6),sc(w,-2)]]
    coeffs=[]
    for j in range(4):
     row=[]
     for k in range(6):
      v=Z
      for i in range(4):v=add(v,mul(T[i][j],rows[i][k]))
      assert v[0]==0
      row.append(v[1])
     coeffs.append(row)
  aux.append((pt,split,coeffs))
  out.append(coeffs)
 assert sum(v for pt,v,m in aux)==37
 return out,aux,(r,U,V)
for a,b in [(2,0),(3,24),(6,8)]:
 M,info,c=make(a,b)
 for A in M:
  assert len(A)==4 and all(len(r)==6 for r in A)
 Path(f'triple-stable-{a}-{b}.json').write_text(json.dumps(info)+'\n')
 Path(f'triple-stable-{a}-{b}.txt').write_text(''.join(' '.join(str(v%p) for v in R)+'\n' for A in M for R in A))
 print(a,b,c,len(M),flush=True)
