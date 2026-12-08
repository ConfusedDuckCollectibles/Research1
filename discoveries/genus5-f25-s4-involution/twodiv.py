from field import *
from case151 import curve_points,ev
from collections import Counter
def over(F,A,M,I,N,roots):
 def plus(*v):
  s=0
  for x in v:s=A[s][x]
  return s
 def prod(*v):
  s=1
  for x in v:s=M[s][x]
  return s
 def sub(a,b):return A[a][N[b]]
 def div(a,b):return M[a][I[b]]
 def sq(x):return M[x][x]
 def cub(x):return M[x][sq(x)]
 def prep(f):
  d,c,b,a=f
  def phi(x):return plus(prod(d,cub(x)),prod(c,sq(x)),prod(b,x),a)
  def der(x):return plus(prod(3,d,sq(x)),prod(2,c,x),b)
  def line(P,Q):
   x,y=P; u,v=Q
   if x==u and y==N[v]:return None,('vert',x)
   h=div(sub(v,y),sub(u,x)) if x!=u else div(der(x),prod(2,y))
   j=sub(y,prod(h,x))
   r=sub(div(sub(sq(h),c),d),plus(x,u))
   s=N[plus(prod(h,r),j)]
   return (r,s),(h,j,r)
  def coeff(P,l):
   if P is None:return (-2,I[d]) if l[0]=='vert' else (-1,1)
   x,y=P
   def vert(r):
    if x!=r:return 0,sub(x,r)
    return (1,1) if y else (2,I[der(x)])
   if l[0]=='vert':return vert(l[1])
   h,j,r=l
   z=sub(y,plus(prod(h,x),j))
   if z:o=0
   elif not y:o,z=1,1
   else:
    yy=I[prod(2,y)]
    l1=prod(der(x),yy)
    l2=prod(sub(plus(prod(3,d,x),c),sq(l1)),yy)
    l3=prod(sub(d,prod(2,l1,l2)),yy)
    o,z=next((i,t) for i,t in enumerate((sub(l1,h),l2,l3),1) if t)
   v,t=vert(r)
   return o-v,div(z,t)
  def onW(qy,x,y):
   q,_=qy
   if x is None:return (0,y),2,1,(1,1) if q is None else (0,1)
   if not x:return None,1,I[y],(-1,1 if q is None else N[q])
   p=(I[sq(x)],div(y,cub(x)))
   if y: corr=N[div(2,cub(x))]
   else:corr=I[cub(x)]
   if q is None:ratio=0,I[x]
   elif x!=q:ratio=0,div(sub(x,q),x)
   elif y:ratio=1,I[x]
   else:ratio=2,I[prod(x,2,derW(f,x))]
   return p,1,corr,ratio
  def derW(f,x):
   d,c,b,a=f
   return prod(x,plus(c,prod(2,b,sq(x)),prod(3,a,sq(sq(x)))))
  def values(qy,lines,pts):
   out=[]
   for x,y in pts:
    p,e,k,(o,z)=onW(qy,x,y)
    for l in lines:
     j,t=coeff(p,l)
     o+=e*j
     for _ in range(abs(j)):t=prod(t,k if j>0 else I[k])
     z=prod(z,t)
    if o%3:out.append(None)
    else:out.append(I[z])
   assert out.count(None)==2
   return out
  def values2(branch,lines,chord,pts,nbranch,pairpoly=None):
   out=[]
   for x,y in pts:
    if pairpoly is None:
     p,e,k,(o,z)=onW(branch[0],x,y)
     pv,ee,kk,(j,t)=onW(branch[1],x,y)
     assert (p,e,k)==(pv,ee,kk)
     o+=j;z=prod(z,t)
    else:
     p,e,k,_=onW((None,0),x,y)
     t,u=pairpoly
     if x is None:o,z=0,1
     elif not x:o,z=-2,u
     else:o,z=0,div(plus(sq(x),prod(t,x),u),sq(x))
    terms=[(l,1) for l in lines]+([(chord,-1)] if chord else [])
    for l,u in terms:
     j,t=coeff(p,l)
     o+=u*e*j
     for _ in range(abs(j)):t=prod(t,k if j>0 else I[k])
     z=prod(z,t if u>0 else I[t])
    if o%3:out.append(None)
    else:out.append(I[z])
   assert out.count(None)==nbranch
   return out
  def div_value(q,cc,L,H,P):
   if P is None:
    # (1-q^2 u) has pole 2, and leading coefficient of u in -sign-free t=u/v is 1/d.
    o,z=-2,N[div(sq(q),d)]
   else:
    u,v=P
    z=sub(1,prod(sq(q),u))
    o=0
    if not z:
     o,z=(1,N[sq(q)]) if v else (2,N[div(sq(q),der(u))])
   for l,jj in [(l,1) for l in L]+[(H,-1)]:
    j,t=coeff(P,l);o+=jj*j;z=prod(z,t if jj>0 else I[t])
   return None if o%3 else div(cc,z)
  return phi,line,values,onW,values2,div_value
 return prep
