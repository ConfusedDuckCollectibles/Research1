"""Check the hyperelliptic cases independently on the rational base group."""
import re
from collections import Counter
def add(x,y):
 return (x%5+y%5)%5+5*((x//5+y//5)%5)
def mul(x,y):
 return (x%5*(y%5)+2*(x//5)*(y//5))%5+5*((x%5*(y//5)+(x//5)*(y%5))%5)
def sub(x,y):return add(x,mul(y,4))
def div(x,y):return mul(x,next(i for i in range(1,25) if mul(i,y)==1))
def power(x,k):
 z=1
 for _ in range(k):z=mul(z,x)
 return z
O=(-1,-1)
def line(P,Q,a):
 if P==O:return Q,None
 if Q==O:return P,None
 x,y=P;u,v=Q
 if x==u and add(y,v)==0:return O,(x,)
 m=div(add(mul(3,mul(x,x)),a),mul(2,y)) if P==Q else div(sub(v,y),sub(u,x))
 w=sub(sub(mul(m,m),x),u)
 return (w,sub(mul(m,sub(x,w)),y)),(m,sub(y,mul(m,x)))
def plus(P,Q,a):return line(P,Q,a)[0]
def pieces(P,Q,a,k):
 S,L=line(P,Q,a)
 if L is None:return []
 return [(L,k)]+([] if S==O else [((S[0],),-k)])
def leading(P,L,a):
 x,y=P
 if P==O:return (1 if len(L)==1 else 4)
 if len(L)==1:
  z=sub(x,L[0])
  return z or (1 if y else div(1,add(mul(3,mul(x,x)),a)))
 m,b=L
 z=sub(sub(y,mul(m,x)),b)
 if z:return z
 if not y:return 1
 iy=div(1,mul(2,y));y1=mul(add(mul(3,mul(x,x)),a),iy)
 return sub(y1,m) or mul(sub(mul(3,x),mul(y1,y1)),iy) or iy
g=next(i for i in range(2,25) if power(i,12)!=1 and power(i,8)!=1)
h=Counter()
num_hyper_checked=0
for l in open('survivors-f25sqrt2.txt'):
 a,b,t=map(int,l.split()[1:4])
 p,q,r,s=[tuple(map(int,x)) for x in re.findall(r'(-?\d+),(-?\d+)',l)]
 S=plus(p,q,a);T=plus(r,s,a)
 if S!=T:
  h['nonhyperelliptic']+=1
  continue
 # Here 3R=3S, hence R=S. The two Miller corrections cancel.
 assert S==T
 P=[O]+[(x,y) for x in range(25) for y in range(25) if mul(y,y)==add(add(power(x,3),mul(a,x)),b)]
 fixed=[u for u in P if plus(u,u,a)==S]
 f=pieces(p,q,a,1)+pieces(r,s,a,2)
 good=0
 for u in fixed:
  z=power(g,t)
  for L,k in f:z=mul(z,power(leading(u,L,a),k%24))
  good+=(power(z,8)==1)
 h[(len(fixed),good)]+=1
 if len(fixed)==good==4:
  print('test hyperelliptic:',l.strip())
  U=fixed[0]
  V1=plus(p,(U[0],mul(U[1],4)) if U!=O else O,a)[0]
  V2=plus(r,(U[0],mul(U[1],4)) if U!=O else O,a)[0]
  assert V1>=0 and V2>=0 and V1!=V2
  # All three constant twists are tested; only trace-40 fully split
  # candidates could come from the scan.
  def fval(x,L):
   d=sub(power(x,3),L);nn=sub(mul(V2,power(x,3)),mul(L,V1))
   return mul(d,add(add(power(nn,3),mul(a,mul(nn,power(d,2)))),mul(b,power(d,3))))
  lead=add(add(power(V2,3),mul(a,V2)),b)
  for j in range(3):
   roots=[u for u in range(25) if fval(u,power(g,j))==0]
   if len(roots)!=12:continue
   u0=roots[0]
   shift=[sub(u0,v) for v in roots[1:]]
   def value(z):
    ans=lead
    for c in shift:ans=mul(ans,add(mul(c,z),1))
    return ans
   rr=[z for z in range(25) if value(z)==0];assert len(rr)==11
   points=[z for z in range(25) if value(z)==0 or power(value(z),12)==1]
   if 1+2*len(points)-len(rr)!=40: continue
   # At a finite Weierstrass point the selected vanishing linear
   # factor has square class of 1/f'(z); elsewhere direct evaluation.
   parity=[]
   for z in points:
    row=0
    for i,w in enumerate(rr):
     if z!=w:q=sub(z,w)
     else:
      q=lead
      for c in shift:
       if add(mul(c,z),1)==0:q=mul(q,c)
       else:q=mul(q,add(mul(c,z),1))
     assert q
     if power(q,12)!=1:row|=1<<i
    parity.append(row)
   split=[m for m in range(1,1<<11) if m.bit_count()%2==0 and all((m&v).bit_count()%2==0 for v in parity)]
   assert len(split)<3
   num_hyper_checked+=1
   print('hyperelliptic model',a,b,'T',U,'x roots of base branch images',V1,V2,'twist',j,'new infinity root',u0,'roots',rr,'split masks:',split)
assert num_hyper_checked==1
assert h==Counter({"nonhyperelliptic":40,(0,0):6,(4,4):1})
print(dict(h))
