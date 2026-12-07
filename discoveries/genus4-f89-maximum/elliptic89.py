"""Exact trace -18 Weierstrass classes and branch-line translations."""
from collections import Counter
from itertools import product
p=89
S=Counter(y*y%p for y in range(p))
A=set()
for a,b in product(range(p),repeat=2):
 if (4*a**3+27*b*b)%p and sum(S[(x**3+a*x+b)%p] for x in range(p))==107:
  A.add(min((a*t**4%p,b*t**6%p) for t in range(1,p)))
def plus(P,Q,a):
 if P is None:return Q
 if Q is None:return P
 x,y=P;X,Y=Q
 if x==X and (y+Y)%p==0:return None
 if P==Q:m=(3*x*x+a)*pow(2*y,-1,p)%p
 else:m=(Y-y)*pow(X-x,-1,p)%p
 u=(m*m-x-X)%p
 return (u,(m*(x-u)-y)%p)
for a,b in sorted(A):
 G=[None]+[(x,y) for x,y in product(range(p),repeat=2) if (y*y-x*x*x-a*x-b)%p==0]
 H={plus(P,plus(P,P,a),a) for P in G}
 assert len(H)==36
 Q=next(P for P in G if P not in H and P[1]!=0)
 assert {plus(P,Q,a) for P in H}|{plus(P,(Q[0],-Q[1]%p),a) for P in H}|H==set(G)
 print((a,b),'rational 2-torsion', [P for P in G if P is not None and P[1]==0],'translation',Q,'j',1728*4*a**3*pow(4*a**3+27*b*b,-1,p)%p)
