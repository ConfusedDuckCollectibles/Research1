from itertools import product
p=101
def plus(P,Q,a):
 if P is None:return Q
 if Q is None:return P
 x,y=P;u,v=Q
 if x==u and (y+v)%p==0:return None
 s=((3*x*x+a)*pow(2*y,-1,p) if P==Q else (v-y)*pow(u-x,-1,p))%p
 X=(s*s-x-u)%p
 return X,(s*(x-X)-y)%p
for l in open("curves.txt"):
 t,a,b,n,z=map(int,l.split())
 if n%3:continue
 E=[None]+[(x,y) for x,y in product(range(p),repeat=2) if (y*y-x**3-a*x-b)%p==0]
 mul3={plus(plus(P,P,a),P,a) for P in E}
 assert len(E)==n and 3*len(mul3)==n
 P=next(P for P in E if P not in mul3 and P[1])
 print(t,a,b,n,*P)
