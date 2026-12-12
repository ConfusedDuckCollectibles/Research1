exec(open('init.py').read().split('# choose Morita')[0])
from collections import defaultdict
def trq(a):return 2*a[0]-a[1]
T=Matrix([[trq(m(v,w)) for v in o]for w in o]);Ti=T.inv()
def norm(u):
 a,b,c,d=u
 return a*a-a*b+b*b+5*(c*c-c*d+d*d)
def cv(u):
 a,b,c,d=u;return 3*a+d,3*b+2*d,d,3*c+2*d
def back(z):
 a,b,c,d=z
 assert (a-c)%3==0 and (b-2*c)%3==0 and (d-2*c)%3==0
 return (a-c)//3,(b-2*c)//3,(d-2*c)//3,c
def mul(u,v):
 a,b=cv(u)[:2],cv(u)[2:];c,d=cv(v)[:2],cv(v)[2:]
 s,t=mulc(a,c),mulc(b,bar(d));U,V=mulc(a,d),mulc(b,bar(c))
 q=tuple([s[i]-5*t[i]for i in range(2)]+[U[i]+V[i]for i in range(2)])
 assert all(x%3==0 for x in q)
 return back([x//3 for x in q])
def conj(u):
 a,b,c,d=cv(u);return back((a-b,-b,-c,-d))
from itertools import product
N={d:set() for d in (1,3,5,6)}
for u in product(range(-6,7),repeat=4):
 z=norm(cv(u))
 if z%9==0 and z//9 in N:N[z//9].add(u)
units=N[1];assert len(units)==6
def orbit(c,d):
 z={mul(mul(u,x),v) for x in [c,conj(c)] for u in units for v in units}
 assert all(norm(cv(x))==9*d for x in z)
 return z
g=defaultdict(set)
for l in open('cross.out'):
 if not l.startswith('cross '):continue
 _,h,dd,*r=l.split();d={'3':3,'4':6,'7':5}[dd]
 c=tuple(Ti*Matrix(list(map(int,r[:4]))));assert all(z.q==1 for z in c)
 assert norm(cv(c))==9*d and c in N[d]
 k=min(orbit(c,d));g[d,k].add(c)
for (d,k),z in sorted(g.items()):
 print(d,k,'orbit size',len(orbit(k,d)),'actual',len(z),'scaled quaternion coords',cv(k))
expected={3:{(-2,-2,-1,2),(-2,-1,0,0)},5:{min(orbit((-1,-2,-2,3),5))},6:{(-3,-3,-1,2),(-2,-3,-2,3)}}
for d in expected:assert {k for d0,k in g if d0==d}==expected[d]
print('total norms',[(d,len(S))for d,S in N.items()])

