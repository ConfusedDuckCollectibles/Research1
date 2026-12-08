from itertools import permutations
from functools import lru_cache
S4=set(permutations(range(4)));e=tuple(range(4))
mul=lambda a,b:tuple(a[z]for z in b)
inv=lambda a:tuple(a.index(z)for z in e)
P=frozenset([frozenset([0,1]),frozenset([2,3])])
D={g for g in S4 if frozenset(frozenset(g[i]for i in s)for s in P)==P}
K={g for g in D if frozenset(g[i] for i in (0,1))==frozenset((0,1))}
cs=sorted({min(mul(g,d)for d in D)for g in S4})
assert (len(D),len(K),len(cs))==(8,4,3)
for g in S4:
 digits=[]
 for r in cs:
  t=mul(g,r);q=next(q for q in cs if mul(inv(q),t) in D)
  digits.append(mul(inv(q),t)not in K)
 assert sum(digits)%2==0,(g,digits)
def mul25(a,b,mod):
 return (a%5*(b%5)+mod*(a//5)*(b//5))%5+5*((a%5*(b//5)+a//5*(b%5))%5)
def add25(a,b):
 return (a+b)%5+5*((a//5+b//5)%5)
def neg25(a):
 return mul25(4,a,2)
@lru_cache(None)
def torsion(a,t,mod):
 sq=lambda x:mul25(x,x,mod)
 b=add25(mul25(3,sq(t),mod),a)
 A=mul25(3,t,mod)
 p=mul25(3,A,mod)
 q=add25(sq(A),mul25(1,b,mod)) # A²−4b = A²+b in characteristic 5
 assert b
 roots=[z for z in range(25)if mul25(z,add25(add25(sq(z),mul25(p,z,mod)),q),mod)==0]
 assert (len(roots)==3)==(b in {sq(x)for x in range(25)})
 return len(roots)==3
