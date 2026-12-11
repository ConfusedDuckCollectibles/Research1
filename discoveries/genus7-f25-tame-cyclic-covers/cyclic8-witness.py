"""Independently find and count the sharp pure rational branch C8 example."""
from itertools import product
def add(x,y):return (x%5+y%5)%5+5*((x//5+y//5)%5)
def mul(x,y):return (x%5*(y%5)+2*(x//5)*(y//5))%5+5*((x%5*(y//5)+(x//5)*(y%5))%5)
negs=[next(y for y in range(25) if add(x,y)==0) for x in range(25)]
def power(a,n):
 t=1
 for i in range(n):t=mul(t,a)
 return t
def evals(l,es):
 return [mul(mul(power(x,es[0]),power(add(x,4),es[1])),power(add(x,negs[l]),es[2]))
         for x in range(25)]
roots={x:sum(power(y,8)==x for y in range(25)) for x in range(25)}
best=(0,)
for l,exps in product(range(2,25),product((1,3,5,7),repeat=3)):
 for c in range(1,25):
  n=1+sum(roots[mul(c,v)] for v in evals(l,exps)) # infinity is fully ramified
  if n>best[0]:best=(n,l,exps,c)
assert best[0]==84
n,l,es,c=best
assert l not in (0,1) and all((e%2) for e in es) and sum(es)%2
literal=[(x,y) for x,v in enumerate(evals(l,es)) for y in range(25) if power(y,8)==mul(c,v)]
assert len(literal)==83
print("literal 84-point witness:",best)
