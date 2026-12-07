"""Enumerate elliptic trace -12 isomorphism classes over F61."""
p=61
S=[0]*p
for y in range(p):S[y*y%p]+=1
classes=set()
for a in range(p):
 for b in range(p):
  if (4*a**3+27*b*b)%p==0:continue
  if 1+sum(S[(x**3+a*x+b)%p] for x in range(p))!=74:continue
  classes.add(min((a*u**4%p,b*u**6%p) for u in range(1,p)))
assert sorted(classes)==[(2,0),(3,24),(6,8)]
print('trace -12 elliptic isomorphism representatives',sorted(classes))
