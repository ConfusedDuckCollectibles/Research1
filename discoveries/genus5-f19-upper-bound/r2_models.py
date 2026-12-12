"""All degree-four quadratic discriminant sections passing elementary necessary counts."""
from itertools import product
from collections import Counter
import sys
p=19
def add(a,b):return ((a+b)%19)+19*((a//19+b//19)%19)
def neg(a):return (-a%19)+19*((- (a//19))%19)
def mul(a,b):
 x,y=a%19,a//19; u,v=b%19,b//19
 return (x*u+2*y*v)%19+19*((x*v+y*u)%19)
def sm(*v):
 a=0
 for b in v:a=add(a,b)
 return a
def conj(a):return a%19+19*((-(a//19))%19)
s1={x*x%19 for x in range(1,19)}
s2={mul(x,x) for x in range(1,361)}
def chi(a,d):
 return 0 if not a else 1 if a in (s1 if d==1 else s2) else -1
def pairs(a,b):
 s=0
 for x in range(361):
  for y in sq[sm(mul(mul(x,x),x),mul(a,x),b)]:
   if (x,y) <= (conj(x),conj(y)):
    assert y
    yield x,y,mul(x,x),1 if x<19 and y<19 else 2
sq=[[] for _ in range(361)]
for x in range(361):sq[mul(x,x)].append(x)
stats=Counter()
for a,b in [(1,14),(2,11)]:
 pts=list(pairs(a,b)); assert Counter(t[-1] for t in pts)=={1:24,2:175}
 # Monic section pole order 4 or 3; no quotient by y-negation needed.
 F=[(c0,c1,c2,1) for c0,c1,c2 in product(range(19),repeat=3)]
 F += [(c0,c1,1,0) for c0,c1 in product(range(19),repeat=2)]
 for c0,c1,c2,c3 in F:
  S=chi(c3,1); N2=375+bool(c3); b1=not c3; b2=0
  # First filter rational values so F361 operations run only after passing.
  for x,y,x2,d in pts:
   if d!=1:continue
   f=(c0+c1*x+c2*y+c3*x2)%19; S+=chi(f,1)
   N2+=bool(f); b1+=not f
  N1=25+abs(S)
  if not (32<=N1<=40 and N1%3==2):continue
  for x,y,x2,d in pts:
   if d!=2: continue
   f=sm(c0,mul(c1,x),mul(c2,y),mul(c3,x2));N2+=2*chi(f,2);b2+=not f
  if b1+2*b2>4: continue
  T=50-N1-b1
  rest=N2-N1-272-3*T-6*b2-4
  if T<0 or T%2 or rest<0 or rest%12:continue
  # b1+b2 measured even on degenerate sections; overinclusion is conservative.
  print(a,b,1 if S>0 else 2,N1,N2,0,c0,c1,c2,c3,0,0,0,0)
  stats[a,b,N1,N2]+=1
print(sum(stats.values()),sorted(stats.items()),file=sys.stderr)
