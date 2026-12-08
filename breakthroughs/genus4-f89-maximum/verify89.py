"""Direct projective evaluation and exact model invariance tests."""
from data89 import *
from symmetry89 import action
import random,itertools
def direct(x,y,zs):
    X2=mul(x,x);Y2=mul(y,y)
    mon=(mul(X2,x),mul(X2,y),mul(x,Y2),mul(Y2,y))
    q=z
    for a,b in zip(zs,mon):q=add(q,mul(a,b))
    return q
def coeff(cols,weights):
    Q=[z]*4
    for c,t in zip(cols,weights):
        for i,v in enumerate(c):Q[i]=add(Q[i],mul(v,S(t)))
    return Q
def powers(q,st):
    val=0
    for t in q:val=(val*st+t)%p
    return val
def fast(q):
    return int(q[0]==0)+sum(powers(q,t)==0 for t in range(p))
def score(s,coef):
    ss=0;zero=0
    for m in s:
        q=[sum(x*a for x,a in zip(c,coef))%p for c in zip(*m)]
        zero+=not any(q)
        ss+=fast(q)
    return ss,zero

if __name__=='__main__':
  rng=random.Random(890108)
  vs=[tuple(int(i==j) for i in range(6)) for j in range(6)]+[tuple(rng.randrange(p) for i in range(6)) for _ in range(14)]
  chart=[(S(t),one) for t in range(p)]+[(one,z)]
  inert=[(add(x,mul(y,(0,1))),sub(x,mul(y,(0,1)))) for x,y in chart]
  assert len({div(x,y) for x,y in inert})==90
  for i,ab in enumerate(BASES):
    for j in [0,1]:
      s,raw=matrices(*source(ab),j)
      G=action(*source(ab),j)
      for v in vs:
        for m,(rat,R,U,Q) in zip(s,raw):
          tab=fast([sum(x*t for x,t in zip(c,v))%p for c in zip(*m)])
          actual=coeff(Q,v)
          brute=sum(direct(x,y,actual)==z for x,y in (chart if rat else inert))
          assert tab==brute,(i,j,R,v,tab,brute)
        old=score(s,v)
        for g in G:
          w=tuple(sum(x*t for x,t in zip(r,v))%p for r in g)
          assert score(s,w)==old,(i,j,v,w,score(s,w),old)
      print('checked every fiber, direct projective evaluation, and all symmetries',i,j,len(vs),flush=True)
