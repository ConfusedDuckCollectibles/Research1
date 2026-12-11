"""Unramified rational fibres of the only remaining cyclic-16 profile."""
from collections import Counter
for r in (2,3):
  # u^2=r in F25, and v^2=u (u is a nonsquare F25).
  def add(a,b):return (a%5+b%5)%5+5*((a//5+b//5)%5)
  def mul(a,b):return (a%5*(b%5)+r*(a//5)*(b//5))%5+5*((a%5*(b//5)+(a//5)*(b%5))%5)
  assert 5 not in {mul(a,a) for a in range(25)}
  def gm(a,b):
    a,d=a;b,e=b
    return (add(mul(a,b),mul(5,mul(d,e))),add(mul(a,e),mul(d,b)))
  def powr(z,k):
    u=(1,0)
    while k:
      if k%2:u=gm(u,z)
      z=gm(z,z);k//=2
    return u
  def neg(a):return add(add(a,a),add(a,a))
  def gneg(z):return tuple(neg(a) for a in z)
  def plus(a,b):return tuple(add(x,y) for x,y in zip(a,b))
  one=(1,0)
  rr=[powr((x,1),39) for x in range(25)]
  for x,R in enumerate(rr):
    assert powr((x,1),25)==(x,neg(1))
    assert powr(R,16)==one
    assert gm((x,neg(1)),powr((x,1),14))==R
  hist=Counter(rr)
  print(r,"split-fibre multiplicities:",sorted(hist.values()),"upper bound",16*max(hist.values())+2)
  assert max(hist.values())<=5
