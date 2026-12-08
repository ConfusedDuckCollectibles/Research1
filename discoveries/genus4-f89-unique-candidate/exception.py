from classify import *
H=full(LOW[2]); vs=vectors(H);aa=aut(H,vs)
V=frozenset([0,3,12,15,37,38,41,42,212,215,216,219,241,242,253,254])
I=tuple(tuple(int(i==j) for i in range(8)) for j in range(4))
def cmul(a,b):
 return tuple(times(a,c) for c in b)
def ord0(a):
 x=I
 for i in range(1,65):
  x=cmul(a,x)
  if x==I:return i
 raise AssertionError
def traces(a):
 n=ord0(a); x=I; tr=[]
 for i in range(n):
  tr.append(sum(c[j] for j,c in enumerate(x)))
  x=cmul(a,x)
 return n, tuple(tr),sum(tr)//n
S=[a for a in aa if frozenset(apply(tuple(bits(c) for c in a+tuple(map(wm,a))),x) for x in V)==V]
for a in S:print(traces(a),a)
assert len(S)==2 and {ord0(a) for a in S}=={1,2}
assert sum(bits(x) in V for x in vs[3])==8
