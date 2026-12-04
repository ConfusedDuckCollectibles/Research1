from fractions import Fraction as F
from itertools import product
# Vectors are (participants, primary effectiveness events, primary safety events, deaths).
# All-arm values: Results. Pair-eligible values: Tables 2 and 3.
data={
 'Aspirin': ((6090,77,177,12),(4441,54,126,9),(5609,68,167,8)),
 'Warfarin': ((4231,52,142,10),(3655,38,122,7),(3873,45,129,9)),
 'Rivaroxaban': ((4996,47,174,18),(4434,39,157,14),(3736,38,128,14)),
}
def strata(total,x,y):
 return (tuple(a+b-t for t,a,b in zip(total,x,y)),
         tuple(t-b for t,b in zip(total,y)),
         tuple(t-a for t,a in zip(total,x)))
def bound(n,e,s):
 return F(max(e,s),n),F(min(n,e+s),n)
def pct(x):return f'{100*float(x):.6f}%'
def diff(x,y):
 return F(x[1],x[0])-F(y[1],y[0])
reconstructed={a:strata(*d) for a,d in data.items()}
assert {a:x[0] for a,x in reconstructed.items()}=={
 'Aspirin':(3960,45,116,5),'Warfarin':(3297,31,109,6),'Rivaroxaban':(3174,30,111,10)}
for drug,ss in reconstructed.items():
 print(drug,ss)
 for k,(n,e,s,d) in enumerate(ss):
  assert 0<=d<=e<=n and 0<=s<=n
  print(k,'event rates',*[pct(F(i,n)) for i in (e,s,d)])
  if k==0: print('union bounds',*[pct(x) for x in bound(n,e,s)])
 assert tuple(map(sum,zip(*ss)))==data[drug][0]
 assert tuple(map(sum,zip(ss[0],ss[1])))==data[drug][1]
 assert tuple(map(sum,zip(ss[0],ss[2])))==data[drug][2]
for comparator in ('Warfarin','Rivaroxaban'):
 a,w = (reconstructed[k][0] for k in ('Aspirin',comparator))
 for i,key in [(1,'effectiveness'),(2,'safety'),(3,'death')]:
  print('Aspirin minus',comparator,key,pct(F(a[i],a[0])-F(w[i],w[0])))
 am,ap=bound(*a[:3]); wm,wp=bound(*w[:3])
 print('Aspirin minus',comparator,'composite bounds',pct(am-wp),pct(ap-wm))
 # Demonstrate sharpness non-parametrically: all ranges of intersections
 # are achieved by choosing from four nonnegative event/non-event cells.
 def attainable(n,e,s):
  return {e+s-i for i in range(min(e,s)+1) if n-e-s+i>=0}
 ya,yw=attainable(*a[:3]),attainable(*w[:3])
 assert min(F(i,a[0])-F(j,w[0]) for i,j in product(ya,yw))==am-wp
 assert max(F(i,a[0])-F(j,w[0]) for i,j in product(ya,yw))==ap-wm
# Independent enumeration of all small runs: states encode neither, effectiveness,
# safety, or both. This tests the sharp union count identity directly.
checked=0
for n in range(1,8):
 empirical={}
 for row in product(range(4),repeat=n):
  e=sum(bool(i&1) for i in row);s=sum(bool(i&2) for i in row)
  empirical.setdefault((e,s),set()).add(sum(i!=0 for i in row))
 for (e,s),vals in empirical.items():
  assert vals==set(range(max(e,s),min(n,e+s)+1))
  checked+=1
print('Verified small-table margins:',checked)
