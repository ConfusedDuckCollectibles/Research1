"""Replay the necessary profile table by sorted geometric branch tuples."""
from math import gcd,lcm
from collections import Counter,defaultdict
def divs(n):return [d for d in range(1,n+1) if n%d==0]
def brute(n):
  d=[(v,n-n//v) for v in divs(n)[1:]]
  targ=12+2*n
  def rec(i,loss,labels):
    if loss==0:
      if lcm(*labels)==n:yield Counter(labels)
      return
    if i>=len(d):return
    for j in range(i,len(d)):
      b,k=d[j]
      if k<=loss:yield from rec(j,loss-k,labels+(b,))
  for s in rec(0,targ,()):
    # Frobenius acts on a local inertia generator by 25^degree.
    if any(pow(25,count,e)!=1 for e,count in s.items()):continue
    g={1:0}
    for dd in divs(n)[1:-1]:
      total=0
      for e,c in s.items():
        reduced=lcm(e,n//dd)//(n//dd)
        assert dd%reduced==0
        total+=c*(dd-dd//reduced)
      u=2-2*dd+total
      if u%2 or u<0:break
      g[dd]=u//2
    else:yield tuple(sorted(s.items())),g
cc=defaultdict(int)
survivors=[]
for n in range(2,505):
 if not n%5:continue
 for s,g in brute(n):
  cc[n]+=1
  if not any((n//d)*(26+10*h)<85 or (n//d==3 and h==1) for d,h in g.items()):
   survivors.append((n,s))
print("checked orders/profiles",sorted(cc.items()))
print("survivors",survivors)
assert survivors==[(4,((2,1),(4,6))),(8,((8,4),)),(16,((8,1),(16,2)))]
