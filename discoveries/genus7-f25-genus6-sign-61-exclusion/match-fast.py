from ast import literal_eval
from collections import Counter
from functools import lru_cache
from pathlib import Path
import sys

@lru_cache(None)
def places(s):
  out=[]
  for p,t in literal_eval(s):
    assert t==(1,)
    out.append(tuple(p.count(i) for i in (1,2,3)))
  return out

keys=set()
for line in open(sys.argv[1]):
  a,sep,s=line.rstrip().partition(") ")
  assert sep
  h=a[1:].split(", ")
  assert len(h)==7 and h[:2]==["1","-25"] and h[-1]=="0"
  b,c=map(int,h[2:4])
  for z in places(s):keys.add((61,201+2*b,14626+15*b+3*c,*z))
early=sorted({(n2,z1,z2) for n1,n2,n3,z1,z2,z3 in keys})
Path("early-fast.txt").write_text(''.join("%d %d %d\n"%x for x in early))
print("arithmetic low-degree profiles",len(keys),"degree-two keys",len(early),file=sys.stderr)
if len(sys.argv)==3:
  passed=Counter()
  tested=0
  for l in open(sys.argv[2]):
    a,_,_=l.partition(";")
    key=tuple(map(int,a.split()))
    tested+=1
    if key in keys:
      passed[key]+=1
      print(l.rstrip())
  print("tested complete profiles",tested,"passed",sum(passed.values()),file=sys.stderr)
  print("distinct matching profiles",len(passed),file=sys.stderr)
