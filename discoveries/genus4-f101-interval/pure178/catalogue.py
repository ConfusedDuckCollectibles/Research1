"""Pass the published Schiemann D-43 dim4 text file as argv[1]."""
from collections import Counter
from fractions import Fraction
import re,sys
s=open(sys.argv[1],encoding="utf8").read().split("&Gram")[0]
parts=re.split(r'&Hlattice \(#(\d+) <- #[^)]+\)\n',s)
counts=Counter()
mass=Fraction()
keep=[]
for i,t in zip(parts[1::2],parts[2::2]):
 size=1
 for p in re.search(r'\|Aut\|\s*=\s*([^\n]+)',t)[1].strip().split('*'):
  u,_,v=p.partition('^')
  size*=int(u)**int(v or 1)
 mass+=Fraction(1,size)
 norm1=int(re.search(r'#short vectors:\s*(\d+)',t)[1])
 if norm1:
  counts["norm one"]+=1
 elif size%3==0:
  counts["order three"]+=1
 elif size>=8:
  assert size&(size-1)==0
  counts["larger 2-group"]+=1
 else:
  assert size in (2,4)
  keep.append(int(i))
  counts[f"remaining size {size}"]+=1
assert sum(counts.values())==69 and mass==Fraction(15355,1152)
print(counts)
print('Mass',mass)
print('Remaining labels:',keep)
