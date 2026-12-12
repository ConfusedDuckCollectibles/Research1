import re,sys
from fractions import Fraction
from math import prod
def elem(a):
 if 'w' not in a: return int(a),0
 ans=[0,0]
 for t in re.findall(r'[+-]?[^+-]+',a):
  i=t.endswith('w')
  if i: t=t[:-1]
  ans[i]+=int(t if t not in ['','+','-'] else t+'1')
 return ans
n=int(sys.argv[1]); parts=open(sys.argv[2]).read().split('&Hlattice (#')[1:]
mass=0
print(len(parts))
for part in parts:
 lines=part.splitlines()
 assert len(lines[1:n+1])==n
 h=[[elem(x) for x in line.split()] for line in lines[1:n+1]]
 assert all(len(row)==i+1 for i,row in enumerate(h))
 a=prod(int(t[0])**int(t[1] or 1) for t in re.findall(r'(\d+)(?:\^(\d+))?',lines[n+1].split('=')[1]))
 mass+=Fraction(1,a)
 print(' '.join(str(x) for row in h for y in row for x in y))
 print(lines[n+3].split()[0:4] and ' '.join(lines[n+3].split()[:4]))
assert n==7 and len(parts)==5225 and mass==Fraction(160120367,165888)
print(n,mass,file=sys.stderr)
