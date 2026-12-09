"""Match count profiles to necessary genus-six arithmetic rows."""
import ast
import sys
from collections import Counter
from screen import closed
keys=set()
for l in open(sys.argv[1]):
    if not l.startswith('('):continue
    a,_,b=l.partition(') ')
    pol=ast.literal_eval(a+')')
    if len(pol)!=7 or pol[1]!=-16: continue
    N=closed(pol)
    n1=N[1];n2=2*N[2]+N[1];n3=3*N[3]+N[1]
    for s,t in ast.literal_eval(b):
        keys.add((n1,n2,n3,s.count(1),s.count(2),s.count(3)))
counts=Counter()
match=Counter()
for l in open(sys.argv[2]):
    a,_,b=l.partition(';')
    n=tuple(map(int,a.split()))
    counts[n[0]]+=1
    if n in keys: print(l.strip());match[n[0]]+=1
print('target profiles',len(keys),'tested',sorted(counts.items()),'passed',sorted(match.items()),file=sys.stderr)
assert len(keys)==1280
assert counts=={70:276,71:34,72:144}
assert match=={70:6}
