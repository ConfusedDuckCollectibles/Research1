"""Build and apply the simultaneous necessary profile filter."""
import ast
from collections import Counter
from screen import closed
from pathlib import Path
import sys

def targets(filename):
    keys=set()
    with open(filename) as source:
        for line in source:
            a,_,b=line.partition(') ')
            pol=ast.literal_eval(a+')')
            assert len(pol)==7 and pol[1]==-19
            n=closed(pol)
            n1,n2,n3=n[1],2*n[2]+n[1],3*n[3]+n[1]
            assert n1==67
            for s,t in ast.literal_eval(b):
                assert t==(1,)
                keys.add((n1,n2,n3,s.count(1),s.count(2),s.count(3)))
    return keys

keys=targets(sys.argv[1])
early=sorted({(n2,z1,z2) for n1,n2,n3,z1,z2,z3 in keys})
Path("early.txt").write_text(''.join("%d %d %d\n"%x for x in early))
print("arithmetic low-degree profiles",len(keys),"degree-two keys",len(early),file=sys.stderr)
if len(sys.argv)==3:
    passed=Counter()
    tested=0
    for l in open(sys.argv[2]):
        a,_,_=l.partition(';')
        n=tuple(map(int,a.split()))
        tested+=1
        if n in keys:
            print(l.strip())
            passed[n]+=1
    print('tested after degree-two filter',tested,'passed',sum(passed.values()),file=sys.stderr)
    print("distinct matching profiles",len(passed),file=sys.stderr)
    from collections import defaultdict
    z=defaultdict(int)
    for p,n in passed.items():z[p[3]]+=n
    print("rational simple-place distribution",sorted(z.items()),file=sys.stderr)
