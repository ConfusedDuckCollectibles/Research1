"""Translate admissible zeta polynomials into N1–N4 and branch-count targets."""
from fast import closed
import ast
from pathlib import Path
import sys
rows=set()
for line in open(sys.argv[1]):
    a,b=line.split(") ",1)
    p=ast.literal_eval(a+")")
    D=closed(p)
    N=[sum(d*D[d] for d in range(1,k+1) if k%d==0) for k in range(1,5)]
    for simple,total in ast.literal_eval(b):
        assert total==(1,1)
        Z=[simple.count(k) for k in range(1,5)]
        rows.add(tuple(N+Z))
for name,data in (("target.txt",rows),("allow.txt",{(r[0],r[1],r[4]) for r in rows})):
    Path(name).write_text("".join(" ".join(map(str,r))+"\n" for r in sorted(data)))
