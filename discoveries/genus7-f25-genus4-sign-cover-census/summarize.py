import ast
from collections import Counter
from pathlib import Path
from sieve import closed
import sys
models={}
for line in Path('glue.out').read_text().splitlines():
 a,_,b=line.partition(') '); p=ast.literal_eval(a+')'); rs=ast.literal_eval(b)
 N=closed(p); key=(N[1],N[1]+2*N[2],N[1]+3*N[3])
 assert key not in models
 models[key]=p,rs
m=set(models)
pairs=set(x[:2] for x in m)
patterns=set((*x,*(r.count(j) for j in (1,2,3))) for x in m for r,s in models[x][1])
all_rows={(p,r,s) for p,rs in models.values() for r,s in rs}
if sys.argv[1]=='prepare':
 for name,results in (('pairs.txt',pairs),('patterns.txt',patterns)):
  Path(name).write_text(''.join(' '.join(map(str,t))+'\n' for t in sorted(results)))
else:
 seen=set(); seen_polys=set(); rows=set(); by_rep=Counter(); by_pts=Counter()
 for i in range(3):
  for raw in Path(f'sign{i}.out').read_text().splitlines():
   j,a,b,t,n1,n2,n3,r1,r2,r3=map(int,raw.split());assert i==j
   rem=6-r1-2*r2-3*r3;assert rem==0 or 4<=rem<=6
   part=(1,)*r1+(2,)*r2+(3,)*r3+((rem,) if rem else ())
   p,rs=models[n1,n2,n3]
   valid=[s for r,s in rs if r==part];assert valid
   seen.add((n1,n2,n3,r1,r2,r3));seen_polys.add(p)
   for s in valid: rows.add((p,part,s));by_pts[(n1,s)]+=1
   by_rep[i]+=1
 print('by representative, normalized sections:',sorted(by_rep.items()))
 print('formal to realized point-and-branch tuples:',len(patterns),len(seen))
 print('formal to realized polynomial / simple-total branch pattern rows:',len(all_rows),len(rows))
 print('formal to realized polynomials:',len(models),len(seen_polys))
 print('eliminated polynomial coefficient tuples:', sorted({p for p,_ in models.values()}-seen_polys))
 print('section counts by N1 and each permitted total pattern:',sorted(by_pts.items()))
