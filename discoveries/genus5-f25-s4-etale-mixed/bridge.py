import re,sys
from ast import literal_eval
d=sys.argv[1]
with open(f'low-input-{d}.txt','w') as o:
 for l in open(f'scan{d}.txt'):
  if not l.startswith('SURV '):continue
  tags=re.findall(r"\([^()]*\)",l)
  k,eq,T=map(literal_eval,tags[:3])
  br=tuple(map(literal_eval,tags[3:7]))
  if k[0] and (None,None) not in br and T not in br:continue
  print(k[0],*eq,*T,*[p if p is not None else -1 for Q in br for p in Q],*map(int,l.split()[-2:]),file=o)
