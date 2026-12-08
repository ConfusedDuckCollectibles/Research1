from ast import literal_eval
from collections import Counter
from pathlib import Path
numeric=[]
for d in (2,3):
 def rows(f,prefix):
  return [line for line in Path(f'{f}{d}.txt').read_text().splitlines()if line.startswith(prefix)]
 sc=rows('scan','totals ')
 assert dict(literal_eval(sc[0][7:]))=={((2,4),'N1'):552960,((2,4),'N2'):26976,((2,4),'PASS'):4512}
 bridge=rows('bridged','LOW ')
 trial=rows('lowthird','THIRD ')
 fin=rows('lowfourth','FOURTH ')
 conclusion=rows('conclusion','TOTAL ')
 assert len(trial)==116 and len(fin)==28
 assert not rows('conclusion','STILL')
 s=dict(literal_eval(conclusion[0][6:]))
 assert s=={((1,1,2),'base not full 2-torsion'):12,((1,1,2),'Torsion odd block rank'):12,((1,1,2),'Torsion even block not twice integral'):4}
 def hist(f,p,k):return Counter(tuple(int(v.split()[i]) for i in k)for v in rows(f,p))
 numeric.append((len(bridge),hist('lowthird','THIRD ',(6,7,-1)),hist('lowfourth','FOURTH ',(7,8,-2,-1))))
 print(f'F25 nonsquare {d}: {len(bridge)} normalized labels; {len(trial)} after X3; {len(fin)} after X4; exclusions {s}.')
assert numeric[0]==numeric[1]
print('Both presentations agree on point-count histograms. No cases remain.')
