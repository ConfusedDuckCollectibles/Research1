import re
from itertools import product
from fractions import Fraction as F
import fitz
pdf=fitz.open(__import__('sys').argv[1] if len(__import__('sys').argv)>1 else 'appendix.pdf')
s2=pdf[4].get_text(sort=True)
s4=pdf[6].get_text(sort=True)
num=lambda l:list(map(int,re.findall(r"(?<![.\d])\d+(?![.\d])",l)))
for p in pdf:
 t=p.get_text(sort=True)
 if t.lstrip().startswith('Table S2.'): s2=t
 if t.lstrip().startswith('Table S4.'): s4=t
def row(t,k):
 return next(l for l in t.splitlines() if l.strip().startswith(k))
print(row(s4,'Randomized: MRI')); print(row(s4,'Randomized to: No MRI'))
assert '627*' in row(s4,'Randomized: MRI') and '652' in row(s4,'Randomized to: No MRI')
for k,val in [('All',559),('MRI-detected cancer',36),('Recalled without cancer diagnosed',59),
              ('Cancers detected within',10),('Not recalled without',458)]:
 assert val in num(row(s2,k)),(k,row(s2,k))
# Independent integer reconstruction of all recall/cancer cross-tabs, given separate margins.
res=[]
for a,b,c,d in product(range(36,47),range(50,61),range(11),range(450,465)):
 if a+b+c+d==559 and a+b==95 and a+c==46 and d==458:
  res.append((a,b,c,d))
assert res==[(40,55,6,458)]
# Independent Venn-region enumeration for co-occurrence of the three outcome components.
def venn(I,L,N,U):
 poss=set()
 for il, in_, ln, iln in product(range(12),repeat=4):
  i,l,n=I-il-in_-iln,L-il-ln-iln,N-in_-ln-iln
  if min(i,l,n)<0 or sum([i,l,n,il,in_,ln,iln])!=U:continue
  poss.add((l+n+ln,L+N-ln-iln))
 return poss
assert venn(2,0,1,3)=={(1,1)}
assert venn(15,9,2,17)=={(2,9),(2,10),(2,11)}
assert F(47,663)-F(40,652)==F(1031,108069)
print('Independent PDF parser, integer contingency enumeration, Venn enumeration and exact fractions passed.')
