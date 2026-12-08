"""Verify representative-level support and the live ceiling on unresolved cases."""
from collections import Counter
from hashlib import sha256
import json
def read(n):
 return [list(map(int,l.split())) for l in open(n) if not l.startswith('#') and l.strip()]
def rank(S):
 P={}
 for n in S:
  while n:
   l=n.bit_length()
   if l not in P:P[l]=n;break
   n^=P[l]
 return len(P)
C=json.load(open('rank9-classes-all.json'))
D={i for i,r in enumerate(C) if any(x.endswith(':0') for x in r['counts'])}
U=set(range(len(C)))-D
assert len(C)==210 and len(D)==36 and len(U)==174
seen=set()
for i,s,n,q,*K in read('parity9.txt'):
 assert i in U and i not in seen and s==1 and n==256
 seen.add(i)
 assert len(K)==len(set(K))==32 and 0 in K
 assert all((x&z).bit_count()%2==0 for x in C[i]['K'] for z in K)
 assert all((x^y).bit_count()!=8 for x in K for y in K if x!=y)
assert U==seen
H=set()
for i in D:
 with open(f'census-67/{i}-cert.log') as f:
  end=f.read().splitlines()[-1];assert end.startswith('ALL CHECKED 0 ')
  assert int(end.split()[-1])>0
 H.add(i)
assert H==D
print('174 representative parity spectra verify; all 36 exact support-negative classes have complete pair-certificate logs')
