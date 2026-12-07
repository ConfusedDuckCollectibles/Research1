"""Independently count projective zeros by evaluating all 62 points of each fiber."""
from itertools import product
from pathlib import Path
import json
import numpy as np
P=61
rng=np.random.default_rng(6104)
B=np.array([[1,t,t*t%P,t*t*t%P] for t in range(P)]+[[0,0,0,1]],np.int32)
for stem in ['2-0','3-24','6-8']:
 rows=json.loads(Path(f'triple-stable-{stem}.json').read_text())
 M=np.array([row[2] for row in rows],np.int32)
 H=np.einsum('ij,fjk->fik',B,M).reshape(-1,6)%P
 totals=[]
 for top in range(6):
  if top<=2:
   E=np.array([s+(1,)+(0,)*(5-top) for s in product(range(P),repeat=top)],np.int32)
  else:
   E=np.concatenate((rng.integers(0,P,(700,top),dtype=np.int32),np.ones((700,1),np.int32),np.zeros((700,5-top),np.int32)),axis=1)
  ns=[];invalid=0
  for i in range(0,len(E),128):
   G=(E[i:i+128]@H.T%P==0).reshape(-1,74,62).sum(axis=2)
   invalid+=int((G.max(axis=1)==62).sum())
   ns.extend(G[G.max(axis=1)<62].sum(axis=1))
  assert 119 not in ns
  totals.append((top,len(E),invalid,max(ns,default=0)))
 print(stem,totals,flush=True)
