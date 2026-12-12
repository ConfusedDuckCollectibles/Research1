import json
from pathlib import Path
from collections import Counter
from scipy.stats import binomtest
import numpy as np
for f in sorted(Path('.').glob('*.jsonl')):
 D=[json.loads(s) for s in f.open()]
 if len(D)!=143:continue
 allr={}
 for label,subset in [('all',D),('n>=15',[d for d in D if d[1]>=15]),('n>=25',[d for d in D if d[1]>=25])]:
  rec={k:{p:round(float(np.median([d[-1][k][p] for d in subset])),6) for p in ['train','test','signed_outer'] if subset[0][-1][k][p] is not None} for k in ['nd','mond','nfw']}
  c={}
  for key in ['mond','nfw']:
   p='test' if 'test' in rec['nd'] else 'train'
   delta=np.array([d[-1]['nd'][p]-d[-1][key][p] for d in subset])
   nde=np.array([d[-1]['nd']['signed_outer']-d[-1][key]['signed_outer'] for d in subset])
   c[key]=[int((delta<0).sum()),int((delta>0).sum()),float(np.median(delta)),float(np.median(nde))]
  print(f.name,label,len(subset),rec,c,'nd positive',sum(d[-1]['nd']['signed_outer']>0 for d in subset),'nd boundary',sum(d[-1]['nd']['edge'] for d in subset))
 if f.name.startswith('full'):
  for k,i in [('nd',1),('mond',2)]:
   bad=[(d[0],d[-1][k]['train'],d[3][i]) for d in D if d[-1][k]['train']>d[3][i]+0.025]
   print('bad '+k,len(bad),sorted(bad,key=lambda x:x[1]-x[2],reverse=True)[:15])
