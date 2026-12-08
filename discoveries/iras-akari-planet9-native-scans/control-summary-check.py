from pathlib import Path
from collections import defaultdict
import numpy as np,re
from scipy.optimize import minimize
def read(path):
 out=[]
 for l in Path(path).read_text().splitlines():
    if 'srcfit.tbl' not in l:continue
    name=re.search(r'/[ab][0-9]?_?\d*.*?_(\d\d)_srcfit.tbl',l)
    if not name:
        name=re.search(r'_(\d{2})_srcfit.tbl',l)
    v=re.sub('<[^>]+>','',l).split()
    out.append((v[3],float(v[6]),float(v[8])/1000,float(v[-2]),float(v[-1]),int(name[1])))
 return out
for i in [1,2]:
 scan=read(f'control-{i}-summary.tbl')
 V=np.array([(a,s,f,c,d) for _,a,s,f,c,d in scan])
 good=(V[:,4]>=.9)&(V[:,3]>.8)&(V[:,2]>0)
 q=V[good]
 s=q[:,2]/np.median(q[:,2]);r=1.4826*np.median(abs(s-1))
 print(i,'scans',len(V),'clear fits',len(q),'flux MAD frac',r,'ratio quantiles',np.round(np.quantile(s,[0,.1,.25,.5,.75,.9,1]),3))
 for j in [0,1]:
    ar=q[(abs(q[:,0])<.75) if j==0 else abs(q[:,0])>=.75,2]
    print('low/high cross',j,len(ar),np.median(ar))
