"""Read Figure 3 marker/error-bar coordinates; generate sensitivity to ±3 pixels."""
from itertools import product
from pathlib import Path
import hashlib
import csv
import numpy as np
from PIL import Image
from scipy.stats import t, norm, ttest_ind_from_stats
img=Path('gr3_lrg.jpg')
assert hashlib.sha256(img.read_bytes()).hexdigest()=='65ebc9d30823b34bbc9af0476f89b8d7d76b5632ec3a39ccb9ed8fc7f20b51cd'
A=np.asarray(Image.open(img).convert('RGB')).astype('int16')
if A.shape!=(1851,1961,3): raise ValueError(A.shape)
def groups(mask):
 indices=np.flatnonzero(mask)
 return [a for a in np.split(indices,np.where(np.diff(indices)!=1)[0]+1) if len(a)]
def coords(panel):
 yy=[168,276,383,489,597,705] if panel=='evoke' else [1135,1243,1349,1456,1564,1672]
 rows=(np.max(A[:,309:321,:],axis=2)<80).sum(axis=1)>5
 yy=[np.flatnonzero(rows)[abs(np.flatnonzero(rows)-v)<=3].mean() for v in yy]
 return np.polyfit(yy,[-2,-4,-6,-8,-10,-12],1)
# Windows around explicitly labeled time points in each public figure panel. y window
# contains only each named arm's two error caps and its interconnecting marker.
info={
 ('evoke',130): (1254, (482,540), (452,518), (419,470)),
 ('evoke',156): (1440, (538,625), (607,692), (227,248)),
 ('evoke+',130): (1254, (1333,1395), (1420,1484), (398,428)),
 ('evoke+',156): (1440, (1388,1481), (1459,1549), (208,213)),
}
def measure(x,ywin,rgb,thr=27,w=8):
 y1,y2=ywin
 pix=A[y1:y2+1,x-w:x+w+1,:]
 hits=(np.max(abs(pix-rgb),axis=2)<thr).sum(axis=1)
 cap=[g+y1 for g in groups(hits>=9)]
 if not 2<=len(cap):raise AssertionError((x,ywin,cap))
 return (float(cap[0].mean()),float(cap[-1].mean()))
def stat(diff,sa,sb,pair):
 n0,n1=pair
 d=sa*sa+sb*sb
 dfs=d*d/(sa**4/(n0-1)+sb**4/(n1-1))
 return (2*t.sf(abs(diff)/np.sqrt(d),dfs),np.sqrt(d),dfs)
rows=[]
for (panel,w),(x,yA,yB,ns) in info.items():
 def get(thr=27,half=8):
  l,r=measure(x,yA,[0,83,159],thr,half)
  L,R=measure(x,yB,[178,8,55],thr,half)
  k,b=coords(panel);a=k*(l+r)/2+b;c=k*(L+R)/2+b
  return a,c,-k*(r-l)/2,-k*(R-L)/2,(l,r,L,R)
 a,c,sa,sb,y=get()
 diff=a-c
 p,se,df=stat(diff,sa,sb,ns)
 chk=ttest_ind_from_stats(a,sa*np.sqrt(ns[0]),ns[0],c,sb*np.sqrt(ns[1]),ns[1],equal_var=False)
 assert abs(chk.pvalue-p)<1e-12
 print(panel,w,'means',round(a,4),round(c,4),'SEs',round(sa,4),round(sb,4),'n',ns,'difference',round(diff,4),'approx p',round(p,6),'df',round(df,1))
 xs=[]
 for perturb in product((-3,3),repeat=4):
  l,r,L,R=np.array(y)+perturb
  k,b=coords(panel)
  aa=k*(l+r)/2+b;cc=k*(L+R)/2+b
  naa=-k*(r-l)/2;ncc=-k*(R-L)/2
  pp,se2,_=stat(aa-cc,naa,ncc,ns)
  xs.append((aa-cc,pp))
 print(' ±3 pixel corner sensitivity (not confidence bounds)',np.min(xs,axis=0),np.max(xs,axis=0))
 rho=(sa*sa+sb*sb-(diff/norm.isf(.0039/2))**2)/(2*sa*sb)
 print(' within-pair estimated-mean correlation needed to obtain 0.0039 in a normal contrast',round(rho,5))
 print(' hue threshold cross-check',[(thr,tuple(round(v,4) for v in get(thr,8)[:4])) for thr in (24,27,30,32)])
 rows.append((panel,w,*ns,a,c,sa,sb,diff,p))
with open('replayed.csv','w') as f:
 w=csv.writer(f)
 w.writerow(['trial','week','n_sema','n_pbo','mean_sema','mean_pbo','se_sema','se_pbo','difference','approx_p'])
 w.writerows(rows)
# Independent trials, approximate inverse-variance synthesis of the displayed subsets.
# This is not a pooled treatment-effect analysis for randomized participants.
for w in [130,156]:
 rr=[r for r in rows if r[1]==w]; ds=np.array([r[8] for r in rr]); vs=np.array([r[6]**2+r[7]**2 for r in rr])
 est=np.sum(ds/vs)/np.sum(1/vs); se=1/np.sqrt(np.sum(1/vs))
 print('week',w,'descriptive fixed-effect',est,se,'p',2*norm.sf(abs(est)/se),'trial difference',ds[1]-ds[0],'p',2*norm.sf(abs(ds[1]-ds[0])/np.sqrt(vs.sum())))
print('Source hash',hashlib.sha256(img.read_bytes()).hexdigest())
assert rows[0][8]<-.4 and .39<rows[0][9]<.52
assert rows[2][8]>1.5 and .012<rows[2][9]<.024
