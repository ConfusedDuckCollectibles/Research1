from audit import load,fit,choose,ids,brr
import numpy as np,pandas as pd
from scipy.stats import t
a=pd.concat([load(c) for c in 'FGH'],ignore_index=True)
m=fit(a,['age','bmi','male','smoke'])[0];md=float(np.nanmedian(a.bmi))
for c in 'IJL':
 d=load(c);weight='WTPH2YR' if c=='L' else 'WTMEC2YR'
 d=d[d.DIQ010.eq(2)&d.DIQ160.eq(2)&d.LBXGH.notna()&d[weight].gt(0)].copy()
 age=d.age.values;boy=age<60;old=age>70;eligible=(age>=35)&(age<=70);bmi=d.bmi.values; y=d.LBXGH.ge(5.7).values;w=d[weight].values;s=m(d)
 for imputed in [False,True]:
  b=eligible&((np.where(np.isnan(bmi),md,bmi) if imputed else bmi)>=25)
  def factors(w):
   cap=float(w@b)
   full=choose(s,w,cap)
   # Training-free, bounded comparator: everyone >70 first, then
   # people qualifying under original rule, ordered by age only.
   # Remaining cohort ranks below those two pools.
   z=age+np.where(old,200.,np.where(b,100.,0.))
   plain=choose(z,w,cap)
   # Age allocation isolates the envelope by keeping the full model's RISK
   # ordering and the full test quantity identical.
   same=ids(d,w,s,b,'range')
   fine=ids(d,w,s,b,'byAge')
   ws=np.stack([full,plain,same,fine])*w
   assert np.allclose(ws.sum(axis=1),cap)
   dlt=(ws-b*w)
   def o(v):return 1e5*(dlt@v)/w.sum()
   N=o(y); U=o(y&boy); O=o(y&old)
   return np.r_[N,U,O,(N[0]-N[1:]),[old@ws[0],old@ws[1],w@old]/(w.sum()/100)]
  arr=factors(w);q=np.array([factors(x) for x in brr(d,w)])
  se=np.sqrt(4*np.mean((q-arr)**2,axis=0));z=t.ppf(.975,len(q)-1)
  print(c,imputed,'n',len(d),'baseline testing %',round(100*(w@b)/w.sum(),2),'net',arr[:4].round(2).tolist(),
   'under60 net',arr[4:8].round(2).tolist(),'over70 net',arr[8:12].round(2).tolist(),'old testing as percent of total population',arr[15:].round(2).tolist())
  print('  netCI',np.c_[arr-z*se,arr+z*se][:4].round(2).tolist(),'full minus alternatives point',arr[12:15].round(2).tolist(),
   'CI',np.c_[arr-z*se,arr+z*se][12:15].round(2).tolist())
