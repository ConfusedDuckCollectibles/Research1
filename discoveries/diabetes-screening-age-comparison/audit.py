"""Aggregate reanalysis of publicly released, deidentified CDC NHANES cycles."""
import numpy as np,pandas as pd
from scipy.linalg import hadamard
from sklearn.linear_model import LogisticRegression
from scipy.stats import t
from pathlib import Path
def load(c):
 var={
  'DEMO':['SEQN','RIDAGEYR','RIAGENDR','RIDEXPRG','WTMEC2YR','SDMVPSU','SDMVSTRA'],
  'BMX':['SEQN','BMXBMI'],
  'GHB':['SEQN','LBXGH','WTPH2YR'],
  'DIQ':['SEQN','DIQ010','DIQ160'],
  'SMQ':['SEQN','SMQ020','SMQ040'],
  'GLU':['SEQN','LBXGLU','WTSAF2YR']}
 df=None
 for n,keys in var.items():
  x=pd.read_sas(f'{n}_{c}.xpt',format='xport')
  keys=[k for k in keys if k in x]
  assert not x.SEQN.duplicated().any()
  y=x[keys]
  df=y if df is None else df.merge(y,how='left',on='SEQN',validate='one_to_one')
 df=df[(df.RIDAGEYR>=20)&~df.RIDEXPRG.eq(1)].copy()
 df['age']=df.RIDAGEYR
 df['bmi']=df.BMXBMI
 df['male']=df.RIAGENDR.map({1:1.,2:0.})
 df['smoke']=np.select((df.SMQ020.eq(2)|df.SMQ040.eq(3),df.SMQ040.isin([1,2])),(0.,1.),default=np.nan)
 df['y']=(df.DIQ010.eq(1)|df.LBXGH.ge(6.5)|df.LBXGLU.ge(126)).astype(float)
 df.loc[~df.DIQ010.eq(1)&df.LBXGH.isna()&df.LBXGLU.isna(),'y']=np.nan
 return df
def fit(a,cols,yt='y'):
 x=a[cols].to_numpy().copy();y=a[yt].values;keep=np.isfinite(y)
 x=x[keep];y=y[keep];im=np.nanmedian(x,axis=0);x=np.where(np.isfinite(x),x,im)
 mu=x.mean(0);sd=x.std(0)
 clf=LogisticRegression(C=.3,solver='liblinear',max_iter=3000,random_state=20260809)
 clf.fit((x-mu)/sd,y)
 def score(z):
  q=z[cols].to_numpy()
  return clf.decision_function((np.where(np.isfinite(q),q,im)-mu)/sd)
 return score,clf.coef_[0]/sd
def choose(z,w,q):
 w=np.asarray(w);z=np.asarray(z)
 if q<=1e-8:return np.zeros(len(w))
 assert q<=w.sum()+1e-7
 vals,inv=np.unique(z,return_inverse=True)
 totals=np.bincount(inv,weights=w)[::-1]
 leftover=np.clip(q-np.r_[0,np.cumsum(totals[:-1])],0,None)
 mid=(np.divide(leftover,totals,out=np.zeros_like(leftover),where=totals>0)).clip(0,1)
 out=mid[::-1][inv]
 assert abs(q-w@out)<max(1e-5,1e-12*w.sum())
 return out
def ids(d,w,score,target,kind):
 no=np.ones(len(d),dtype=bool)
 age=d.age.to_numpy()
 bmi=d.bmi.to_numpy()
 incl=no if kind=='full' else (age>=35)&(age<=70) if kind=='range' else no
 s=np.zeros(len(d))
 strata=np.digitize(age,[35,45,55,65,71]) if kind=='byAge' else np.zeros(len(d),int)
 for j in sorted(set(strata[incl])):
  mask=(strata==j)&incl
  s[mask]=choose(score[mask],w[mask],float(w[mask]@target[mask]))
 return s
def outcomes(d):
 a,b=d.LBXGH.to_numpy(),d.LBXGLU.to_numpy()
 return {'a1c57':a>=5.7,'a1c65':a>=6.5,'eitherPre':(a>=5.7)|(b>=100),'bothPre':(a>=5.7)&(b>=100),'eitherDM':(a>=6.5)|(b>=126),'bothDM':(a>=6.5)&(b>=126)}
def brr(d,w):
 # Group two masked PSUs within each stratum. Use orthogonal Hadamard columns
 # for Fay replication and t intervals; not individual-person resampling.
 strata=sorted(set(d.SDMVSTRA));N=1
 while N<=len(strata):N*=2
 H=hadamard(N)[:,1:len(strata)+1]
 ss=np.zeros(len(d));idx=np.zeros(len(d),int)
 for z,k in enumerate(strata):
  m=d.SDMVSTRA.eq(k).values; pp=sorted(set(d.SDMVPSU[m]))
  assert len(pp)==2,(k,pp)
  ss[m]=np.where(d.SDMVPSU[m]==pp[0],1.,-1.);idx[m]=z
 for signs in H:yield w*(1+.5*ss*signs[idx])
def report(c,d,score,types):
 for lab in types:
  gl='a1c' not in lab
  weight='WTSAF2YR' if gl else ('WTPH2YR' if c=='L' else 'WTMEC2YR')
  dm='DM' in lab or lab.endswith('65')
  allowed=d.DIQ010.eq(2)
  if not dm:allowed=allowed&d.DIQ160.eq(2)
  good=allowed&d.LBXGH.notna()&d[weight].gt(0)
  if gl:good&=d.LBXGLU.notna()
  x=d[good].copy();s=score(x);w=x[weight].to_numpy();y=outcomes(x)[lab]
  base=(x.age.between(35,70)&x.bmi.ge(25)).to_numpy()
  young=x.age.le(59).to_numpy()
  old=x.age.gt(70).to_numpy()
  def res(wt,kind):
   dlt=ids(x,wt,s,base,kind)-base
   u=wt*dlt
   return np.asarray([u@y,u@(y&young),u@(y&old),u@old])*1e5/wt.sum()
  print(c,lab,'n',len(x),'unweighted cases',sum(y),'referral percentage',round(100*(w@base)/w.sum(),5),'cases baseline/100k',round(1e5*(w@(base&y))/w.sum(),3))
  a=list(brr(x,w))
  for kind in ['full','range','byAge']:
   est=res(w,kind);rep=np.array([res(wr,kind) for wr in a]);se=np.sqrt(4*np.mean((rep-est)**2,axis=0));z=t.ppf(.975,len(a)-1)
   print(' ',kind,'net/younger/over70 detections, over70 referrals per 100k',est.round(2).tolist(),
         'netCI',np.round([est[0]-z*se[0],est[0]+z*se[0]],2).tolist(),
         'youngerCI',np.round([est[1]-z*se[1],est[1]+z*se[1]],2).tolist())
if __name__=='__main__':
 d={a:load(a) for a in 'FGHJL'}
 a=pd.concat([d[t] for t in 'FGH'],ignore_index=True)
 cols=['age','bmi','male','smoke']
 m,coef=fit(a,cols); low,coef2=fit(a,cols[:2])
 print('development',len(a),'labeled',a.y.notna().sum(),'slope four',coef,'slope two',coef2)
 for c in 'JL':
  print('four-input')
  report(c,d[c],m,['a1c57','a1c65','eitherPre','bothPre','eitherDM','bothDM'])
  print('two-input')
  report(c,d[c],low,['a1c57','a1c65','eitherPre','bothPre','eitherDM','bothDM'])
