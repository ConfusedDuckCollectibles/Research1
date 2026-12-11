import numpy as np,pandas as pd
from audit import load,fit,ids,choose,brr,outcomes
from scipy.stats import t
from functools import partial
def choose_alt(s,w,q):
 # Independently check proportional referral with descending stable sorting
 # and accumulation across equal-score blocks.
 order=np.argsort(-s,kind='stable'); ans=np.zeros(len(w));cons=0.
 for i in range(len(order)):
  if i and s[order[i]]==s[order[i-1]]:continue
  j=i+1
  while j<len(order) and s[order[j]]==s[order[i]]:j+=1
  block=order[i:j]
  sw=sum(w[block])
  prob=min(1.,max(0.,(q-cons)/sw))
  ans[block]=prob;cons+=sw
  if cons>=q:break
 return ans
a=pd.concat([load(c) for c in 'FGH'],ignore_index=True);m=fit(a,['age','bmi','male','smoke'])[0]
u=fit(a,['age','bmi'])[0]
a=a.copy();a['ypre']=np.where(a.DIQ010.eq(2)&a.DIQ160.eq(2)&a.LBXGH.notna(),a.LBXGH.ge(5.7).astype(float),np.nan)
pre=fit(a,['age','bmi','male','smoke'],'ypre')[0]
med=float(np.nanmedian(a.bmi))
FMT=lambda z:np.round(z,2)
for c in 'JL':
 d=load(c)
 for endpoint in ('a1c57','a1c65','bothDM'):
  weight='WTSAF2YR' if endpoint=='bothDM' else ('WTPH2YR' if c=='L' else 'WTMEC2YR')
  good=d.DIQ010.eq(2)&d.LBXGH.notna()&d[weight].gt(0)
  if endpoint=='a1c57':good&=d.DIQ160.eq(2)
  if endpoint=='bothDM':good&=d.LBXGLU.notna()
  d0=d[good].copy();w=d0[weight].to_numpy();Y=outcomes(d0)[endpoint]
  ag=d0.age.to_numpy();bl=d0.bmi.to_numpy()
  S=m(d0);S2=u(d0);P=pre(d0)
  band=(ag>=35)&(ag<=70); old=ag>70; young=ag<60
  for impute in [False,True]:
   b=band&(np.where(np.isnan(bl),med,bl)>=25 if impute else (bl>=25))
   names=('full','range','byAge','ageOnly','preserveU60','allowOld','ageBMI','targetTrained')
   def policies(w):
    def choose_(s,y=b):return choose(s,w,float(w@b))
    Q=float(w@b)
    full=choose_(S)
    if np.array_equal(w,d0[weight].to_numpy()):
     assert np.max(np.abs(full-choose_alt(S,w,Q)))<1e-9
    r=ids(d0,w,S,b,'range')
    age=ids(d0,w,S,b,'byAge')
    O=np.zeros(len(b));O[young]=b[young]
    O[~young]=choose(S[~young],w[~young],float(w[~young]@b[~young]))
    # Only change eligibility by adding as many >70 as full model; keep original
    # eligibility for all retained people and drop its lowest scores to compensate.
    oldmask=old & (full>0)
    L=np.zeros(len(b));L[oldmask]=full[oldmask]
    L[b]=choose(S[b],w[b],Q-float(w@L))
    allp=[full,r,age,choose_(ag),O,L,choose_(S2),choose_(P)]
    assert all(abs(w@x-Q)<1e-4 for x in allp)
    return np.array(allp)
   def metr(w):
    p=policies(w)
    dlt=(p-b)*w
    net=dlt@Y*1e5/w.sum()
    return np.column_stack([net,dlt@(Y&young)*1e5/w.sum(),dlt@(Y&old)*1e5/w.sum(),
     (net[0]-net)*np.ones(len(net))])
   point=metr(w);rep=np.array([metr(v) for v in brr(d0,w)])
   sd=np.sqrt(4*np.mean((rep-point)**2,axis=0));crit=t.ppf(.975,rep.shape[0]-1)
   print(c,endpoint,'medianBaseline',impute,'n',len(d0),'capacity',round(100*(w@b)/w.sum(),5))
   for i,k in enumerate(names):
    v=point[i];e=sd[i]
    print(k,FMT(v).tolist(),'netCI',FMT([v[0]-crit*e[0],v[0]+crit*e[0]]).tolist(),'removedGainCI',
      FMT([v[3]-crit*e[3],v[3]+crit*e[3]]).tolist())
