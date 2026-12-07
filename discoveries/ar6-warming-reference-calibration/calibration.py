from decode import read
from glob import glob
from openpyxl import load_workbook
import numpy as np
def table(path):
 with open(path,'rb') as f:
    w=load_workbook(f,read_only=True,data_only=True)
    return list(w.active.values)[1:]
def data(v):
 a=v.state[1]['_data']
 return a if isinstance(a,np.ndarray) else a.state[1]['array']['data']
def load():
 d=read(glob('1.0_IPM_Prior*.pkl')[0]).state[1]['_variables']
 v=lambda k:data(d[k])
 labels=list(v('region'))
 scr=['Region','Regions within Continent','Continent','LSAT','Region + LSAT','Continent + LSAT','Raw prior']
 assert list(v('scheme'))==['single_region','region_within_continent','continent_mean','global_mean','global_region','global_continent']
 estim=np.concatenate([v('post_all_schemes'),v('prior_all_schemes').mean(axis=0,keepdims=True)],axis=0)[:,:,:,0,:]
 pmean=v('pseudo_warming')
 model=v('model_name')
 a=read(glob('0.5.pseudo*.pkl')[0]).state[1]
 c=lambda k:data(a['_coords'][k])
 order={k:i for i,k in enumerate(c('model_run'))}
 rorder={k:i for i,k in enumerate(c('abbrevs'))}
 years=c('year')
 series=data(a['_variable']).transpose(0,2,1)[np.array([order[k] for k in v('pseudo')])][:,[rorder[k] for k in labels],:]
 raw=series[:,:,years>=2016].mean(axis=-1)-series[:,:,years<=1900].mean(axis=-1)
 groups=[np.where(model==m)[0] for m in sorted(set(model))]
 assert len(groups)==15 and all(len(g)==3 for g in groups)
 return estim,pmean,raw,groups,scr,labels
def refs(a,groups):
 a3=np.array([a[g].mean(axis=0) for g in groups])
 out=np.zeros_like(a)
 for i,g in enumerate(groups):out[g]=a3[i]
 return out,1.5*out-.5*a
def analyze():
 e,p,raw,groups,scr,labels=load()
 m,l,u=e.transpose(3,0,1,2)
 base,peers=refs(p,groups)
 base2,peers2=refs(raw,groups)
 rs={ (a[1],a[2],a[5]):float(a[6]) for a in table('M7.xlsx')}
 target=np.array([[rs[s,r,'Confidence ratio'] for r in labels] for s in scr])
 for x,tag in [(base,'archived-including test member'),(base2,'unmasked-including test member'),(peers,'archived-siblings only'),(peers2,'unmasked-siblings only')]:
  score=1/np.sqrt(np.mean(((m-x)/x)**2,axis=1))
  print(tag, 'score mean by scheme',np.round(score.mean(axis=1),4),'largest diff from figure',abs(score-target).max())
  print('winner counts:',dict(zip(scr,np.bincount(score.argmax(axis=0),minlength=7))))
  print('Region + LSAT second-place regions:',sum(score.argsort(axis=0)[-2]==4))
 for x,tag in [(base,'same three'),(peers,'other two')]:
  z=abs(m-x)/(u-m)
  ct=(z<=1.31).mean(axis=1)*100
  pub=np.array([[rs[s,r,'Coverage rate after adjustment'] for r in labels] for s in scr])
  print(tag,'max fig4 coverage discrepancy',abs(ct-pub).max())
  print(tag,'coverage',ct.mean(axis=1),'global_region range',ct[4].min(),ct[4].max(),sum(ct[4]<89.99999))
  z=z[4]
  fold_coverage=[]; folds=[]
  for g in groups:
   train=np.delete(z,g,axis=0).ravel()
   k=np.sort(train)[int(np.ceil(len(train)*.9))-1]
   folds.append(k);fold_coverage.append((z[g]<=k))
  print(tag,'pooled .90 scale',np.sort(z.ravel())[int(np.ceil(z.size*.9))-1],
        'LOMO scales',min(folds),max(folds),'LOMO coverage',np.mean(fold_coverage)*100)
  print(tag,'whole model coverage at 1.31:',np.round([100*np.mean(z[g]<=1.31) for g in groups],2))
if __name__=='__main__':analyze()

def companion_analysis():
 e,p,raw,g,scr,labels=load()
 np.testing.assert_allclose(p,raw,rtol=0,atol=1e-12)
 m=e[:,:,:,0]; w=e[:,:,:,2]-m
 ref,peer=refs(raw,g)
 inside=(abs(m-ref)<=1.31*w)
 inside_peer=(abs(m-peer)<=1.31*w)
 # Products of residuals against two separately realized, unused siblings.
 model_score=[]
 for rows in g:
  values=[]
  for j in rows:
   left,right=rows[rows!=j]
   values.append((m[:,j]-raw[left])*(m[:,j]-raw[right]))
  model_score.append(np.mean(values,axis=0))
 scores=np.array(model_score)
 pooled=scores.mean(axis=(0,2))
 print('Two-sibling cross-product RMS in degC:',np.round(np.sqrt(pooled),5))
 print('Rank-first region counts for cross-product loss:',np.bincount(scores.mean(axis=0).argmin(axis=0),minlength=7))
 rng=np.random.default_rng(981632)
 draw=rng.integers(0,len(g),size=(50000,len(g)))
 boot=scores.mean(axis=-1)[draw].mean(axis=1)
 for i in range(7):
   if i==4:continue
   print('Region + LSAT minus',scr[i], 'paired loss and 95% block interval:',
         np.round([pooled[4]-pooled[i],*np.quantile(boot[:,4]-boot[:,i],[.025,.975])],5))
 diff=np.array([(inside_peer[4,rows].mean()-inside[4,rows].mean())*100 for rows in g])
 print('Sibling-reference coverage difference, paired block interval:',diff.mean(),
       np.quantile(diff[draw].mean(axis=1),[.025,.975]))
 for code in ('CNA','ESB','EAS','NCA','NEU','RFE','MED','GIC'):
  i=labels.index(code);print(code,'counts out of 45:',inside[4,:,i].sum(),inside_peer[4,:,i].sum())
 for panel in 'ab':
  rows=[a for a in table('M13.xlsx') if a[0]==panel and a[3]!='LSAT']
  print('Remaining warming panel',panel,'central range:',min(a[5] for a in rows),max(a[5] for a in rows))
  print('Regions with a positive lower bound:',sum(a[6]>0 for a in rows))
  print('Regions whose full interval lies within each tolerance:',
        {x:sum(a[6]>-x and a[7]<x for a in rows) for x in (.1,.2,.25,.3,.5,1.)})
if __name__=='__main__':companion_analysis()
