import csv
import numpy as np
from fetch import YEARS
R=list(csv.DictReader(open('events.csv')))
S=np.zeros((2,2,10,12,3))
N=np.zeros(S.shape[:-1],int)
for r in R:
 h,y,m=map(int,(r['hemi'],r['yr'],r['month']))
 e,yi=divmod(YEARS.index(y),10)
 S[e,h,yi,m-1]+=np.nan_to_num([float(r['d'+str(d)]) for d in (3,7,14)])
 N[e,h,yi,m-1]+=1
eligible=N.sum(axis=2)>=10
for e in (0,1):
 for h in (0,1):
  orig=np.loadtxt(f'fig4/L{h}_Y{e}_bars.csv',delimiter=',')
  rep=np.where(eligible[e,h,:,None], S[e,h].sum(axis=0), np.nan)
  np.testing.assert_allclose(rep,orig,atol=4e-8)
s=(S*eligible[:,:,None,:,None]).sum(axis=(1,3))
n=(N*eligible[:,:,None,:]).sum(axis=(1,3))
np.set_printoptions(precision=6,suppress=True)
print('Totals across years, days 3/7/14:',s.sum(axis=1))
print('Annual counts and totals (day 14):')
print(np.stack([n,s[:,:,2]],axis=-1))
print('Storm counts:',n.sum(axis=1))
tot=(S.sum(axis=2)*eligible[...,None])[...,2]
ns=N.sum(axis=2)*eligible
# Counterfactual description: earlier mean per storm by month and hemisphere, weighted with later counts.
assert np.array_equal(eligible[0],eligible[1])
earlier_mean=np.divide(tot[0],ns[0],where=ns[0]>0,out=np.zeros_like(tot[0]))
later_mean=np.divide(tot[1],ns[1],where=ns[1]>0,out=np.zeros_like(tot[1]))
print('Count/composition then within-stratum:', np.sum((ns[1]-ns[0])*earlier_mean),np.sum(ns[1]*(later_mean-earlier_mean)))
print('Within stratum then composition:',np.sum(ns[0]*(later_mean-earlier_mean)),np.sum((ns[1]-ns[0])*later_mean))
d=s[:,:,2]
print('Year-cluster leave one year from each decade: min/max delta', ((d[1].sum()-d[1][:,None])-(d[0].sum()-d[0][None,:])).min()/9,((d[1].sum()-d[1][:,None])-(d[0].sum()-d[0][None,:])).max()/9)
rng=np.random.default_rng(53418)
# Fixed original month-eligibility mask. Resample entire calendar years together across hemispheres.
for block in (1,2,3):
 pick=(rng.integers(0,10,size=(2,100000,(10+block-1)//block,1))+np.arange(block))%10
 pick=pick.reshape(2,100000,-1)[:,:,:10]
 reps=np.stack([d[e,pick[e]].mean(axis=-1) for e in [0,1]])
 diff=reps[1]-reps[0]
 print('Year bootstrap block',block,'earlier, later, delta:',*[np.quantile(x,[.025,.975]) for x in (*reps,diff)],'negative delta share',np.mean(diff<=0))

# Dependence on the initial date used to zero the storm residual.
paired=np.zeros((2,10,2))
paired_count=np.zeros(2,dtype=int)
for r in R:
 h,y,m=map(int,(r['hemi'],r['yr'],r['month']))
 e,yi=divmod(YEARS.index(y),10)
 a,b=float(r['d0']),float(r['d14'])
 if eligible[e,h,m-1] and np.isfinite(a) and np.isfinite(b):
  paired[e,yi]+=(a,b-a)
  paired_count[e]+=1
print('Paired day −7 to 0 and day 0 to 14, decade sums:',paired.sum(axis=1))
print('Finite paired events:',paired_count)
for k in (0,1):
 vals=paired[:,:,k]
 draws=np.stack([vals[e,pick[e]].mean(axis=-1) for e in (0,1)])
 print('Circular 3-year bootstrap, earlier, later, delta:',*[np.quantile(x,[.025,.975]) for x in (*draws,draws[1]-draws[0])])
