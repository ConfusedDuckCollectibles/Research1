"""Sensitivity of reported Greenland surface mass balance trends (plot datasets)."""
from pathlib import Path
from openpyxl import load_workbook
import numpy as np
from ncmini import Dataset
w=load_workbook(next(Path('main_data').glob('*.xlsx')),data_only=True,read_only=True).active
x=np.array([r[:5] for r in list(w.values)[1:]],float)
yr,plus,minus,dry,total=x.T
wet=plus+minus; ext=wet+dry
t=yr-2001
def sl(q,u=None):
 if u is None:u=np.ones(len(t),bool)
 a=t[u]-t[u].mean();return np.dot(a,q[u])/np.dot(a,a)
def frac(u):
 return sl(ext,u)/sl(total,u)
f=Dataset('main_data/2.nc');g=Dataset('main_data/fig3_data_wwe.nc')
assert np.array_equal(yr,f['years']) and np.array_equal(yr,g['year'])
assert max(abs(f['wwe_pos']-plus))<1e-6 and max(abs(f['wwe_neg']-minus))<1e-6
assert max(abs(f['wde_sum']-dry))<1e-6 and max(abs(g['WWE']-wet))<1e-6 and max(abs(g['WDE']-dry))<1e-6
print('released SMB period',yr[0],yr[-1])
print('OLS annual slopes total / wet / dry / residual / share',*[round(z,5) for z in [sl(total),sl(wet),sl(dry),sl(total-ext),frac(None)]])
print('regression identity',sl(total)-sl(total-ext)-sl(ext))
assert np.isclose(sl(total)-sl(total-ext),sl(ext))
print('selected raw labels',[(int(y),round(wet[yr==y][0],3),round(dry[yr==y][0],3)) for y in [1997,2001,2012,2019,2023]])
# No single year deletion chooses split or changes event labels.
loo=np.array([frac(yr!=y) for y in yr])
print('leave-one min/max shares',loo.min(),loo.max())
for start,end,ex in [(1979,2023,[]),(1979,2023,[2012,2019]),(1979,2018,[]),(1979,2011,[]),(1990,2023,[]),(1999,2023,[]),(2004,2023,[])]:
 u=(yr>=start)&(yr<=end)&~np.isin(yr,ex)
 print('window',start,end,ex,round(sl(total,u),4),round(sl(ext,u),4),round(frac(u),4))
print('fixed split wet pre/post',[(k,round(wet[yr<=k].mean(),3),round(wet[yr>k].mean(),3)) for k in (1995,1997,1999,2001,2003)])
steps=np.arange(1988,2014)
T=np.column_stack((np.ones(len(yr)),t))
S=(yr[:,None]>steps).astype(float)
Q=T@np.linalg.pinv(T)
r0=wet-Q@wet
Sr=S-Q@S
norm=(Sr*Sr).sum(0)
gain=(r0@Sr)**2/norm; j=gain.argmax()
print('linear+step best split',steps[j], 'SSE linear',r0@r0,'SSE linear/step',(r0@r0)-gain[j])
# Null-model circular moving-block residual bootstrap on the fixed yearly time
# grid, re-selecting the best date in every replicate. Sensitivity, not a
# calibrated result under arbitrary dependence or future conditions.
for B in (1,3,5,8):
 rng=np.random.default_rng(20474+B)
 idx=(rng.integers(len(yr),size=(12000,(len(yr)+B-1)//B))[:,:,None]+np.arange(B)[None,None,:])%len(yr)
 b=r0[idx.reshape(12000,-1)[:,:len(yr)]]
 br=b-b@Q.T
 v=((br@Sr)**2/norm).max(1)
 print('linear-null max step bootstrap block',B,round((1+sum(v>=gain[j]))/(len(v)+1),5))
# Contiguous holdout: compare a linear trend to a linear+adaptively fitted
# break. Pick breakpoint only on training data; reject splits with <8
# training points per regime.
sse=[0.,0.]
for lo_ in range(0,len(yr),5):
 valid=np.arange(lo_,min(len(yr),lo_+5))
 mask=~np.isin(np.arange(len(yr)),valid)
 def fit(X):
    b=np.linalg.lstsq(X[mask],wet[mask],rcond=None)[0]
    return np.sum((wet[mask]-X[mask]@b)**2),np.sum((wet[valid]-X[valid]@b)**2)
 sse[0]+=fit(T)[1]
 cand=[fit(np.column_stack((T,c))) for c in S.T if 8<=sum(c[mask])<=mask.sum()-8]
 sse[1]+=min(cand,key=lambda pair:pair[0])[1]
print('holdout SSE no break / screened break',*sse)
# Pettitt-style rank sum: compare early/late observations without a trend.
# Also show what happens when comparing residual ranks instead; the
# asymptotic Pettitt p-value is only for the raw constant-level null.
from scipy.stats import rankdata
def pettitt(v):
 n=len(v); ranks=rankdata(v)
 U=2*np.cumsum(ranks)[:-1]-np.arange(1,n)*(n+1)
 j=np.argmax(abs(U))
 return int(yr[j]),float(U[j]),min(1.,2*np.exp(-6*float(U[j])**2/(n*n*(n+1))))
print('Pettitt raw date/distance/approx iid p:',pettitt(wet))
print('Pettitt after linear detrend date/distance (no p):',pettitt(r0)[:2])
# Independent split prediction check with a continuous hinge instead of jump.
hinges=np.maximum(yr[:,None]-steps,0.)
sse_h=0.
for lo_ in range(0,len(yr),5):
 valid=np.arange(lo_,min(len(yr),lo_+5))
 mask=~np.isin(np.arange(len(yr)),valid)
 cand=[fit(np.column_stack((T,c))) for c in hinges.T if 8<=sum(c[mask]>0)<=mask.sum()-8]
 sse_h+=min(cand,key=lambda pair:pair[0])[1]
print('holdout SSE screened continuous hinge',sse_h)
