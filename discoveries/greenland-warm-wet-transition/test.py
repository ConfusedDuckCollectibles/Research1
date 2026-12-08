import numpy as np,pandas as pd
from scipy.stats import rankdata,linregress
from nc import NC
import glob
d=pd.read_excel(glob.glob('main_data/*xlsx')[0]); t=d.year.to_numpy(); n=len(t)
s=d.Total_SMB.to_numpy(); w=(d.WWE_positive_SMB+d.WWE_negative_SMB).to_numpy(); z=d.WDE_total_SMB.to_numpy()
g=NC('main_data/fig3_data_wwe.nc'); f=NC('main_data/1.nc')
assert np.array_equal(t,g.get('year')) and np.array_equal(t,f.get('year'))
assert np.allclose(w,g.get('WWE')) and np.allclose(z,g.get('WDE'))
slope=lambda a: linregress(t,a).slope
print('slope total/wet/dry/both removed',*[slope(a) for a in (s,w,z,s-w-z)],'pct',100*slope(w+z)/slope(s))
for a,count in [(w,f.get('annual_WWE')),(z,f.get('annual_WDE'))]:
 print('counts range',count.min(),count.max(),'years zero',t[count==0])
 for c in [1997,2001]:
  k=t<=c
  print('split',c,'season',a[k].mean(),a[~k].mean(),'freq',count[k].mean(),count[~k].mean(),'day',sum(a[k])/sum(count[k]),sum(a[~k])/sum(count[~k]),'trim season',np.median(a[k]),np.median(a[~k]))
 r=rankdata(a); U=np.cumsum(2*r-(n+1)); j=np.argmax(abs(U))
 print('Pettitt:',t[j],np.exp(-6*U[j]**2/(n**3+n*n))*2)
for start,stop in [(1979,2023),(1984,2023),(1979,2018),(1990,2023),(1979,2011),(1979,2023)]:
 k=(t>=start)&(t<=stop)
 if (start,stop)==(1979,2023): print('LOO share', min(linregress(t[np.arange(n)!=i],(w+z)[np.arange(n)!=i]).slope/linregress(t[np.arange(n)!=i],s[np.arange(n)!=i]).slope for i in range(n)),max(linregress(t[np.arange(n)!=i],(w+z)[np.arange(n)!=i]).slope/linregress(t[np.arange(n)!=i],s[np.arange(n)!=i]).slope for i in range(n)))
 print(start,stop, 'ratio',linregress(t[k],(w+z)[k]).slope/linregress(t[k],s[k]).slope)

# Independent covariance formula for the headline share and a two-order
# count/intensity decomposition (a symmetric accounting, not causality).
def cov_slope(a):
 x=t-t.mean()
 return np.dot(x,a)/np.dot(x,x)
for v in (s,w,z,s-w-z):
 np.testing.assert_allclose(cov_slope(v),slope(v),rtol=1e-12)
np.testing.assert_allclose(slope(w+z)/slope(s),0.5898922128861991,rtol=1e-10)
for name,a,count,c in [('wet',w,f.get('annual_WWE'),1997),('dry',z,f.get('annual_WDE'),2001)]:
 early=t<=c; late=~early
 n0,n1=[count[k].mean() for k in (early,late)]
 i0,i1=[a[k].sum()/count[k].sum() for k in (early,late)]
 freq=(n1-n0)*(i0+i1)/2
 intensity=(i1-i0)*(n0+n1)/2
 f0=n1*i0-n0*i0; f1=n1*i1-n0*i1
 i0alt=n0*i1-n0*i0; i1alt=n1*i1-n1*i0
 np.testing.assert_allclose([freq,intensity],[(f0+f1)/2,(i0alt+i1alt)/2],rtol=1e-12)
 np.testing.assert_allclose(freq+intensity,a[late].mean()-a[early].mean(),rtol=1e-12)
 print(name,'symmetric decomposition frequency / intensity',freq,intensity)
