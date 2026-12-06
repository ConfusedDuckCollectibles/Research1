"""Original Pettitt replay via independent cross-segment and rank computations."""
from pathlib import Path
import csv
import math
import numpy as np
from scipy.stats import rankdata
def compare(a,b):return int(a>b)-int(a<b)
def direct(x):
 n=len(x)
 return [sum(compare(a,b) for a in x[:k] for b in x[k:]) for k in range(1,n+1)]
def rank(x):
 n=len(x)
 return (2*rankdata(x)-(n+1)).cumsum()
def pettitt(x):
 U=rank(x)
 assert U[-1]==0
 return int(abs(U).argmax()),float(max(abs(U)))
def display(x,dates):
 j,K=pettitt(x);n=len(x)
 return dates[j],dates[j+1],K,min(1,2*math.exp(-6*K*K/(n**3+n**2)))
def monthseq(year,n):return [f'{year+i//12}-{i%12+1:02}' for i in range(n)]
def rolling(x):
 return np.array([np.mean(x[max(0,i-6):i+6]) for i in range(len(x))])
def nsidc():
 ds={}
 for f in sorted(Path('nsidc').glob('*.csv')):
  for row in csv.DictReader(f.open(),skipinitialspace=True):
   ds[(int(row['year']),int(row['mo']))]=float(row['area'])
 assert len([k for k in ds if 1994<=k[0]<=2023])==360
 for y in [1994,2004]:
  data=np.array([[ds[(yr,m)] for m in range(1,13)] for yr in range(y,2024)])
  assert data.min()>0
  an=(data-data.mean(axis=0)).ravel()
  r=rolling(an)
  n=len(r);dates=monthseq(y,n)
  assert np.array_equal(rank(r),direct(r.tolist()))
  print('NSIDC area',y,'to 2023', 'monthly',display(an,dates),'smoothed',display(r,dates),
   'annual',display(an.reshape(-1,12).mean(1),list(range(y,2024))),flush=True)
  rng=np.random.default_rng(4242)
  # Sensitivity only: null that calendar-aligned multi-year blocks of
  # unsmoothed deseasonalized anomalies are exchangeable. Re-smooth each synthetic record.
  mr=pettitt(r)[1]
  for sz in [1,2,3,5]:
   blocks=[an[i:i+12*sz] for i in range(0,n,12*sz)]
   B=5000
   hits=0
   for i in range(B):
    z=rolling(np.concatenate([blocks[i] for i in rng.permutation(len(blocks))]))
    hits+=pettitt(z)[1]>=mr
   print('  aligned block years',sz,'exceedance',f'{(1+hits)/(1+B):.4f}',flush=True)
if __name__=='__main__':
 assert direct([1,2,3,4])==[-3,-4,-3,0]
 assert list(rank([1,2,3,4]))==direct([1,2,3,4])
 nsidc()
