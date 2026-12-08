import numpy as np,csv,sys
from itertools import product
def imbie(name):
 rows=list(csv.DictReader(l for l in open(name+'.csv')if not l.startswith('#')))
 return {tuple(map(int,r['Date'].split('-')[:2])):[-float(r[f'Cumulative {v} (mm)'])for v in ['mass balance anomaly','surface mass balance anomaly','dynamics mass balance anomaly']]for r in rows}
def noaa():
 a=list(csv.DictReader(l for l in open('noaa.csv')if not l.startswith('#')))
 t=[];y=[]
 for row in a:
  v=[float(x) for k,x in row.items() if k!='year' and x and np.isfinite(float(x))]
  if v:t.append(float(row['year']));y.append(np.mean(v))
 return t,y
regions=['greenland','antarctica']
I={n:imbie(n) for n in regions}
T=list(product(range(1993,2024),range(1,13)))
t=np.array([y+(m-.5)/12 for y,m in T])
Y={}
Y['CU']=np.interp(t,*np.loadtxt('cu.txt').T)
Y['NOAA']=np.interp(t,*noaa())
for k,f in I.items():
 for i,label in enumerate(['','_SMB','_DYN']):Y[k+label]=np.array([f[v][i] for v in T])
for label in ['','_SMB','_DYN']: Y['polar'+label]=Y['greenland'+label]+Y['antarctica'+label]
Y['CU_res']=Y['CU']-Y['polar'];Y['NOAA_res']=Y['NOAA']-Y['polar']
def X(t,mode,yr=2012):
 x=t-yr
 return np.c_[np.ones(len(t)), x, np.maximum(x,0) if mode=='h' else x*x/2]
def lm(A,Y):return np.linalg.lstsq(A,Y,rcond=None)[0]
def fit(mode,y,k=2012,xt=t):
 a=X(xt,mode,k); b=lm(a,y); e=y-a@b
 return b,np.sqrt(np.mean(e**2)),e
M=['CU','NOAA','polar','greenland','antarctica','polar_SMB','polar_DYN','CU_res','NOAA_res']
