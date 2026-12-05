import re
from glob import glob
import numpy as np
from scipy.signal import find_peaks
from scipy.optimize import minimize_scalar

def header(data,i):
 h={}
 while 1:
  raw=data[i:i+80].decode('ascii')
  i+=80
  key=raw[:8].strip()
  if key=='END':return h,((i+2879)//2880)*2880
  if raw[8:10]=='= ':h[key]=raw[10:].split('/')[0].strip().strip("'").strip()
def fits(path):
 data=open(path,'rb').read(); h,i=header(data,0); assert h['NAXIS']=='0';h,i=header(data,i)
 names,types=[],[]
 for j in range(1,int(h['TFIELDS'])+1):
  names.append(h[f'TTYPE{j}'])
  code=h[f'TFORM{j}']
  types.append({'D':'>f8','E':'>f4','J':'>i4'}[code])
 dtype=np.dtype(list(zip(names,types)))
 assert dtype.itemsize==int(h['NAXIS1'])
 return np.frombuffer(data,dtype=dtype,offset=i,count=int(h['NAXIS2']))
def load(binhr):
 t=[];y=[];err=[];s=[]
 for path in sorted(glob('s*.fits')):
  f=fits(path)
  X,Y,E=[f[k].astype(float) for k in ('TIME','PDCSAP_FLUX','PDCSAP_FLUX_ERR')]
  m=(f['QUALITY']==0)&np.isfinite(X+Y+E)&(E>0)
  X,Y,E=X[m],Y[m],E[m]
  med=np.median(Y); m=np.abs(Y-med)<5*np.std(Y)
  X,Y,E=X[m],Y[m]/med-1,E[m]/med
  if binhr:
   _,ix=np.unique(np.floor(X*24/binhr),return_inverse=True)
   W=np.bincount(ix,1/E**2)
   X=np.bincount(ix,X/E**2)/W;Y=np.bincount(ix,Y/E**2)/W;E=1/np.sqrt(W)
  t.extend(X);y.extend(Y);err.extend(E);s.extend([int(path[1:3])]*len(X))
 return [np.asarray(x) for x in (t,y,err,s)]
def fitter(data, weighted=True, trends=False, mode='shared'):
 t,y,e,s=data
 t0=2450.0
 m=np.unique(s); w=1/e if weighted else np.ones_like(e)
 groups=[np.isin(s,g) for g in ([m] if mode=='shared' else ([m[:2],m[2:]] if mode=='epochs' else [[x] for x in m]))]
 N=[(s==i).astype(float) for i in m]
 if trends:N += [g*(t-np.mean(t[g>0])) for g in N[:]]
 Q=np.linalg.qr(w[:,None]*np.array(N).T)[0]
 z=w*y; rz=z-Q@(Q.T@z)
 def fit(P,ret=False):
  h=2*np.pi*(t-t0)/P
  X=np.array([g*b*w for g in groups for b in (np.sin(h),np.cos(h))]).T
  X-=Q@(Q.T@X)
  co=np.linalg.solve(X.T@X,X.T@rz)
  gain=(X.T@rz)@co
  return (gain,co) if ret else -gain
 return fit
def best(f,lo=4.0,hi=4.9,step=.001,n=4):
 grid=np.arange(lo,hi+step/2,step); v=np.array([f(p) for p in grid])
 ids=find_peaks(-v)[0];ids=sorted(ids,key=lambda i:v[i])[:n]
 return [minimize_scalar(f,method='bounded',bounds=(grid[i]-step,grid[i]+step),options={'xatol':1e-10}) for i in ids]
def desc(co):
 return [(round(float(np.hypot(x,y)*100),5), round(float(np.arctan2(y,x)),4)) for x,y in np.array(co).reshape(-1,2)]
binned=load(.5)
raw=load(None)
print('cadences',[(s,int(sum(raw[-1]==s))) for s in (42,43,70,71)])
for weighted in (False,True):
 f=fitter(binned,weighted)
 r=fitter(raw,weighted)
 peaks=best(f,n=8)
 results=[]
 for p in peaks:
  q=minimize_scalar(r,method='bounded',bounds=(p.x-.0018,p.x+.0018),options={'xatol':1e-10}); results.append((q.x,*r(q.x,True)))
 print('shared',weighted,'peaks',[(round(x,6),round(results[0][1]-v,3),desc(c)) for x,v,c in results])
for sec in (42,43,70,71):
 f=fitter([x[binned[-1]==sec] for x in binned],True)
 r=fitter([x[raw[-1]==sec] for x in raw],True)
 p=best(f,3.7,5.4,n=1)[0].x
 q=minimize_scalar(r,method='bounded',bounds=(p-.03,p+.03),options={'xatol':1e-10})
 print('sector',sec,q.x,r(q.x,True)[0],desc(r(q.x,True)[1]),'at4.399',desc(r(4.399,True)[1]))
for mode in ('shared','epochs','sectors'):
 f=fitter(binned,True,mode=mode)
 print('freedom',mode,[(round(p.x,6),round(-p.fun,3),desc(f(p.x,True)[1])) for p in best(f,n=3)])
