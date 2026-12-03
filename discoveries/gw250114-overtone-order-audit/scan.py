import numpy as np, ctypes as c, csv
from functools import lru_cache
from pathlib import Path
from scipy.linalg import cholesky,cho_solve,toeplitz,solve_triangular
from scipy.interpolate import CubicSpline
from scipy.special import logsumexp, ive
ROOT=Path('ringdown')
GW=ROOT/'GW250114'
TMS=4.9254909476412675e-6
DTS=1/4096
@lru_cache(None)
def hdfread(p,key):
 try:
  import h5py
 except ModuleNotFoundError:
  lib=c.CDLL('libhdf5_serial.so.310')
  hi=c.CDLL('libhdf5_serial_hl.so.310')
  hid=c.c_int64
  lib.H5Fopen.argtypes=[c.c_char_p,c.c_uint,hid];lib.H5Fopen.restype=hid
  lib.H5Fclose.argtypes=[hid]
  hi.H5LTget_dataset_ndims.argtypes=[hid,c.c_char_p,c.POINTER(c.c_int)]
  hi.H5LTget_dataset_info.argtypes=[hid,c.c_char_p,c.POINTER(c.c_uint64),c.POINTER(c.c_int),c.POINTER(c.c_size_t)]
  hi.H5LTread_dataset_double.argtypes=[hid,c.c_char_p,c.POINTER(c.c_double)]
  f=lib.H5Fopen(str(p).encode(),0,0)
  if f<0:raise IOError(p)
  try:
   nm=key.encode(); nd=c.c_int()
   if hi.H5LTget_dataset_ndims(f,nm,c.byref(nd))<0:raise IOError(key)
   dims=(c.c_uint64*nd.value)()
   typ=c.c_int();bt=c.c_size_t()
   if hi.H5LTget_dataset_info(f,nm,dims,c.byref(typ),c.byref(bt))<0:raise IOError(key)
   a=np.empty(tuple(dims),dtype='float64')
   if hi.H5LTread_dataset_double(f,nm,a.ctypes.data_as(c.POINTER(c.c_double)))<0:raise IOError(key)
   return a
  finally:lib.H5Fclose(f)
 else:
  with h5py.File(p) as f:return f[key][:]
def inputdata(d,t):
 with np.load(GW/f'analysis_data/data/{t}M/strain_{d}_4kHz_0.6s.npz') as a:
  time=a['time']-float(a['start_time'])
  y=a['strain']*1e21
 assert len(y)==2458 and np.max(abs(np.diff(time)-DTS))<0.0000004
 return time,y
@lru_cache(None)
def prep(d,prefix=400):
 p=GW/f'acf/data/acf{d}_4kHz_20-1830Hz.h5'
 fullacf=hdfread(p,'acf/values')
 times=hdfread(p,'acf/index')
 assert len(fullacf)>2458 and abs(np.median(np.diff(times))-DTS)<1e-9
 A=toeplitz(fullacf[:2458]*1e42); L=cholesky(A,lower=True)
 y0=cho_solve((L,True),np.eye(2458,prefix))
 return A,L,y0[:prefix]
def getqnm(m,n):
 raw=np.loadtxt(ROOT/f'utils/KerrQNMEFs-2/l2/s-2l2m2n{n}.dat',delimiter=',',usecols=(0,1,2))
 p=np.argsort(raw[:,0]);raw=raw[p];_,j=np.unique(raw[:,0],return_index=True);raw=raw[j]
 return CubicSpline(raw[:,0],raw[:,1:]/(2*TMS),axis=0)
Q=[getqnm(2,i) for i in range(3)]
def model(t,M,a):
 freq=np.array([q(a)/M for q in Q])
 return np.column_stack([np.exp(t*di)*op(t*re) for re,di in freq for op in (np.cos,np.sin)])
orders={"0":[0],"01":[0,1],"02":[0,2],"012":[0,1,2],"021":[0,2,1]}
def qstats(A,b,key):
 i=[2*k+j for k in orders[key] for j in range(2)]
 LA=cholesky(A[np.ix_(i,i)],lower=True)
 l=solve_triangular(LA,b[i],lower=True)
 return np.sum(l.reshape(-1,2)**2,axis=1)
def subsp(A):
 # Canonical correlations of the 221 and 222 residual subspaces after projecting out 220.
 R=A[2:,2:]-A[2:,:2]@np.linalg.solve(A[:2,:2],A[:2,2:])
 C=solve_triangular(cholesky(R[:2,:2],lower=True),R[:2,2:],lower=True)
 C=solve_triangular(cholesky(R[2:,2:],lower=True),C.T,lower=True).T
 return np.linalg.svd(C,compute_uv=False)
def mats(d,ds,M,a,prefix=400):
 A,L,P = prep(d,prefix)
 ts,y=inputdata(d,ds)
 h=model(ts[:prefix],M,a)
 p=cho_solve((L,True),y)
 return h.T@P@h,h.T@p[:prefix]
def independent(d,dt,M,a):
 A,L,P=prep(d)
 ts,y=inputdata(d,dt);X=model(ts,M,a)
 Xw=solve_triangular(L,X,lower=True);yw=solve_triangular(L,y,lower=True)
 comp={}
 for k,order in orders.items():
  ids=[2*i+j for i in order for j in range(2)]
  r,_,_,_=np.linalg.lstsq(Xw[:,ids],yw,rcond=None)
  comp[k]=np.sum((Xw[:,ids]@r)**2)
 return comp
def summarize(d,dts,Mass,spin,pr=False):
 A,b=mats(d,dts,Mass,spin)
 z={k:qstats(A,b,k) for k in orders};r=subsp(A)
 if pr:
  ref=independent(d,dts,Mass,spin)
  assert all(abs(np.sum(z[k])-ref[k])<2e-6 for k in z),(z,ref)
 return z,r
def ivlog(s):
 # same integral as the paper's D=4 uniform orthonormal amplitude prior, up to a shared constant
 return s/2+np.log(ive(0,s/4)-ive(1,s/4))
def grid(dts,broad=False):
 mgrid=np.arange(40,100.001,1.0) if broad else np.arange(65.5,70.501,.125)
 agrid=np.arange(.005,.991,.016) if broad else np.arange(.64,.721,.002)
 M,A=np.meshgrid(mgrid,agrid,indexing='ij')
 points=np.c_[M.ravel(),A.ravel()]
 per={}; prefix=400
 for d in ('H1','L1'):
  _,L,P=prep(d,prefix);ts,y=inputdata(d,dts)
  yc=cho_solve((L,True),y)[:prefix]
  freq=np.array([q(points[:,1])/points[:,0,None] for q in Q]).transpose(1,0,2)
  arg=ts[:prefix][None,None,:]*freq[:,:,0,None]; w=np.exp(ts[:prefix][None,None,:]*freq[:,:,1,None])
  h=np.stack([w*np.cos(arg),w*np.sin(arg)],axis=-2).reshape(len(points),6,prefix).transpose(0,2,1)
  G=np.einsum('ij,kjl->kil',P,h,optimize=True)
  NN=np.einsum('kil,kij->klj',h,G,optimize=True); bb=np.einsum('kil,i->kl',h,yc,optimize=True)
  per[d]={k:np.array([qstats(x,b,k) for x,b in zip(NN,bb)]) for k in orders}
 z={k:per['H1'][k]+per['L1'][k] for k in orders}
 if broad:
  w=np.zeros(len(points))
 else:
  w=-.5*((points[:,0]-68.1)/.85)**2-.5*((points[:,1]-.68)/.01)**2 # illustrative independent IMR center/quoted widths
 outs={}
 for k in orders:
  sk=z[k].sum(axis=1)
  i=np.argmax(sk)
  outs[k]={'max':sk[i],'M':points[i,0],'chi':points[i,1],
      'iv':logsumexp(w+ivlog(z[k]).sum(axis=1))-logsumexp(w),
      'gauss8':logsumexp(w+.5*(64/65)*sk)-logsumexp(w)}
 print('grid',dts,'broad',broad,'same-dimension 01 vs 02',
   'profile network 2logL',outs['01']['max']-outs['02']['max'],'log ratio equal radial',outs['01']['iv']-outs['02']['iv'],
   'log ratio same Gaussian predictive amplitude prior',outs['01']['gauss8']-outs['02']['gauss8'],outs,flush=True)
 return z,w
def main():
 with open('scan.csv','w') as fout:
  w=csv.writer(fout)
  w.writerow(['delay_M','detector','221_first_delta2lnL','222_first_delta2lnL','221_last_delta2lnL','222_last_delta2lnL','max_L_01_vs_02','correlation_high','correlation_low'])
  for dt in range(21):
   ss=[]
   for d in ('H1','L1'):
    z,r=summarize(d,dt,68.1,.68,pr=dt in {0,6,10,20})
    v=np.array([z['01'][1],z['02'][1],z['021'][2],z['012'][2],z['01'].sum()-z['02'].sum()])
    assert abs(z['012'].sum()-z['021'].sum())<1e-9
    assert np.allclose(z['01'],z['012'][:2]) and np.allclose(z['02'],z['021'][:2])
    w.writerow([dt,d,*v,*r]);ss.append(v)
   if dt==6: assert np.allclose(np.sum(ss,axis=0),[68.71569037,66.10539846,4.65576815,2.04547624,2.61029191],atol=2e-6)
   w.writerow([dt,'network',*np.sum(ss,axis=0),'',''])
   print('delay',dt,'network',np.sum(ss,axis=0),flush=True)
 for dt in [0,3,6,10,15]:
  for broad in (False,True):grid(dt,broad)
if __name__=='__main__':main()
