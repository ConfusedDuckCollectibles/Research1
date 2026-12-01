"""Replay the published scores and self-normalized covariance correction, with time windows.
Only original Zenodo data are read; author Python modules never execute.
"""
import argparse, json, numpy as np, h5py, tomllib
from pathlib import Path
ap=argparse.ArgumentParser()
ap.add_argument("model",choices=["yes","no"])
ap.add_argument("hdf")
ap.add_argument("--stride",type=int,default=10)
ap.add_argument("--config",required=True)
ap.add_argument("--out",required=True)
args=ap.parse_args()
cfg=tomllib.loads(Path(args.config).read_text())
names=['C20g','C22g','k2_real','k2_imag']
params=cfg['measurement_uncertainties']; mean=np.array([cfg['measurements'][x] for x in names])
stdev=np.array([params[x+'_std'] for x in names])
original=np.eye(4); corrected=np.eye(4)
for i,j,name in [(0,1,'R_C20g_C22g'),(0,2,'R_k2_real_C20g'),(1,2,'R_k2_real_C22g')]:
 r=params[name];corrected[i,j]=corrected[j,i]=r
 original[i,j]=original[j,i]=r*(stdev[0]*stdev[1])**2/(stdev[i]*stdev[j])
# Published Table 1 rounded values, C20 = -J2.
table=np.eye(4)
for i,j,r in [(0,1,-.0026),(0,2,-.0291),(1,2,.5120)]:table[i,j]=table[j,i]=r
mi=[np.linalg.inv(x) for x in (original,corrected,table)]
def quad(z,M):return np.einsum('ni,ij,nj->n',z,M,z, optimize=False)
radius=cfg['truth']['Rref']
j=6 if args.model=='yes' else 4
nh=cfg['model_ranges']['nh2']
with h5py.File(args.hdf,'r',rdcc_nbytes=128*1024*1024) as f:
 g=f['mcmc'];end=int(g.attrs['iteration']); nw=g['chain'].shape[1]
 assert end==50000 and nw==700 and 0<args.stride<=64 and 1000%args.stride==0
 # Separate input and output times; stride sample all 700 walkers.
 data=np.empty(((end-1)//args.stride+1,nw,8),dtype=np.float64)
 worst=total=err2=maxcheck=nonfinite=0
 for lo in range(0,end,512):
  hi=min(lo+512,end)
  b=g['blobs'][lo:hi]; c=g['chain'][lo:hi,:,:j+2]; stored=g['log_prob'][lo:hi]
  inds=np.arange((lo+args.stride-1)//args.stride*args.stride,hi,args.stride)
  off=inds-lo
  b,c,stored=b[off],c[off],stored[off]
  v20,v22=c[:,:,j],c[:,:,j+1]
  pred=np.stack([b['C20g_h']+v20,b['C22g_h']+v22,b['k2_real'],b['k2_imag']],axis=-1)
  z=((pred-mean)/stdev).reshape(-1,4)
  qold,qnew,qt=[quad(z,M).reshape(stored.shape) for M in mi]
  prior= -.5*((v20/(nh*np.sqrt(5)))**2+(v22/(nh/(2*np.sqrt(.6))))**2)
  valid=np.isfinite(stored)&np.isfinite(qold)&np.isfinite(prior)
  nonfinite+=int((~valid).sum());err=stored[valid]-(prior-.5*qold)[valid]
  if err.size:worst=max(worst,abs(err).max());err2+=err@err;total+=err.size
  # Separate algebraic backend for sparse rows: solve Cholesky instead of inverse form.
  for a,v in enumerate((original,corrected,table)):
   w=np.linalg.solve(np.linalg.cholesky(v),z[::29].T)
   delta=np.sum(w*w,axis=0)-[qold,qnew,qt][a].reshape(-1)[::29]
   if np.isfinite(delta).any():maxcheck=max(maxcheck,float(np.nanmax(np.abs(delta[np.isfinite(delta)]))))
  data[inds//args.stride]=np.stack([np.where(valid,-.5*(qnew-qold),np.nan),np.where(valid,-.5*(qt-qold),np.nan),(radius-c[:,:,0])/1000,(c[:,:,0]-c[:,:,1])/1000,b['gamma_lin'],b['S22_lib_ampl'],b['k2_real'],b['k2_imag']],axis=-1)
  if lo%8192==0:print('read iteration',lo,flush=True)
assert total and worst<1e-9 and nonfinite==0 and maxcheck<1e-9,(total,worst,nonfinite,maxcheck)
probs=[.00135,.01,.05,.5,.95,.99,.99865]
def qtile(a,wt):
 o=np.argsort(a,kind='stable');a=a[o];cw=np.cumsum(wt[o]);return [float(a[np.searchsorted(cw,cw[-1]*p)]) for p in probs]
def ess(w):return float(w.sum()**2/(w@w))
def summarise(chunk,full=False):
 d=chunk.reshape(-1,8); wts=[]
 for k in range(2):
  lx=d[:,k];wts.append(np.exp(lx-np.max(lx)))
 w=wts[0]
 result={'draws':len(d),'importance_ess':ess(w),'table_ess':ess(wts[1]),'max_to_mean_weight':float(w.max()/w.mean()),'max_log_weight':float(d[:,0].max()),'window_thresholds':{}}
 for a,name in [(2,'first_interface_depth_km'),(3,'first_middle_layer_thickness_km'),(4,'surface_libration_m'),(5,'gravity_libration_S22'),(6,'re_k2'),(7,'im_k2')]:
  if full or a in (2,4,5):
   z=d[:,a];result[name]={'base':qtile(z,np.ones(len(z))),'corrected':qtile(z,w),'rounded_paper_corr':qtile(z,wts[1])}
 for high in (200,250,300,318,350,400):
  ix=d[:,2]<=high
  result['window_thresholds'][str(high)]={'count':int(ix.sum()),'base':float(ix.mean()),'corrected':float(w[ix].sum()/w.sum()),'tail_weight_ess':ess(w[ix]) if ix.any() else 0.}
 return result
sampling={}
for low,hi in [(0,50000),(10000,50000),(10000,20000),(20000,30000),(30000,40000),(40000,50000),(25000,50000)]:
 c=data[(low+args.stride-1)//args.stride:(hi+args.stride-1)//args.stride]
 sampling[f'{low}:{hi}']=summarise(c,full=(low==10000 and hi==50000))
# Additional independent replicate subsets by walker parity in the late half.
for k in range(2):sampling[f'25000:50000_parity{k}']=summarise(data[(25000+args.stride-1)//args.stride:,k::2])
if args.model=='yes':
 for k in ['0:50000','10000:50000','25000:50000']:
  arr=data[(int(k.split(':')[0])+args.stride-1)//args.stride:].reshape(-1,8)
  cut=arr[arr[:,3]>=50]
  assert len(cut)==len(arr)
# Diagnostic 1000-step adjacent block bootstrap for the ocean-tail statistic:
# only judges stability within sampled archive, not all time dependence.
collections=data[10000//args.stride:]
wx=np.exp(collections[:,:,0]-collections[:,:,0].max())
m=1000//args.stride
block=[]
depth_edges=np.arange(0.0,1201.0,1.0)
gamma_edges=np.arange(0.0,601.0,1.0)
for t in range(0,len(collections),m):
 c=collections[t:t+m].reshape(-1,8)
 w=wx[t:t+m].reshape(-1)
 block.append(np.stack([np.histogram(c[:,2],bins=depth_edges,weights=np.ones(len(w)))[0],
                         np.histogram(c[:,2],bins=depth_edges,weights=w)[0]]))
rng=np.random.default_rng(20261201)
boots=[]
for _ in range(1000):
 a=np.sum(np.asarray(block)[rng.integers(0,len(block),len(block))],axis=0)
 F=np.cumsum(a,axis=1)
 q=[float(depth_edges[np.searchsorted(v,.00135*v[-1])]) for v in F]
 boots.append((q[0],q[1],q[1]-q[0]))
allwins=collections.reshape(-1,8)
gamma=dict(edges=gamma_edges.tolist(),base=np.histogram(allwins[:,4],bins=gamma_edges)[0].tolist(),corrected=np.histogram(allwins[:,4],bins=gamma_edges,weights=wx.reshape(-1))[0].tolist())
diag=dict(blocks=len(block),nominal_block_steps=1000,resamples=1000,depth_lower_0p135_percent_bootstrap_km=np.quantile(boots,[.025,.5,.975],axis=0).tolist(),surface_libration_histogram=gamma)
with open(args.out,'w') as f:json.dump(dict(model=args.model,config_radius_m=radius,stride=args.stride,probs=probs,draws_verified=total,nonfinite=nonfinite,original_max_abs_error=float(worst),old_rms=float((err2/total)**.5),independent_max_cholesky_squared_error=maxcheck,windows=sampling,block_diagnostics=diag),f,indent=2)
