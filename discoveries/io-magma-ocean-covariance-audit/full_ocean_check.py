"""Independent unthinned depth check for the notebook's 500-iteration discard."""
import argparse,json,h5py,numpy as np
p=argparse.ArgumentParser();p.add_argument('chain');p.add_argument('--out',required=True);args=p.parse_args()
def obs(b,t):
 return ((b['C20g_h']+t[:,:,1]+.0018346)/1.5e-6,
 (b['C22g_h']+t[:,:,2]-.0005496)/.3e-6,
 (b['k2_real']-.125)/.047)
def adjusted(x,y,k,a,b,c):
 # Factor the first two conditional normal densities and the third conditional on them.
 std=(1-a*a)**.5;u=(y-a*x)/std;v=(c-a*b)/std;q=(k-b*x-v*u)/(1-b*b-v*v)**.5
 return np.exp(.5*(y*y+k*k-u*u-q*q))
with h5py.File(args.chain) as f:
 g=f['mcmc'];chain,blob=g['chain'],g['blobs']
 end=int(g.attrs['iteration']);assert (end,chain.shape[1],chain.shape[2])==(50000,700,14)
 n=(end-500)*700
 depth=np.empty(n);weight=np.empty(n);weight_pub=np.empty(n)
 for lo in range(500,end,1024):
  hi=min(lo+1024,end);t=chain[lo:hi][:,:,[0,6,7]];b=blob[lo:hi]
  sl=slice((lo-500)*700,(hi-500)*700)
  depth[sl]=((1829400.-t[:,:,0])/1e3).ravel()
  x,y,k=obs(b,t)
  weight[sl]=adjusted(x,y,k,-.00256203491215322,-.029120556410328,.521951972001789).ravel()
  weight_pub[sl]=adjusted(x,y,k,-.0026,-.0291,.5120).ravel()
  if (lo-500)%8192==0: print('unthinned steps',lo,flush=True)
assert np.isfinite(depth).all() and np.isfinite(weight).all() and np.isfinite(weight_pub).all()
probs=[.00135,.01,.05,.5,.95]
def analyze(select):
 d=depth[select]; w=weight[select];p=weight_pub[select]
 ii=np.argsort(d);d=d[ii]
 def row(w):
  w=w[ii];c=np.cumsum(w)
  return dict(depth_km=d[np.searchsorted(c,c[-1]*np.array(probs))].tolist(),
              cdf318=float(c[np.searchsorted(d,318.,side='right')-1]/c[-1]),
              iid_importance_ess=float(c[-1]**2/(w@w)))
 return dict(samples=len(ii),base=row(np.ones(len(ii))),config_correlation=row(w),table_correlation=row(p))
all={'probs':probs,'after_500':analyze(slice(None)),'after_10000':analyze(slice((10000-500)*700,None))}
with open(args.out,'w') as f:json.dump(all,f,indent=2)
