"""Independent log-evidence integration for NANOGrav release-version audit.
Run from the directory containing ceffyl_data/ and old/ceffyl_data/.
See README for products, citations, arguments, and limitations.
"""
import numpy as np, glob, sys
from scipy.special import logsumexp
from scipy.stats import qmc
FY=1/(365.25*86400)
H0=67.4*1000/3.085677581491367e22
LOG10=np.log(10.0)
N=int(sys.argv[1]) if len(sys.argv)>1 else 16
MODE=sys.argv[2] if len(sys.argv)>2 else 'clip'
if MODE not in ('clip','nearest','floor','mask-df','truncate','common'):
 raise ValueError('Unknown boundary mode')
K=13/3
SKIP=np.array([0,1,2,3,5,10,14,20,30])
def model(name,u,f):
 a=-17+3*u[:,0,None]
 lf=np.log10(f/FY)
 scale=.5*np.log10(f[0]/(12*np.pi**2*FY**3))
 if name=='fixed': return a+scale-K/2*lf
 if name=='free': return a+scale-3.5*u[:,1,None]*lf
 if name=='CS': return a+scale-(5-u[:,1,None])/2*lf
 if name=='Env':
  fb=-9.4+1.4*u[:,1,None]
  return a+scale-K/2*lf-.5*np.logaddexp(0,(fb-np.log10(f))*4*u[:,2,None]*LOG10)/LOG10
 if name=='PT':
  logw=-12+7*u[:,0,None]
  y=np.log10(f)+9-2*u[:,1,None]
  b=2+2*u[:,2,None]
  omega=logw+np.log10(3+b)+3*y-np.logaddexp(np.log(b),np.log(3)+(3+b)*y*LOG10)/LOG10
  return .5*(omega+np.log10(H0**2*f[0]/(8*np.pi**4))-5*np.log10(f))
 raise ValueError(name)
MODEL={'fixed':1,'free':2,'CS':2,'Env':3,'PT':3}
def a_paths(dpath):
 f=np.load(dpath+'/freqs.npy'); g=np.load(dpath+'/log10rhogrid.npy'); d=np.load(dpath+'/density.npy')[0]
 assert f.shape==(30,) and d.shape==(30,len(g)) and np.allclose(f/f[0], np.arange(1,31))
 assert np.allclose(np.diff(g),g[1]-g[0])
 if MODE=='common' and g[0]<-9:
  G=np.linspace(-9,-4,10000);d=np.stack([np.interp(G,g,row) for row in d]);g=G
 return f,g,d
def per_bin(log_pred,g,d,floor=None):
 cr=(log_pred-g[0])/(g[1]-g[0])
 k=np.minimum(np.maximum(0,cr),len(g)-1)
 l=np.minimum(k.astype(int),len(g)-2)
 dr=np.arange(30)
 v=d[dr,l]+(k-l)*(d[dr,l+1]-d[dr,l])
 if MODE=='nearest':
  v=np.where(cr>len(g)-1,v*0-np.inf,d[dr,np.minimum(len(g)-1,np.floor(k+.5).astype(int))])
 if MODE in ('truncate','floor','mask-df'):
  fill=-np.inf if MODE=='truncate' else d.min() if floor is None else floor
  v=np.where(np.logical_and(cr>=0,cr<=len(g)-1),v,fill)
 return v
def integral(name,f,g,d,seed):
 seq=qmc.Sobol(MODEL[name],scramble=True,seed=seed);store=[]
 for i in range(2**max(0,N-15)):
  u=seq.random(2**min(15,N)); raw=per_bin(model(name,u,f),g,d)
  gg=np.cumsum(raw,axis=1)
  # train bins low k; full-train remaining score, and leave out first k.
  end=np.stack([np.zeros(len(u)) if j==0 else gg[:,j-1] for j in SKIP],axis=1)
  if MODE=='clip': 
   late=gg[:,-1,None]-end
  else:
   late=np.stack([(per_bin(model(name,u,f)+.5*np.log10(f[j]/f[0]),g,d,d[j:].min())[:,j:] if MODE=='mask-df' and 0<j<30 else raw[:,j:]).sum(axis=1) for j in SKIP],axis=1)
  vals=np.concatenate((end,late),axis=1)
  store.append(logsumexp(vals,axis=0))
 return logsumexp(store,axis=0)-N*np.log(2)
def main():
 dirs=sys.argv[3:] or sorted(glob.glob('ceffyl_data/*hd*')+glob.glob('old/ceffyl_data/*hd*'))
 for p in dirs:
  f,g,d=a_paths(p)
  out={}
  for name in MODEL:
   out[name]=np.array([integral(name,f,g,d,s) for s in (547,931)])
  print(p, 'f1',f[0],flush=True)
  for n in MODEL:
   delta=out[n]-out['fixed']; print(n, 'all / first5 / first10 / first14 / drop1 / drop2 / drop3 / drop5 / tail|first5',np.round(delta.mean(0)[[8,4,5,6,10,11,12,13]],4),round((delta[:,8]-delta[:,4]).mean(),4),'max seed diff',np.max(np.abs(delta[0]-delta[1])).round(4),flush=True)
  delta=out['PT']-out['Env'];print('PT vs Env log BF',np.round(delta.mean(0)[[8,4,5,6,10,11,12,13]],4),'conditional tails', np.round(delta.mean(0)[8]-delta.mean(0)[[3,4,5,6]],4),flush=True)
if __name__=='__main__':main()
