import numpy as np,pandas as pd,fitz
from scipy.integrate import cumulative_simpson
from scipy.optimize import minimize_scalar
from scipy.linalg import cholesky,solve_triangular
from scipy.interpolate import PchipInterpolator
d=pd.read_csv('des-DES-Dovekie_HD.csv',skiprows=8,sep=r'\s+',dtype={'CID':str},index_col=False)
meta=pd.read_csv('des-meta.csv',sep=r'\s+',dtype={'CID':str},index_col=False)
p=pd.read_csv('pantheon.dat',sep=r'\s+',usecols=['CID'],dtype=str)
keys=['CID','IDSURVEY','zHD','zHEL']
print('unique keys',not meta.duplicated(keys).any(),not d.duplicated(keys).any())
d=d.merge(meta[keys+['zCMB']],on=keys,how='left',sort=False,validate='one_to_one')
print('matched zCMB',d.zCMB.notna().sum(),'of',len(d),'Pantheon ID matches',d.CID.isin(p.CID).sum())
c=299792.458
raw=np.load('des-STAT+SYS.npz')
n=int(raw['nsn'][0]); assert n==len(d)
inv=np.zeros((n,n))
inv[np.triu_indices(n)]=raw['cov']
inv+=np.triu(inv,k=1).T
cov=np.linalg.inv(inv)
zz=np.linspace(0,2.5,50001)
for f,t0,sc in [('GP_tot.pdf',288.199,8000/(288.199-196.5)),('Bezier_tot.pdf',325.199,6000/(325.199-196.5))]:
 with fitz.open(f) as doc:
  v=[u for u in doc[0].get_drawings() if u['width'] and u['width']>2 and u['color'] and .29<u['color'][1]<.31][1]
 xp=np.array([tuple(u[1]) for u in v['items']]+[tuple(v['items'][-1][2])])
 v=PchipInterpolator((xp[:,0]-xp[0,0])*2.5/(xp[-1,0]-xp[0,0]),(t0-xp[:,1])*sc)(zz)
 for lo in (.1,.15,.2,.3):
  sel=np.where((d.zCMB.to_numpy()>lo)&(d.IDSURVEY.to_numpy()==10)&~d.CID.isin(p.CID).to_numpy())[0]
  assert len(sel) and np.isfinite(d.zCMB.to_numpy()[sel]).all()
  C=cholesky(cov[np.ix_(sel,sel)],lower=True)
  obs=d.zCMB.to_numpy()[sel]; y=d.MU.to_numpy()[sel]; hel=d.zHEL.to_numpy()[sel]
  def w(t):return solve_triangular(C,t,lower=True)
  W=w(np.ones(len(sel))); norm=np.dot(W,W)
  def obj(O,A):
   z=np.interp(obs,(1+zz)*np.exp(np.arctanh(A*v/c))-1,zz)
   chi=np.interp(z,zz,cumulative_simpson((1+O*((1+zz)**3-1))**-.5,x=zz,initial=0))
   r=w(y-5*np.log10((1+hel)*(1+obs)*chi/(1+z)))
   q=r-W*np.dot(W,r)/norm
   return q@q
  def fit(a):
   res=minimize_scalar(lambda o:obj(o,a),bounds=(.10,.65),method='bounded')
   return res.fun,res.x
  null,om0=fit(0); full,om1=fit(1)
  best=minimize_scalar(lambda a:fit(a)[0],bounds=(-3,3),method='bounded')
  sig=.01/np.sqrt((fit(best.x+.01)[0]+fit(best.x-.01)[0]-2*best.fun)/2)
  print(f,lo,len(sel),f'dChi2 {full-null:.4f} om0,1 {om0:.4f} {om1:.4f} best {best.x:.4f} +/- {sig:.4f} dChi2best {best.fun-null:.4f}',flush=True)
