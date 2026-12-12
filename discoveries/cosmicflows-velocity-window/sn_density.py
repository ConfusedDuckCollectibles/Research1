import fitz, numpy as np, pandas as pd
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import PchipInterpolator
from scipy.linalg import cholesky,solve_triangular
from scipy.optimize import brentq
c=299792.458; H0=67.36; Om=.3153; rd=147.09
grid=np.linspace(0,2.5,50001)
def calc(om):
  E=np.sqrt(om*(1+grid)**3+1-om)
  chi=cumulative_trapezoid(c/(H0*E),grid,initial=0)
  return E,chi
E,r=calc(Om)
f=(Om*(1+grid)**3/E**2)**.55
D=np.exp(-cumulative_trapezoid(f/(1+grid),grid,initial=0))
def extract(fn):
  page=fitz.open(fn)[0]
  curves=[d for d in page.get_drawings() if d['color'] and .29<d['color'][1]<.31 and d['width']>2]
  words=page.get_text('words')
  def pp(i,ymin,ymax,labels):
    obs=[w for w in words if w[2]<68 and ymin<w[1]<ymax and w[4] in labels]
    xy=np.array([(float(w[4]),w[1]+.86) for w in obs]); scale,inter=np.polyfit(xy[:,0],xy[:,1],1)
    # Text top offset is 6.86 points from tick alignment, not datum; verify horizontal ticks below
    inter+=6.0
    p=np.array([tuple(item[1]) for item in curves[i]['items']]+[tuple(curves[i]['items'][-1][-1])])
    return (p[:,0]-81.21499633789062)/(224.31372549), (p[:,1]-inter)/scale
  zz,h=pp(0,0,110,{'0','5','10'})
  zv,v=pp(1,185,330,{'0','2000','4000','6000','8000'})
  return PchipInterpolator(zz,h)(grid),PchipInterpolator(zv,v)(grid)
T=pd.read_csv('pantheon.dat',sep=r'\s+')
N=int(open('pantheon.cov').readline())
C=np.loadtxt('pantheon.cov',skiprows=1).reshape(N,N)
zc=T.zCMB.to_numpy()
ra=np.radians(T.RA.to_numpy()); de=np.radians(T.DEC.to_numpy())
dip=np.array([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]).T
def predict(z,zz,r1):
  return 5*np.log10((1+z)/(1+zz)*np.interp(zz,grid,r1))
def whiten(inds, function):
  L=cholesky(C[np.ix_(inds,inds)],lower=True)
  return lambda data: solve_triangular(L,data,lower=True)
def fit(y,X):
 b=np.linalg.lstsq(X,y,rcond=None)[0]
 return (np.dot(y-X@b,y-X@b),b,np.sqrt(np.diag(np.linalg.inv(X.T@X))))
for fn in ('GP_tot.pdf','Bezier_tot.pdf'):
  h,v0=extract(fn)
  # Fixed-time flow implied by expansion curve; input is its volume-expansion perturbation.
  v=3*(E*f*D/(1+grid))*cumulative_trapezoid(h*r*r/(f*D),r,initial=0)/np.where(r>0,r*r,1)
  rel=(1+grid)*np.sqrt((1+v/c)/(1-v/c))-1
  print(fn)
  for z in (.05,.1,.2,.295,.4,.51,.706,.934,1.321,1.484,2.33):
   a=np.searchsorted(grid,z); rr=np.interp(z,rel,r); q1,q2=np.interp([rr-rd/2,rr+rd/2],r,rel)
   g1,g2=np.interp([r[a]-rd/2,r[a]+rd/2],r,grid)
   print(f'{z:5.3f} Hvol={h[a]:6.2f} v={v[a]:7.0f} vfig={v0[a]:7.0f} HradFixed={3*h[a]-2*v[a]*(1+z)/r[a]/E[a]:6.2f} BAOfRuler={100*((q2-q1)/(g2-g1)-1):6.2f}')
  for lo,hi in ((.025,2.26),(.05,2.26),(.1,2.26),(.025,.4),(.1,.8)):
    keep=np.where((zc>lo)&(zc<hi)&~T.IS_CALIBRATOR.to_numpy().astype(bool))[0]
    z=zc[keep]; w=whiten(keep,None)
    mu=T.m_b_corr.to_numpy()[keep]-5*np.log10(1+T.zHEL.to_numpy()[keep])
    base=predict(z,z,r)
    shift=predict(z,np.interp(z,rel,grid),r)-base
    homo_r=cumulative_trapezoid(c/(E*(H0+h)),grid,initial=0)
    homo=predict(z,z,homo_r)-base
    d_om=(predict(z,z,calc(Om+.0001)[1])-base)/.0001
    d_dip=(-5/np.log(10)/c*((1+z)*np.interp(z,grid,c/(H0*E))/np.interp(z,grid,r)-1))[:,None]*dip[keep]
    X=w(np.column_stack([np.ones(len(z)),d_om,d_dip]))
    for ix in (1,2,5):
     y=w(mu-base); X0=X[:,:ix]
     a0=fit(y,X0)[0]
     for lab,t in [('flow',shift),('homog',homo)]:
      wp=w(t); a1=fit(y-wp,X0)[0]
      a,b,s=fit(y,np.column_stack([X0,wp]))
      print(f'{lo}–{hi} n{len(z)} k{ix} {lab}: dchi2_fixed={a1-a0:.2f} amp={b[-1]:.3f} +-{s[-1]:.3f}, dchi2_free={a-a0:.2f}')
