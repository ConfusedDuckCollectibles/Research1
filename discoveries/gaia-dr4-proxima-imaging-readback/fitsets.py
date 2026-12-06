import numpy as np
from scipy.optimize import minimize_scalar,least_squares
import csv,sys
path=sys.argv[1] if len(sys.argv)>1 else 'monotone-projections.tsv'
A=np.loadtxt(path)
id,t,ue,un,err,res,y=A.T
u=np.c_[ue,un];d=t-2017.5
assert max(abs(np.linalg.norm(u,axis=1)-1))<1e-8
sp=np.array([[57406,.08,870,3.7],[57830,100.82,809,1.2],[58222,157.13,1104,2.2],[58227,158.19,1068,3.4],[58244,159.36,1092,5.9],[58257,160.83,1087,1.2],[58288,164.47,1079,4.1],[58588,218.67,802,1.6],[58621,225.13,767,3.1]])
mjd=lambda ys:51544.5+(ys-2000)*365.25
dates=(sp[:,0]-51544.5)/365.25+2000
image=sp[:,2,None]/1000*np.c_[np.sin(np.deg2rad(sp[:,1])),np.cos(np.deg2rad(sp[:,1]))]
o=next(csv.DictReader(open('orbits.csv')))
P=float(o['P_day'])/365.25
# Explicit sign and dark-companion geometry.
def orbital(q,dts):
 period,e,phase,a,On,per,inc=q
 mean=np.deg2rad(phase)+2*np.pi*(dts-2017.5)/period
 E=mean.copy()
 for k in range(18):E-= (E-e*np.sin(E)-mean)/(1-e*np.cos(E))
 x=np.cos(E)-e;y=np.sqrt(1-e*e)*np.sin(E)
 On,per,inc=np.deg2rad([On,per,inc])
 s=x*np.cos(per)-y*np.sin(per)
 f=(x*np.sin(per)+y*np.cos(per))*np.cos(inc)
 return a*np.c_[np.sin(On)*s+np.cos(On)*f,np.cos(On)*s-np.sin(On)*f]
gaiapar=[P,0,float(o['omega']),float(o['a1']),float(o['OMEGA']),0,float(o['i'])]
gaia=orbital(gaiapar,t)
assert np.max(abs(np.sum(gaia*u,axis=1)+res-y))<.00025
# Least precise epoch deliberately excluded as in the authors' eccentric fit.
mask=sp[:,0]!=57830
def fit_images(rows,ec):
 def f(q):
    if not ec:q=np.insert(q,1,0.)
    return ((orbital(q,dates[rows])-image[rows])*sp[rows,3,None]/.04).ravel()
 bounds=([3,0,-720,.3,-720,-720,0],[8,.6,720,2,720,720,180])
 if not ec:bounds=[np.delete(q,1) for q in bounds]
 best=None
 for i in (45,140):
  for on in (-30,150):
   for ph in (-270,-180,-90,0,90,180,270):
    q=[5,.07,ph,1.05,on,0,i]
    if not ec:q=np.delete(q,1)
    L=least_squares(f,q,bounds=bounds,max_nfev=1200)
    val=np.dot(L.fun,L.fun)
    if best is None or val<best[0]:best=val,L.x
 q=best[1] if ec else np.insert(best[1],1,0.)
 return best[0],q
c0,Qc=fit_images(mask,False)
c1,Qe=fit_images(mask,True)
print('image full 8 circular',c0,Qc)
print('image full 8 eccentric',c1,Qe)
for name,q in [('cir',Qc),('ecc',Qe)]:
 print(name,orbital(q,dates)[[0,4,8]])
np.savez('imagefits.npz',Qc=Qc,Qe=Qe)
run=np.cumsum(np.r_[True,np.diff(t)*365.25*24>0.3]);sec=np.c_[np.cos(2*np.pi*d),np.sin(2*np.pi*d)]
print('obs range',len(t),'approx transits',len(set(run)),np.quantile(np.bincount(run)[1:],[0,.5,1]))
# Compare full coordinate readback under identical nuisance choices.
# White formal+0.100 mas CCD jitter, to full shared jitter by transit.
def whiten(v,kind):
 if kind=='CCD':
    s=np.sqrt(err*err+.1**2)
    return v / (s if v.ndim==1 else s[:,None])
 out=np.zeros_like(v)
 for i in np.unique(run):
    g=np.flatnonzero(run==i)
    cov=np.diag(err[g]**2)+.1**2*np.ones((len(g),len(g)))
    out[g]=np.linalg.solve(np.linalg.cholesky(cov),v[g])
 return out
orb_cols=lambda p:np.c_[u*np.cos(2*np.pi*d/p)[:,None],u*np.sin(2*np.pi*d/p)[:,None]]
def diag(A,B):
 return A*np.einsum('ij,ij->i',A,B)[:,None]
terms=np.c_[np.ones_like(t),d]
D0=np.c_[u,u*d[:,None]]
D1=np.c_[D0,u*sec[:,0,None],u*sec[:,1,None]]
def replay(kind,D):
 W=whiten(D,kind);V=whiten(y,kind)
 def pfit(p):
    X=np.c_[W,whiten(orb_cols(p),kind)]
    c=np.linalg.lstsq(X,V,rcond=None)[0]
    v=V-X@c
    return v@v,c
 baseline=np.linalg.lstsq(W,V,rcond=None)[0]
 V0=V-W@baseline
 null=V0@V0
 k=np.linalg.qr(W,mode='reduced')[0]
 Vp=V-k@(k.T@V)
 def chi(q,positive=False):
    sig=np.sum(u*orbital(q,t),axis=1)
    g=whiten(-sig,kind);g=g-k@(k.T@g)
    a=(g@Vp)/(g@g)
    s=np.sqrt(1/(g@g))
    fit=max(a,0) if positive else a
    v=Vp-g*fit
    return a,s,v@v
 support=np.linspace(.9,40,131)
 vs=np.array([pfit(f)[0] for f in support])
 vals=[minimize_scalar(lambda p:pfit(p)[0],bounds=(support[i-1],support[i+1]),method='bounded') for i in range(1,len(support)-1) if vs[i]<=min(vs[i-1],vs[i+1])]
 opt=min(vals,key=lambda x:x.fun)
 alternatives=[(round(p,4),round(null-pfit(p)[0],4)) for p in (3.9,5.08,P,7.5,12,25)]
 print('FIT',kind,'nuis',len(D.T),'fitbase null',null,'bestP',opt.x,'gain',null-opt.fun,'fixed gains',alternatives)
 for label,q in [('circular',Qc),('eccentric',Qe)]:
   amp,sd,ch=chi(q)
   print(label,'fitted dark reflex scale',amp,'formal sigma',sd,'gain',null-ch,'nonnegative gain',null-chi(q,True)[2])
 print('Gaia fixed model gain',null-np.sum(whiten(res,kind)**2))
 for p in [3.9,5.08,P,opt.x,12,25]:
   av=pfit(p)[1][-4:].reshape(2,2)
   now=(58244-51544.5)/365.25+2000
   v=2*np.pi*(now-2017.5)/p
   pos=np.array([np.cos(v),np.sin(v)])@av
   a,b=np.linalg.svd(av)[1]
   print(round(p,3),'photocentric PA position E,N (mas)',pos,'axs',a,b)
for k in ('CCD','transit'):
 for D in (D0,D1):replay(k,D)
