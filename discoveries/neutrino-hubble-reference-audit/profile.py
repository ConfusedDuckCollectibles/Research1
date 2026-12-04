import numpy as np, json, sys
from scipy.integrate import cumulative_trapezoid
from audit import y,s,z,f,cosm,response
c=299792.458
ra=np.deg2rad([40.67,182.64,345.82,150.49,45.95,73.36,299.87,42.68,197.27,247.02,307.15,162.38]); de=np.deg2rad([-.01,39.41,8.87,55.68,-1.10,4.06,40.73,54.70,11.63,51.78,25.73,22.96])
ra0,de0=np.deg2rad([167.942,-6.944])
v=c*z+369.82*(np.sin(de)*np.sin(de0)+np.cos(de)*np.cos(de0)*np.cos(ra-ra0))
ids=np.array([1,2,3]); dm=np.array([17.4,58.2,16.7]); xx=np.arange(12)
vr=v.copy()
vr[ids]=70*dm # By construction, holding externally assigned peculiar velocity fixed
print('CMB and vpec',v[:4],v[ids]-vr[ids],flush=True)
def ll(k, x,b,v,exact):
 m=x*k[...,None] if isinstance(k,np.ndarray) else x*k
 ss=s*s+m*m*(.25**2+(2*(1-b[...,None])*250/v)**2*(xx!=0)*(~np.isin(xx,ids)))
 return -0.5*np.sum(np.log(ss)+(y-m)**2/ss,axis=-1)
def vectors(C,dist,h,b,d):
 ds=dist[None,:]/h[:,None]; ds[:,0]=d
 x=C*(f/f[0])**b[:,None]*(ds/d[:,None])**(2*b[:,None]-2)
 return x
def calc(href,lo,hi,mode='velocity',scale=1.0):
 v1=v.copy();v1[ids]=href*dm
 z1=v1/c
 dist=cosm(z1)
 if mode=='asanchors':
  dist=cosm(v/c)
 if mode=='helic':
  dist=cosm(z)
 C=response(lo,hi,ndec=np.rad2deg(de)); C=C/C[0]
 h=np.linspace(1,150,140); b=np.linspace(.1,3,129); d=np.linspace(8,14,21)
 H,B,D=np.meshgrid(h,b,d,indexing='ij');H0=H.ravel();b0=B.ravel();d0=D.ravel()
 lls=[]
 for j in range(0,len(H0),20000):
  h1,b1,d1=[a[j:j+20000] for a in (H0,b0,d0)]
  x=vectors(C,dist,h1,b1,d1)
  vv=.25**2+(2*(1-b1[:,None])*250/v1)**2*(xx!=0)*(~np.isin(xx,ids))
  if mode=='helic':vv=np.broadcast_to(.25**2,vv.shape)
  if mode=='asanchors':
   x[:,ids]=C[ids]*(f[ids]/f[0])**b1[:,None]*(dm/d1[:,None])**(2*b1[:,None]-2)
   vv[:,ids]=.25**2+(2*(1-b1[:,None])*np.array([3/17.4,1.9/58.2,.08]))**2
  if mode=='omit':
   take=~np.isin(xx,ids)
   x=x[:,take];vv=vv[:,take];y0=y[take];s0=s[take]
  else:y0,s0=y,s
  def foc(k, X=x, V=vv):
   m=k[:,None]*X; z=s0*s0+m*m*V;r=y0-m
   return np.sum(-X*r/z+V*m*X*(z-r*r)/(z*z),axis=-1)
  def loss(t,X=x,V=vv):
   hh=t[:,None]*X
   vr=s0*s0+hh*hh*V
   return .5*np.sum(np.log(vr)+(y0-hh)**2/vr,axis=-1)
  rt=y0/x
  aa=np.log(rt.min(axis=-1))-8.; bb=np.log(rt.max(axis=-1))+.03
  best=np.full(len(x), np.inf);k=np.ones(len(x))
  prev=np.exp(aa);pr=foc(prev)
  for n in range(1,73):
   now=np.exp(aa+(bb-aa)*n/72)
   go=foc(now); loc=np.nonzero((go>=0)&(pr<0))[0]
   if len(loc):
    l=prev[loc].copy();u=now[loc].copy();xs=x[loc];vs=vv[loc]
    for _ in range(27):
     mid=np.sqrt(l*u);sg=foc(mid,xs,vs)
     l=np.where(sg<0,mid,l);u=np.where(sg<0,u,mid)
    dop=np.sqrt(l*u); rs=loss(dop,xs,vs)
    use=rs<best[loc]
    best[loc[use]]=rs[use];k[loc[use]]=dop[use]
   prev,pr=now,go
  assert np.isfinite(best).all()
  m=k[:,None]*x;ss=s0*s0+m*m*vv
  lls.extend(-0.5*np.sum(np.log(ss)+(y0-m)**2/ss,axis=-1)-.5*((d1-10.93)/.74)**2)
 l=np.array(lls).reshape(len(h),len(b),len(d));w=np.exp(l-l.max())
 def out(x,w):
  p=cumulative_trapezoid(w,x,initial=0);return np.interp([.16,.5,.84],p/p[-1],x).tolist()
 return dict(href=href,band_GeV=[lo,hi],mode=mode,h0=out(h,w.sum((1,2))),beta=out(b,w.sum((0,2))),dmax=list(map(int,np.unravel_index(np.argmax(l),l.shape))))
if __name__=='__main__':
 lo,hi=map(int,sys.argv[1:3])
 for h in [67.4,70,73]:
  print(json.dumps(calc(h,lo,hi)),flush=True)

