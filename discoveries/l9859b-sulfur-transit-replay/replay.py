import numpy as np, re, xml.etree.ElementTree as ET
from scipy.stats import chi2, norm
from scipy.linalg import cholesky, solve_triangular
root=ET.parse('template.svg')
curves=[]
for c in ['#f6aa1c','#bc3908','#220901']:
    p=next(p for p in root.iter() if p.get('stroke')==c and p.get('stroke-width')=='2.5')
    z=np.array(list(map(float,re.findall(r'[-+]?(?:\d*\.\d+|\d+\.?\d*)(?:[eE][-+]?\d+)?',p.get('d'))))).reshape(-1,2)
    x=2*np.exp((z[:,0]-89.93437)*np.log(5)/(871.1344-89.93437))
    y=650+(z[:,1]-553.4725)*50/(625.94308-553.4725)
    assert np.all(np.diff(x)>0)
    curves.append((x,y))
np.savez('tpl.npz', **{str(i):np.column_stack(a) for i,a in enumerate(curves)})
def fit(w,y,s,t,rho=0,ell=.04,sel=None,poly=0):
    if sel is None: sel=np.ones(len(y),bool)
    w,y,s,t=[q[sel] for q in [w,y,s,t]]
    side=w>3.8
    base=np.array([(w-c)**p * k for c,k in [(3,~side),(4.5,side)] for p in range(poly+1)]).T
    base=base[:,np.any(base!=0,axis=0)]
    covariance=s[:,None]*s[None,:]*(rho*(side[:,None]==side[None,:])*np.exp(-abs(w[:,None]-w[None,:])/ell)+(1-rho)*np.eye(len(y)))
    L=cholesky(covariance,lower=True)
    X=solve_triangular(L,np.column_stack([base,t,y]),lower=True)
    U,tt,yy=X[:,:-2],X[:,-2],X[:,-1]
    Q=np.linalg.qr(U)[0]; tt=tt-Q@(Q.T@tt); yy=yy-Q@(Q.T@yy)
    hh=tt@tt; sy=tt@yy
    return dict(n=len(y),null=yy@yy,a=sy/hh,se=hh**(-.5),z=sy/hh**.5,fix=2*sy-hh,floating=sy*sy/hh,h=hh,sy=sy)
for file in ('eureka','firefly'):
   data=np.loadtxt(file+'.txt')
   if file=='eureka': w,y,s=data.T; e=np.full(len(w),.005)
   else: w,e,y,s=data.T; y,s=y*1e6,s*1e6
   s_keep=(w>=2.875)&(w<=5.15)
   for select in ('all','shared'):
    if select=='all': idx=np.ones(len(w),bool)
    else: idx=s_keep
    ww,yy,ss,ee=(a[idx] for a in (w,y,s,e))
    print(file,select,len(ww),min(ww),max(ww),np.max(ww[ww<3.8]),min(ww[ww>3.8]))
    for j,(x,tp) in enumerate(curves):
     tt=np.mean(np.interp(ww[:,None]+ee[:,None]*np.linspace(-1,1,15),x,tp),axis=1)
     print('model',j,fit(ww,yy,ss,tt))
     if j!=2:continue
     for l,h in [(2.875,3.10),(3.90,4.16),(4.16,4.50),(3.90,4.50)]:
      b=(ww>=l)&(ww<h)
      a,d=fit(ww,yy,ss,tt,sel=b),fit(ww,yy,ss,tt,sel=~b)
      # held-out predictive score after refitting test offsets, template amplitude trained on complement
      d_hold=2*d['a']*a['sy']-d['a']**2*a['h']
      print('band',l,h, 'isolated z',round(a['z'],3),'without z',round(d['z'],3), 'hold dchi2',round(d_hold,3))
     for ell in (.02,.04,.08,.16):
      print('correlation ',ell,[round(fit(ww,yy,ss,tt,rho=r,ell=ell)['z'],3) for r in (0,.15,.3,.5,.7)])
     print('linear nuisance',fit(ww,yy,ss,tt,poly=1))
