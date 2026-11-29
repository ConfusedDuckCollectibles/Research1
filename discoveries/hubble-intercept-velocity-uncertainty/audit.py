from lxml import html
import re
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.linalg import solve
from itertools import combinations
c=299792.458
d=pd.read_csv('file-4',sep=r'\s+')
C=np.loadtxt('Pantheon%2BSH0ES_STAT%2BSYS.cov',skiprows=1).reshape(len(d),len(d))
S=np.loadtxt('Pantheon%2BSH0ES_STATONLY.cov',skiprows=1).reshape(len(d),len(d))
ca=pd.read_csv('calib.dat',sep=r'\s+',comment='#',names=['idx','host','sn','mb','sigma'],nrows=42)
cids=dict(zip(ca.sn.str.lower(),ca.host)); cids['2005df_anu']=cids['2005df']
cids['2008fv_comb']=cids['2008fv']
absent=set(cids)-set(d.CID.str.lower())
print('unmatched',absent)
hosts={}
for version in [2,3]:
 V={}
 for tr in html.parse(f'2509.09665v{version}.html').xpath('//*[@id="A4.T4.3"]//tr')[1:]:
  cells=tr.xpath('th|td')
  n=cells[0].text_content().strip(); obs=float(cells[3].text_content())
  m0,m1,m2=[list(map(float,re.match(r'([+-]?\d+(?:\.\d+)?)_\{-(\d+(?:\.\d+)?)\}\^\{\+(\d+(?:\.\d+)?)\}',x.xpath('.//math')[0].get('alttext')).groups())) for x in cells[4:7]]
  V[n]=(obs,*m1,*m2,*m0)
 hosts[version]=V
 print('hosts',version,len(V),V['N4424'])
print('same values v2-v3',hosts[2]==hosts[3])
a=d[d.IS_CALIBRATOR.eq(1)].copy()
a['host']=a.CID.str.lower().map(cids)
print('without mapped host',a[a.host.isna()].CID.unique())
a=a[a.host.isin(hosts[3])]
print('local data',a.shape[0],a.CID.nunique(),a.host.nunique(),set(hosts[3])-set(a.host))
hf=d[(d.USED_IN_SH0ES_HF.eq(1)) & ~d.IS_CALIBRATOR.eq(1)]
print('HF',len(hf),hf.CID.nunique())
def transport(x):
 return quad(lambda y:1/np.sqrt(.3153*(1+y)**3+.6847),0,x,epsabs=1e-12)[0]
def dimdist(z,h):
 return np.asarray([transport(x)*(1+y) for x,y in zip(z,h)])
def ab(dat,z,kind='gls',q=0,err=None,theta='host'):
 ix=dat.index.to_numpy(); CC=C[np.ix_(ix,ix)].copy()
 if err is not None:
  group=dat[theta].to_numpy()
  j=5/np.log(10)*err/(c*z)
  CC+=(group[:,None]==group[None,:])*j[:,None]*j[None,:]
 if kind=='diag':CC=np.diag(np.diag(CC))
 u=np.ones(len(dat)); w=solve(CC,u,assume_a='pos'); ivar=u@w;w/=ivar
 est=w@(dat.m_b_corr.to_numpy()-5*np.log10(dimdist(z,dat.zHEL)))
 return est,1/np.sqrt(ivar),w
def kquad(v,sd,power=2):
 a=v/sd
 lo=max(-a,-10)
 norm=quad(lambda y:(y+a)**power*np.exp(-y*y/2),lo,10)[0]
 ans=quad(lambda y:(y+a)**power*np.exp(-y*y/2)*np.log((y+a)/a),lo,10)[0]
 return 5/np.log(10)*ans/norm
eH=ab(hf,hf.zHD.to_numpy())[0]
print('HF intercept',ab(hf,hf.zHD.to_numpy())[:2])
for version in [2,3]:
 print('version',version)
 V=hosts[version]
 for remove in [False,True]:
  dat=a.loc[~a.host.isin(['N4424','N4536','M101'])].copy() if remove else a.copy()
  dat['sn']=dat.CID.str.replace('_ANU','')
  ar=np.array([V[h] for h in dat.host]);zc=ar[:,0]/c
  for label,z,vlo,vhi,s in [('native',dat.zHD.to_numpy(),None,None,None),('CMB',zc,None,None,None),('MC',(1+zc)/(1+ar[:,1]/c)-1,ar[:,2],ar[:,3],172.5),('C15',(1+zc)/(1+ar[:,4]/c)-1,ar[:,5],ar[:,6],216.6)]:
   e,sd,w=ab(dat,z); out=[label,round(e,6),round(sd,6),round(e-eH,6)]
   if s is not None:
    bias=np.array([kquad(c*t,s) for t in z]); est=ab(dat,z,err=np.full(len(dat),s)); plugin=ab(dat,z,err=(vlo+vhi)/2)
    direct=np.sqrt(np.sum([(wg*(5/np.log(10))*(s/(c*zg))).sum()**2 for h in dat.host.unique() if len(wg:=w[dat.host.eq(h)]) and len(zg:=z[dat.host.eq(h)])]))
    out+=list(map(lambda x:round(x,6),[w@bias,est[0],est[1],est[2]@bias,plugin[0],plugin[1],direct,(e-eH-w@bias)/np.hypot(sd,np.hypot(direct,.007))]))
   print(remove,out)
diag=np.diag(C)[a.index]
vpec=a.m_b_corr_err_VPEC.to_numpy()
sqerr=a.m_b_corr_err_DIAG.to_numpy()**2
print('diag error minus native covariance minus reported velocity variance absolute max median',np.max(abs(sqerr-diag-vpec**2)),np.median(abs(sqerr-diag-vpec**2)))
print('native whole local GLS rank covariance',np.linalg.matrix_rank(C[np.ix_(a.index,a.index)]))

def nonlinear_mom(v,s,k):
 a=v/s
 lo=max(-a,-11)
 def f(y):
  return (a+y)**k*np.exp(-y*y/2)
 def q(y):
  return 5*np.log10(transport((v+s*y)/c)/transport(v/c))
 Z=quad(f,lo,11,epsabs=1e-10)[0]
 e=quad(lambda y:f(y)*q(y),lo,11,epsabs=1e-10)[0]/Z
 sd=np.sqrt(quad(lambda y:f(y)*(q(y)-e)**2,lo,11,epsabs=1e-10)[0]/Z)
 return e,sd
def fity(C,x,Y):
 U=np.linalg.cholesky(C)
 xx=np.linalg.solve(U,x); yy=np.linalg.solve(U,Y)
 # Independent QR of the whitened full joint fit; contrasts use its factor.
 q,r=np.linalg.qr(xx)
 par=np.linalg.solve(r,q.T@yy)
 ee=np.linalg.solve(r.T,np.array([1.,-1.]))
 return par,float(np.linalg.norm(ee))
for hfcut, hf in [('SH0ES',hf),('lowz',d[(d.zHD>.0233)&(d.zHD<.15)&(d.IS_CALIBRATOR.ne(1))]),('flow0.01',d[(d.zHD>.01)&(d.zHD<.15)&(d.IS_CALIBRATOR.ne(1))])]:
 V=hosts[3]
 for lab,loc in [('full',a),('drop3',a[~a.host.isin(['N4424','N4536','M101'])]),('one-row',a.assign(snn=a.CID.str.replace('_ANU','')).sort_values('m_b_corr_err_RAW').drop_duplicates('snn'))]:
  ix=np.r_[loc.index,hf.index]
  CC=C[np.ix_(ix,ix)]; X=np.zeros((len(ix),2)); X[:len(loc),0]=1;X[len(loc):,1]=1
  viv=np.array([V[h] for h in loc.host]); zc=viv[:,0]/c
  g=loc.host.to_numpy(); same=(g[:,None]==g[None,:])
  for j,kname in [(1,'MC'),(4,'C15')]:
   z=(1+zc)/(1+viv[:,j]/c)-1
   Y=np.r_[loc.m_b_corr-5*np.log10(dimdist(z,loc.zHEL)),hf.m_b_corr-5*np.log10(dimdist(hf.zHD,hf.zHEL))]
   for s in [0,50,100,145.2,172.5,199.8,250]:
    D=5/np.log(10)*s/(c*z); E=CC.copy();E[:len(loc),:len(loc)]+=same*D[:,None]*D[None,:]
    par,diff_se=fity(E,X,Y);df=par[0]-par[1]
    print('joint',hfcut,lab,kname,s,*[round(x,6) for x in (*par,df,diff_se,df/diff_se)])
   for prior in [0,1,2]:
    ss=172.5 if j==1 else 216.6
    nz=np.array([nonlinear_mom(c*zz,ss,prior) for zz in z])
    D=nz[:,1]; E=CC.copy();E[:len(loc),:len(loc)]+=same*D[:,None]*D[None,:]
    Y2=Y.copy();Y2[:len(loc)]-=nz[:,0]
    par,diff_se=fity(E,X,Y2);df=par[0]-par[1]
    print('nonlinear',hfcut,lab,kname,prior,*[round(x,6) for x in (*par,df,diff_se,df/diff_se)])
print('cov compared w/ published planning variance',len(a),sum(np.diag(C)[a.index]<a.m_b_corr_err_VPEC**2),sum(np.diag(S)[a.index]<a.m_b_corr_err_VPEC**2))
