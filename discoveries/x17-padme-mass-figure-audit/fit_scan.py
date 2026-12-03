import numpy as np,csv
from scipy.special import voigt_profile
from scipy.stats import norm, chi2
d=np.genfromtxt('observations.csv',names=True,delimiter=',')
x=d['energy_mev']; scan=d['scan'].astype(int); yy=d['gR']; e=d['sigma']; green=d['published_signal_fit']
def sig(m=.0,w=1.725,bes=.0025,mult=1):
 eb=x**2/(2*.51099895)-.51099895; eb0=m**2/(2*.51099895)-.51099895
 g=voigt_profile(eb-eb0,bes*eb0,w*mult)
 return g/voigt_profile(0,bes*eb0,w*mult)
def calc(u, tr, kind, separate=False, free=False, y=yy, baseline='linear'):
 x1=x-16.9
 if baseline=='flat': B=np.ones((len(x),1))
 elif baseline=='linear': B=np.c_[np.ones(len(x)),x1]
 if separate:
  B=np.c_[B*(scan==1)[:,None], B*(scan==2)[:,None]]
 if kind=='split':X=np.c_[B,u*(scan==1),u*(scan==2)]
 if kind=='common':X=np.c_[B,u]
 if kind=='null':X=B
 Xw=X[tr]/e[tr,None]; yw=y[tr]/e[tr]
 C=np.linalg.inv(Xw.T@Xw); p=C@(Xw.T@yw)
 r=(y-X@p)/e
 if free or kind!='split' or all(p[-2:]>0): return p,C,np.dot(r[tr],r[tr]),X@p
 raise ValueError
def report(n,u,base='linear'):
 both=scan>0
 print(n)
 for sep in (False,True):
  _,_,q0,_=calc(u,both,'null',sep,baseline=base)
  a,ca,q1,_=calc(u,both,'common',sep,baseline=base)
  b,cb,q2,_=calc(u,both,'split',sep,True,baseline=base)
  print('separate baseline',sep,'q0',q0,'common',a[-1],ca[-1,-1]**.5,q0-q1,'split',b[-2:],np.diag(cb)[-2:]**.5,'homogeneity',q1-q2,chi2.sf(q1-q2,1))
 for trained in (1,2):
  tr=scan==trained;te=~tr
  au,acu,_,_=calc(u,tr,'common',baseline=base)
  q0=calc(u,te,'null',baseline=base)[2]
  at,act,z,_=calc(u,te,'common',baseline=base)
  pred=max(0,au[-1])
  q_at_pred=calc(u,te,'null',y=yy-pred*u,baseline=base)[2]
  print('train',trained,'A',au[-1],acu[-1,-1]**.5,'test',at[-1],act[-1,-1]**.5,'Z_test',at[-1]/act[-1,-1]**.5,'prediction improvement',q0-q_at_pred)
for name,uu,mm in [('Voigt-FWHM',sig(16.90,mult=.5),.5),('Voigt-HWHM',sig(16.90,mult=1),1.),('published-full-fit-shape',green-np.polyval(np.polyfit(x[abs(x-16.9)>.28],green[abs(x-16.9)>.28],1),x),None)]:
 report(name,uu)
 if mm is None: continue
 ms=np.linspace(16.6,17.2,601)
 for ss in (0,1,2):
  tt=(scan==ss) if ss else (scan>0)
  q0=calc(uu,tt,'null')[2]
  def q(m):
   u=sig(m,mult=mm)
   a,c,b,_=calc(u,tt,'common')
   return q0-b if a[-1]>0 else 0
  qq=np.array([q(m) for m in ms]);ib=np.argmax(qq)
  print('scan',ss,'max m',ms[ib],qq[ib],'at 16.90',q(16.90),'at 17.10',q(17.10))
