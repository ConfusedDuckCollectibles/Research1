from common import *
g=np.random.default_rng(157)
n=len(t);k0=2012
gaps=np.array([0,.125,.25,.5,1.,1.5,2.,3.,4.,6.,9.])
K=np.arange(2007,2016.01,.0833333333)
def rig(k,d):
 x=t-k
 return np.c_[np.ones(n),x,np.maximum(x,0) if d==0 else d*np.logaddexp(0,x/d)]
for k in ['CU','NOAA','polar','CU_res','NOAA_res']:
 y=Y[k]
 def ss(a,m=slice(None)):
  b=lm(a[m],y[m]);return np.mean((y[m]-a[m]@b)**2)
 model=rig(k0,0.);qr=X(t,'q')
 print(k,'fixed hinge / width profile',[round(np.sqrt(ss(rig(k0,d))),4) for d in gaps])
 print('step/ramp free knot',[(float(d),tuple(round(x,4)for x in min((np.sqrt(ss(rig(u,d))),u)for u in K)))for d in gaps[:9]])
 for bl in (2,3,4):
  # comparators with the fixed 2012 knot, and leave consecutive full years out (overlapping paired diagnostics)
  def lo(a):
   loss=[]
   for m in range(0,n-12*bl+1,12):
    h=np.arange(m,m+12*bl);s=np.ones(n,dtype=bool);s[h]=False
    c=lm(a[s],y[s]);loss.extend((y[h]-a[h]@c)**2)
   return round(np.sqrt(np.mean(loss)),4)
  print('holdout',bl,'year',[lo(a)for a in [qr,model]+[rig(k0,d)for d in (.5,1,2,3,6)]])
 # Simulated smooth quadratic null with autocorrelated residuals, including the same free knot search on every draw.
 E=y-qr@lm(qr,y);e=E-E.mean();q=np.linalg.qr(qr)[0];A=np.array([np.linalg.qr(rig(u,0))[0][:,-1]for u in K]);B=(A@y)**2-np.linalg.norm(q[:,-1]@y)**2
 for bl in (12,24,48):
  rows=(g.integers(n,size=(2500,(n+bl-1)//bl,1))+np.arange(bl)).reshape(2500,-1)[:,:n]%n
  yy=(y-E)+e[rows]
  vals=((yy@A.T)**2-(yy@q[:,-1,None])**2).max(axis=1)
  print('null quadratic',bl,'best score',round(max(B),2),'p',round((1+sum(vals>=max(B)))/(len(vals)+1),4))
