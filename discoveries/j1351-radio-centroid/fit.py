"""Conditional Gaussian spectral inference for the digitized Figure 4 channels."""
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import cholesky,solve_triangular
from scipy.optimize import least_squares
from scipy.stats import chi2

arr=np.genfromtxt(sys.argv[1],delimiter=",",names=True,dtype=None,encoding=None)
x=[arr["vel"][arr["instrument"]==k] for k in ("VLA","FAST")]
y=[arr["flux"][arr["instrument"]==k] for k in ("VLA","FAST")]
noise=[.43,.92]
windows=[(420,454),(405,450)]
print("channels",[(len(v),round(v[0],2),round(v[-1],2)) for v in x])
for i in range(2):
    base=(x[i]<windows[i][0]-3)|(x[i]>windows[i][1]+3)
    uu=y[i][base]
    print("far-baseline rms",i,round(np.sqrt(np.mean(uu**2)),4))

def model(j,v,mu,sig,A,c,b):
    return A*np.exp(-.5*((v-mu)/sig)**2)+c+b*(v-432)/27

def prepare(rho,method="ar",exc=None):
    L=[];xx=[];yy=[]
    for i in range(2):
        keep=np.arange(len(y[i]))
        if exc is not None and exc[0]==i:keep=keep[keep!=exc[1]]
        m=np.abs(keep[:,None]-keep)
        rr=rho if np.isscalar(rho) else rho[i]
        cor=rr**m if method=="ar" else np.select([m==0,m==1,m==2],[1,(1-rr)*2/3,(1-rr)/6])
        L.append(cholesky(noise[i]**2*cor,lower=True))
        xx.append(x[i][keep]); yy.append(y[i][keep])
    return xx,yy,L

def fitter(prep,common=False,bg=0,common_sigma=False):
    xx,yy,L=prep
    nmu=1 if common else 2
    ns=1 if common_sigma else 2
    start=[430]*nmu+[12]*ns+[1.4,5.2]+[0.]*(2*bg)
    lo=[400]*nmu+[4]*ns+[0.,0.]+[-10]*(2*bg)
    hi=[455]*nmu+[30]*ns+[15.,15.]+[10]*(2*bg)
    def unpack(p,j):
        start=nmu+ns+2+j*bg
        return (p[0 if common else j],p[nmu+(0 if common_sigma else j)],p[nmu+ns+j],p[start] if bg else 0,p[start+1] if bg==2 else 0)
    def res(p):
        return np.concatenate([solve_triangular(L[j],yy[j]-model(j,xx[j],*unpack(p,j)),lower=True) for j in range(2)])
    sol=least_squares(res,start,bounds=(lo,hi),ftol=1e-11,xtol=1e-11,gtol=1e-11)
    cov=np.linalg.pinv(sol.jac.T@sol.jac)
    return sol.x,2*sol.cost,cov

def calc(dat,bg,cs=False):
    both= fitter(dat,False,bg,cs); same=fitter(dat,True,bg,cs)
    delta=same[1]-both[1]; d=both[0][0]-both[0][1]
    err=np.sqrt(both[2][0,0]+both[2][1,1]-2*both[2][0,1])
    return d,err,delta,chi2.sf(delta,1),both

for label,method,rho in [("ar-.2","ar",-.2),("iid","ar",0),("ar.2","ar",.2),("ar.4","ar",.4),("ar.6","ar",.6),("hanning20","hanning",.2),("hanning50","hanning",.5)]:
    for bg in (0,1,2):
        obs=calc(prepare(rho,method),bg)
        print(label,bg,*(f"{z:.4f}" for z in obs[:4]),"centers",*[f"{z:.3f}" for z in obs[4][0][:2]],"sigmas",*[f"{z:.3f}" for z in obs[4][0][2:4]])
for q in (0,.4):
    pvals=[];shifts=[]
    for i in range(2):
        for j in range(len(y[i])):
            d,s,t,p,b = calc(prepare(q,exc=(i,j)),1)
            pvals.append(p);shifts.append(d)
    print("omit one",q,*(round(v,5) for v in [min(shifts),max(shifts),min(pvals),max(pvals)]))
for q in (0,.4):
    d,s,t,p,b=calc(prepare(q),1,True)
    print("shared widths",q,*(round(v,5) for v in [d,s,t,p]))

def interval_weights(v,lo,hi):
    d=np.median(np.diff(v))
    l=np.maximum(lo,v-d/2)
    r=np.minimum(hi,v+d/2)
    w=np.maximum(0,r-l)
    m=np.where(w>0,w*(l+r)/2,0)
    return w,m

for limits in ([(420,454),(405,450)],[(405,454)]*2,[(410,450)]*2,[(420,450)]*2,[(400,460)]*2):
    moments=[];flux=[]
    for v,s,(lo,hi) in zip(x,y,limits):
        w,m=interval_weights(v,lo,hi)
        flux.append(w@s)
        moments.append((m@s)/(w@s))
    print("windows",limits,"flux mJy km/s",*[round(z,3) for z in flux],"centroids",*[round(z,3) for z in moments],"delta",round(moments[0]-moments[1],4))

from scipy.optimize import brentq
def match_noise(i,target):
    v=x[i]
    w,_=interval_weights(v,*windows[i])
    d=np.abs(np.arange(len(v))[:,None]-np.arange(len(v)))
    return brentq(lambda rho: noise[i]*np.sqrt(w @ (rho**d) @ w)-target,-.65,.85)
rv=match_noise(0,5.7)
# FAST's displayed 15 mJy km/s uncertainty is not known to be all statistical.
# Vary assigning 0 or 5% of its measured flux to a calibration term.
rf=[match_noise(1,15.),match_noise(1,np.sqrt(15**2-8**2))]
for r in rf:
    print("flux-matched AR1",round(rv,5),round(r,5))
    for bg in (0,1,2):
        d,s,t,p,b=calc(prepare([rv,r]),bg)
        print(" calibrated",bg,*(round(v,5) for v in [d,s,t,p]))
# Match the same integrated variances with a second covariance family.
weights=[interval_weights(x[i],*windows[i])[0] for i in range(2)]
for fs in (15,np.sqrt(15**2-8**2)):
    a=[]
    for i,target in enumerate((5.7,fs)):
        w=weights[i]; t=np.arange(len(w)); m=abs(t[:,None]-t[None,:])
        s1=w @ np.select([m==1,m==2],[2/3,1/6]) @ w
        lam=((target/noise[i])**2-w@w)/s1
        assert 0<lam<1
        a.append(1-lam)
    print("flux-matched Hanning white fractions",list(map(lambda x:round(x,5),a)))
    for bg in (0,1,2):
        d,s,t,p,b=calc(prepare(a,"hanning"),bg)
        print(" calibrated",bg,*(round(v,5) for v in [d,s,t,p]))

if "--bootstrap" in sys.argv[2:]:
    sim=prepare([rv,rf[0]])
    xx,yy,L=sim
    pooled=fitter(sim,common=True,bg=0)
    mu,s0,s1,A0,A1=pooled[0]
    fitted=[model(j,xx[j],mu,v,A,0,0) for j,(v,A) in enumerate(((s0,A0),(s1,A1)))]
    rng=np.random.default_rng(13510039)
    observed=calc(sim,0)[2]
    n=512; exceed=0
    for k in range(n):
        draw=[f+M@rng.normal(size=len(f)) for f,M in zip(fitted,L)]
        exceed+=calc((xx,draw,L),0)[2] >= observed
    print("conditional Gaussian bootstrap",exceed,n,"p",(exceed+1)/(n+1))
