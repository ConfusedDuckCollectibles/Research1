"""Eyeball-proof pilot: fit identical models to actual 60 micron scans."""
from pathlib import Path
from datetime import datetime,date
import csv,math,re,numpy as np
from scipy.optimize import differential_evolution
from scipy.ndimage import gaussian_filter1d
from scipy.linalg import solve
from scipy.interpolate import CubicSpline
from scipy.stats import norm
eps=np.deg2rad(23.439291111);a,b=np.deg2rad([35.7408333333,-48.5124722222])
U=np.array([-np.sin(a),np.cos(a),0])
V=np.array([-np.cos(a)*np.sin(b),-np.sin(a)*np.sin(b),np.cos(b)])
R=np.array([[1,0,0],[0,np.cos(eps),-np.sin(eps)],[0,np.sin(eps),np.cos(eps)]])
raw=Path('earth-horizons.txt').read_text().split('$$SOE')[1].split('$$EOE')[0]
ep=np.array([[float(y) for y in row[2:5]] for row in csv.reader(raw.strip().splitlines())])
eph=CubicSpline(np.arange(len(ep)),ep,axis=0)
def scan(path):
    text=path.read_text();h=dict(re.findall(r'^\\([a-z0-9_]+)\s*=\s*([^\n]+)$',text,flags=re.M))
    time=datetime.strptime(' '.join(h['utcs_start'].split()),'%m/%d/%y %H:%M:%S.%f')
    t=(time-datetime(1983,6,26)).total_seconds()/86400
    v=eph(t)@R.T
    alpha=np.deg2rad(float(h['pa']))
    along=np.array([np.sin(alpha),np.cos(alpha)])
    cross=np.array([np.cos(alpha),-np.sin(alpha)])
    data=np.array([[float(x) for x in l.split()[:2]] for l in text.splitlines() if l.strip() and l.strip()[0] in '-0123456789'])
    return path.name,t,np.array([v@U,v@V]),along,cross,float(h['cross_scan']),data
S=[scan(p) for p in Path('band4').glob('*_srcfit.tbl')];S.sort(key=lambda s:s[1])
assert len(S)==14
G=np.asarray([s[2] for s in S]);G-=G[0]
T=np.array([s[1]-S[0][1] for s in S])/365.25
A=np.asarray([s[3] for s in S]);C=np.asarray([s[4] for s in S]);K=np.asarray([s[5] for s in S])
w_grid=np.linspace(-10,10,1001)
groups=np.array([0 if t<.02 else 1 if t<.11 else 2 for t in T])
def make(phase,step,fwhm,cov):
    score=[];ss=[];sk=[]
    for nm,t,e,a,c,k,data in S:
        X=data[(np.abs(data[:,0])<=52)&np.isfinite(data[:,1])][phase::step]
        x,y=X.T
        # Robust off-target noise. All profiles see same per-scan background fit.
        off=abs(x)>10
        d=np.array([np.ones(len(x)),x]).T
        dy=y-d@np.linalg.lstsq(d[off],y[off],rcond=None)[0]
        mad=1.4826*np.median(np.abs(dy[off]-np.median(dy[off])))
        if cov:
            # Off-target adjacent-sample autocorrelation, winsorized; minimum shrinkage.
            zz=np.clip(dy,-3*mad,3*mad)
            nse=[]
            for lag in (1,2,3,4):
                good=off[lag:]&off[:-lag]
                nse.append(np.sum(zz[lag:][good]*zz[:-lag][good])/np.sqrt(np.sum(zz[lag:][good]**2)*np.sum(zz[:-lag][good]**2)))
            B=np.eye(len(x))*(mad**2)
            for lag,r in enumerate(nse,1):
                u=max(-.35,min(.65,r))*(1-lag/5)*.65
                B+=mad**2*u*(np.eye(len(x),k=lag)+np.eye(len(x),k=-lag))
            L=np.linalg.cholesky(B)
            whiten=lambda z:solve(L,z,assume_a='gen')
        else:whiten=lambda z:z/mad
        d=whiten(d)
        Q,_=np.linalg.qr(d)
        W=whiten(y);W-=Q@(Q.T@W)
        P=np.exp(-4*np.log(2)*(x[:,None]-w_grid[None,:])**2/fwhm**2)
        P=whiten(P);P-=Q@(Q.T@P)
        ss.append(P.T@W);sk.append(np.sum(P*P,axis=0))
    return np.array(ss),np.array(sk)
vdelta=3437.74677
def evaluate(phase,step,fwhm,cov,sign,crosssign,model,haswidth):
    ss,sk=make(phase,step,fwhm,cov)
    def obj(z,d,details=False):
        x,y=z[:2];p=np.broadcast_to([x,y],(12,2)).copy()
        if model=='bound' and d>0:p+=(-vdelta/d)*G+T[:,None]*np.array(z[2:4])
        elif d>0:p+=(-vdelta/d)*G
        along=sign*np.sum(A*p,axis=1)
        s=np.asarray([np.interp(v,w_grid,h) for v,h in zip(along,ss)])
        k=np.asarray([np.interp(v,w_grid,h) for v,h in zip(along,sk)])
        if haswidth:
            h=(np.sum(C*p,axis=1)-crosssign*K)
            th=np.exp(-4*np.log(2)*(h/haswidth)**2)
            # One constant 60 micron flux for every scan; tapered detector response.
            gain=max(0,np.sum(s*th))**2/np.sum(k*th**2)
            if details:return [gain,np.sum(s*th)/np.sum(k*th**2),along,h]
        else:
            gain=np.sum(np.maximum(s,0)**2/k)
            if details:return [gain,np.maximum(s,0)/np.sqrt(k),along]
        return -gain
    def solvefor(d):
        box=[(-2.5,2.5)]*2
        if model=='bound' and d!=0:box += [(-3,3),(-3,3)]
        if d<0:
            box+=[(500,700)]
            ff=lambda x:obj(x[:-1],x[-1])
        else:ff=lambda x:obj(x,d)
        zz=differential_evolution(ff,box,seed=271,popsize=10,tol=.0006,polish=True)
        return -zz.fun,zz.x
    st=solvefor(0);mv=solvefor(-1)
    print(phase,step,fwhm,cov,sign,crosssign,model,haswidth,round(st[0],3),round(mv[0],3),np.round(st[1],3),np.round(mv[1],3),flush=True)
if __name__=='__main__':
 for step in (4,6):
  for phase in range(step):
   for sign in (-1,1):
    for width in (0,4.5):
     for crosssign in ([1] if not width else [-1,1]):
      evaluate(phase,step,1.35,True,sign,crosssign,'bound',width)
