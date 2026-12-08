"""Native IRAS samples and measured two-dimensional scan tracks, 60 um."""
from profile_scans_shim import *
import json
from scipy.optimize import differential_evolution
from scipy.special import expit
from scipy.signal import correlate
from numpy.linalg import lstsq
from datetime import datetime
from glob import glob

Dp=json.load(open("geometry.json"))
native=[]
galaxy=np.array([32.56,4.34])/60
for nm,t,e,_,_,_,_ in S:
   pat='native/'+nm.replace('_srcfit','_offset')
   fn=Path(pat)
   x,y=np.loadtxt([r for r in fn.read_text().splitlines() if r.strip() and r.strip()[0] in '0123456789-'])[:,:2].T
   # Approximate linear raw (W m^-2) -> output Jy conversion, same for all scans.
   y=y*3.83e13
   hm,f,c,co,err,l=Dp[nm]; hm=np.array(hm)
   cal_noise=float(re.search(r"^\\sigma\s*=\s*([^\n]+)",Path("scan-tables/"+nm).read_text(),re.M)[1])
   native.append((t,x,y,np.asarray(f),np.asarray(c),co,l,np.linalg.norm(hm[1]),cal_noise))
def make(fwhm,window,order,mode):
    mats=[];ys=[];sig=[];epoch=[]
    for t,x,y,f,c,co,l,scale,cal_noise in native:
        keep=abs(x)<=window;x=x[keep];y=y[keep]
        d=np.array([(x/window)**i for i in range(order+1)]).T
        off=abs(x)>10
        base=d@lstsq(d[off],y[off],rcond=None)[0]
        er=y-base
        if np.sum(off)<=order:raise ValueError()
        mad=1.4826*np.median(np.abs(er[off]-np.median(er[off])))
        noise=max(mad,0.7*np.std(er[off]),cal_noise)
        if mode=='ar':
            cond=(off[1:]&off[:-1]);u=np.clip(er,-2.5*noise,2.5*noise)
            rho=np.clip(np.corrcoef(u[1:][cond],u[:-1][cond])[0,1],-.6,.85)
            def W(a):
                a=a.copy()
                a[1:] -= rho*a[:-1]
                a[0]*=np.sqrt(1-rho**2)
                return a/(noise*np.sqrt(1-rho**2))
        elif mode=='white':
            def W(a):return a/noise
        else:raise ValueError()
        X=W(y);Q,_=np.linalg.qr(W(d));X-=Q@(Q.T@X)
        mats.append((x,X,Q,np.column_stack([W(np.exp(-4*np.log(2)*(x-u)**2/fwhm**2)) for u in w_grid])))
        epoch.append(0 if t<2 else 1 if t<30 else 2)
    return mats,np.asarray(epoch)
def analysis(fwhm=1.35,wd=4.5,edge=.30,window=40,order=1,mode='ar',train=None,verbose=False,tau=0,detector=False):
    mat,g=make(fwhm,window,order,mode);L=np.ones(12,dtype=bool)
    if train is not None:L=g!=train
    H=[]
    det=np.asarray([int(nm.split("_")[3]) for nm,*_ in S])
    basew=np.array([(.67 if n==12 else .61 if n==38 else 1.) if detector else 1. for n in det])
    for x,Y,Q,mat1 in mat:
        P=mat1-Q@(Q.T@mat1);H.append((P.T@Y,np.sum(P**2,axis=0)))
    def eval(p,v,di=0):
        p=np.broadcast_to(p,(12,2)).copy()
        if di>0:p+=(-vdelta/di)*G+T[:,None]*v
        h=[];k=[];xx=[];cc=[]
        for xy,(nm,t,e,f,c,k0,dt) in zip(p,S):
            B,F,C,o,err,l=Dp[nm]
            sc=np.linalg.norm(B[1]);a=(xy@np.asarray(F)-l)/sc;h.append(a);cc.append(xy@np.asarray(C)-o)
        h=np.asarray(h);cc=np.asarray(cc)
        v0=np.array([np.interp(a,w_grid,Q1[0]) for a,Q1 in zip(h,H)])
        v1=np.array([np.interp(a,w_grid,Q1[1]) for a,Q1 in zip(h,H)])
        z=np.zeros_like(cc)
        if wd>0:
            if edge>0:
                if edge>1.0:z=np.exp(-4*np.log(2)*(cc/wd)**2)
                else:z=expit((wd*basew/2-abs(cc))/edge)
            else:z=(abs(cc)<=wd*basew/2).astype(float)
        else:z=np.ones(12)
        return v0,v1,z
    def fit(params,kind,fixA=None):
        isstatic=kind in ['static','galaxy'];p=np.array(params[:2]) if kind!='galaxy' else galaxy
        if isstatic: v0,v1,z=eval(p,[0,0])
        else:v0,v1,z=eval(p,params[2:4],params[4])
        q,b=v0*z,v1*z*z
        uu=np.sum(b[L])
        F=max(0,np.sum(q[L])/uu) if uu>1.e-10 else 0
        if tau:
            F=float(params[-1])
        if fixA is not None:F=fixA
        if wd<0:
            # Conservatively let each scan have independent amplitudes.
            sim=np.maximum(v0,0)**2/v1
            return sim,np.abs(v0)/v1
        sim=2*F*q-F*F*b
        if tau:
            vat=(tau*F)**2
            sim+= vat*(q-F*b)**2/(1+vat*b)-np.log1p(vat*b)
        return sim,F
    rr=3
    def sol(kind):
        box=[(-rr,rr)]*2
        if kind=='move':
            box += [(-3.3,3.3),(-3.3,3.3),(500,700)]
        if tau:box += [(0,0.9)]
        r=min([differential_evolution(lambda z:-np.sum(fit(z,kind)[0][L]),box,seed=seed,popsize=15,tol=.00008,polish=True) for seed in [17, 912, 1973]],key=lambda z:z.fun)
        zz,F=fit(r.x,kind)
        return (float(np.sum(zz[L])),F,r.x,float(np.sum(zz[~L])))
    st=sol('static');mv=sol('move')
    a,f=fit([0, st[1]],'galaxy')
    print(fwhm,wd,edge,window,order,mode,train,tau,detector,*[round(x,2) for x in (st[0],mv[0],sum(a[L]),st[3],mv[3])],np.round(st[2],3),np.round(mv[2],3),flush=True)
    if verbose:
        print('constant fluxes',st[1],mv[1],f,'stationary gain',st[0]-mv[0],flush=True)
    return st,mv


if __name__=='__main__':
 for det in [False,True]:
  for tau in [0,.16,.28,.45]:
    analysis(1.35,4.5,.30,mode='ar',tau=tau,detector=det,verbose=True)
 for k in range(3):
    analysis(1.35,4.5,.30,mode='ar',train=k,tau=.28,detector=True,verbose=True)
