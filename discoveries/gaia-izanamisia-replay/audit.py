"""Figure-derived Gaia DR4 0826 point-lens fit; Python, NumPy and SciPy."""
import json
from itertools import product
import numpy as np
from scipy.optimize import least_squares

SOURCE_ID='4511290951726598656'
RA_DEC=(281.488209538151,16.96680868263056)
CATALOG_PM=(-2.0968877491892646,-8.026866950103065)
CATALOG_PARALLAX=-0.08825108534271905
KAPPA=8.144
def rows(path): return np.loadtxt(path,delimiter=',',skiprows=1).T
year,w,ew,published_fit,agis=rows('astvector.csv')
gyear,g,eg,g_published_r=rows('photvector.csv')
scan=np.loadtxt('rawdir.csv',delimiter=',')
pf=np.loadtxt('earth-parallax.csv',delimiter=',',skiprows=1)
pa,pg=pf[:,:2],pf[:,2:]
dt=year-2017.5
af=np.sum(scan*pa,axis=1)
A=np.column_stack((scan,scan*dt[:,None],af))
catalog=np.r_[0.,0.,CATALOG_PM,CATALOG_PARALLAX]
assert np.max(np.abs(A@catalog-agis)) < .002
assert np.allclose(np.linalg.norm(scan,axis=1),1)
def fit(x,y,s):return np.linalg.lstsq(x/s[:,None],y/s,rcond=None)[0]
def geometry(p,t,pf):
    u0,t0,logte,phi,piE=p
    v=np.array([np.cos(phi),np.sin(phi)])
    return ((t-t0)*(365.25/np.exp(logte)))[:,None]*v+u0*np.array([-v[1],v[0]])-piE*pf
def evaluate(p,a,b,wa=w,ga=g,mass=None):
    u=geometry(p,year,pa)
    v=geometry(p,gyear,pg)
    t=np.sum(scan*u,axis=1)/(2+np.sum(u*u,axis=1))
    r=np.linalg.norm(v,axis=1)
    dg=-2.5*np.log10((r*r+2)/(r*np.sqrt(r*r+4)))
    if mass is None:
        X=np.column_stack((A,t))
        coeff=fit(X[a],wa[a],ew[a])
        aw=X@coeff
    else:
        theta=mass*KAPPA*p[-1]
        coeff=np.r_[fit(A[a],(wa-theta*t)[a],ew[a]),theta]
        aw=A@coeff[:-1]+theta*t
    g0=np.average((ga-dg)[b],weights=1/eg[b]**2)
    gg=dg+g0
    res=np.r_[((aw-wa)/ew)[a],((gg-ga)/eg)[b]]
    return res,coeff,g0,aw,gg
full=np.ones(len(w),bool); fullg=np.ones(len(g),bool)
def best(mode,a=full,b=fullg,seeds=None,mass=None,nop=False,wa=w,ga=g):
    lower=[.005 if mode>0 else -3,2015.75,np.log(20),-10,0]
    upper=[3 if mode>0 else -.005,2017.50,np.log(400),10,.8]
    if seeds is None:
        seeds=[[mode*.7,2016.65,np.log(108),phi,pi] for phi,pi in product(np.linspace(-np.pi,np.pi,7),[.06,.17])]
    if nop: lower[-1]=-1.e-13;upper[-1]=1.e-13
    solutions=[]
    for seed in seeds:
        s=np.clip(seed,np.array(lower)+1e-15,np.array(upper)-1e-15)
        f=least_squares(lambda p:evaluate(p,a,b,wa,ga,mass)[0],s,bounds=(lower,upper),max_nfev=260,
                        ftol=1e-10,xtol=1e-10,gtol=1e-9)
        d=evaluate(f.x,a,b,wa,ga,mass)
        if d[1][-1]>0:
            solutions.append((f,d))
    if not solutions:return None
    return min(solutions,key=lambda s:s[0].cost)
def summary(s):
    f,d=s
    u0,tm,log_te,phi,pi=f.x
    res,c,g0,_,_=d
    return dict(chi2=float(res@res),t0_year=tm,event_days=np.exp(log_te),theta_mas=c[-1],piE=pi,
                mass_solar=c[-1]/(KAPPA*pi) if pi>1.e-10 else None,u0=u0,angle=phi,g0=g0)
if __name__=='__main__':
    main=best(+1); alt=best(-1); x=main[0].x; ax=alt[0].x
    lensed=summary(main); alternative=summary(alt)
    print('joint',json.dumps(lensed),flush=True)
    print('opposite geometry',json.dumps(alternative),flush=True)
    print('AGIS transform max',max(abs(A@catalog-agis)),flush=True)
    print('published component scores',np.sum(((published_fit-w)/ew)**2),np.sum((g_published_r/eg)**2),flush=True)
    free_no_lens=np.sum(((A@fit(A,w,ew)-w)/ew)**2)
    print('astrometric refit, no lens',free_no_lens,flush=True)
    axseeds=[[ax[0],ax[1],ax[2],ax[3]+d,ax[4]] for d in [0.,-.8,.8]]
    xseeds=[[x[0],x[1],x[2],x[3]+d,x[4]] for d in [0.,-.8,.8]]
    profiles=[]
    for mass in [1,2,2.5,3,3.5,4,4.5,4.75,5,5.25,5.5,5.75,6,6.25,6.5,7,8,10]:
        choices=[best(+1,mass=mass,seeds=xseeds),best(-1,mass=mass,seeds=axseeds)]
        accepted=[ss for ss in choices if ss is not None]
        v=summary(min(accepted,key=lambda s:s[0].cost))
        profiles.append([mass,v['chi2']-lensed['chi2'],v['u0']])
    print('profile',json.dumps(profiles),flush=True)
    nopar={}
    for sign in [1,-1]:
        q=best(sign,nop=True)
        if q:
            nopar[sign]=summary(q)
            print('no annual parallax',sign,nopar[sign],flush=True)
    groups=np.split(np.arange(len(year)),np.flatnonzero(np.diff(year)*365.25>10)+1)
    gj=np.argmin(abs(gyear[:,None]-year[None,:]),axis=1)
    window=[]
    for j,group in enumerate(groups):
        a=~np.isin(np.arange(len(w)),group);b=~np.isin(gj,group)
        s=min((best(+1,a,b,[x]),best(-1,a,b,[ax])),key=lambda z:z[0].cost)
        v=summary(s)
        window.append([len(group),float(year[group].mean()),v['mass_solar'],v['chi2']])
    print('window10',json.dumps(window),flush=True)
    rest={}
    for key, a,b in [
        ('exclude_peak_30d',abs(year-x[1])>30/365.25,abs(gyear-x[1])>30/365.25),
        ('exclude_peak_60d',abs(year-x[1])>60/365.25,abs(gyear-x[1])>60/365.25),
        ('exclude_180d_after_peak',~((year>x[1])&(year<x[1]+180/365.25)),~((gyear>x[1])&(gyear<x[1]+180/365.25)))]:
        q=min((best(+1,a,b,xseeds),best(-1,a,b,axseeds)),key=lambda s:s[0].cost)
        rest[key]=[int(a.sum()),int(b.sum()),summary(q)]
    print('broad exclusion',json.dumps(rest),flush=True)
    with open('results.json','w') as out:json.dump(dict(lensed=lensed,alternative=alternative,no_lens_ast_chi2=free_no_lens,profile=profiles,no_microlensing_parallax=nopar,windows=window,broad_exclusions=rest),out,indent=2)
