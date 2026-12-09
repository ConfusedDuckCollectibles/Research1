"""Full-sky Gaussian harmonic models with the same mean Planck TT spectrum."""
import argparse
import math
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.integrate import quad
from scipy.special import eval_legendre
from scipy.stats import chi2

def gram(ell, angle=60.0):
    """D_l convention: C(theta)=sum D_l (2l+1)/(2l(l+1)) P_l(cos theta)."""
    v, w=leggauss(int(ell[-1])+1)
    top=np.cos(np.deg2rad(angle))
    x = (top+1)/2*v + (top-1)/2
    w=w*(top+1)/2
    fac=(2*ell+1)/(2*ell*(ell+1))
    p=legvander(x,int(ell[-1]))[:,ell]*fac
    G=p.T@(p*w[:,None])
    for i,j in [(0,0),(0,1),(0,2),(1,1),(2,4),(0,len(ell)-1),(len(ell)-1,len(ell)-1)]:
        a,b=ell[i],ell[j]
        direct=quad(lambda x:eval_legendre(a,x)*eval_legendre(b,x),-1,top,
                    epsabs=1e-12, limit=400)[0]*fac[i]*fac[j]
        assert abs(G[i,j]-direct)<8e-15
    return G

def models(x,y,d):
    C=[]
    for rho in (0,.35,.7,.9,1.):
        z=y.copy()
        z[:,:5]=rho*x+math.sqrt(1-rho*rho)*y[:,:5]
        C.append((f"marginals fixed rho={rho:g}",d[0]*np.mean(x*x,axis=1),d[1]*np.mean(z*z,axis=1),5,7,5*rho*rho))
    for k in (1,2,3,5):
        xx=d[0]*np.mean(x[:,:k]**2,axis=1)
        zz=d[1]*np.mean(y[:,:k]**2,axis=1)
        C.extend([(f"rank {k} independent",xx,zz,k,k,0),(f"rank {k} shared",xx,xx*d[1]/d[0],k,k,k)])
    for eta in (.01,.05,.1,.2,.5):
        aa=5-4*eta; bb=7-6*eta
        u=d[0]*(aa*x[:,0]**2+eta*np.sum(x[:,1:]**2,axis=1))/5
        v=d[1]*(bb*y[:,0]**2+eta*np.sum(y[:,1:]**2,axis=1))/7
        k=25/(aa*aa+4*eta*eta); l=49/(bb*bb+6*eta*eta)
        C.append((f"low rank one plus {eta:g} SI",u,v,k,l,0))
    C.extend([
        ("fixed D2 common-mask",np.full(len(x),121.3),d[1]*np.mean(y*y,axis=1),0,7,0),
        ("fixed D3 common-mask",d[0]*np.mean(x*x,axis=1),np.full(len(x),344.8),5,0,0),
        ("fixed both common-mask",np.full(len(x),121.3),np.full(len(x),344.8),0,0,0),
        ("fixed both QML",np.full(len(x),225.895),np.full(len(x),936.92),0,0,0),
    ])
    return C

def test(theory, draws, seed=20261209, maxell=100, ref1=1388.):
    ell=np.arange(2,maxell+1)
    d=np.asarray(theory[:len(ell)])
    G=gram(ell)
    base=d@G@d
    ref2=6776.
    print(f"Planck full-sky mean spectrum S (L={maxell}) = {base:.3f}; thresholds = {ref1:.0f}, {ref2:.0f} uK^4.")
    print(f"RNG seed {seed}, draws per model {draws}")
    rows={}
    D2,D3=d[:2]
    rng_high=np.random.default_rng(seed)
    rng_low=np.random.default_rng(seed+1)
    cross=np.zeros((2,2),np.int64)
    for i in range(0,draws,10000):
        n=min(10000,draws-i)
        df=2*ell[2:]+1
        h=rng_high.chisquare(df,size=(n,len(df)))/df*d[2:]
        Hi=np.sum((h@G[2:,2:])*h,axis=1)
        a,b=(h@G[2:,:2]).T
        x=rng_low.standard_normal((n,5));y=rng_low.standard_normal((n,7))
        base2=D2*np.mean(x*x,axis=1)
        base3=D3*np.mean(y*y,axis=1)
        for name,u,v,k,l,ov in models(x,y,d):
            S=Hi+2*(a*u+b*v)+G[0,0]*u*u+2*G[0,1]*u*v+G[1,1]*v*v
            ct=rows.setdefault(name,np.zeros(4))
            ct[:3]+=np.count_nonzero(S<=ref1),np.count_nonzero(S<=ref2),S.sum()
            md=np.array([u[0],v[0],*d[2:]]) if name.startswith("fixed both") else d.copy()
            if name=="fixed D2 common-mask":md[0]=121.3
            if name=="fixed D3 common-mask":md[1]=344.8
            mean=md@G@md+np.dot(G.diagonal()[2:],2*d[2:]**2/df)
            if k:mean+=G[0,0]*2*D2**2/k
            if l:mean+=G[1,1]*2*D3**2/l
            if k and l:mean+=2*G[0,1]*2*D2*D3*ov/(k*l)
            ct[3]=mean
            if name=="marginals fixed rho=0":
                low=(base2<=121.3)&(base3<=344.8)
                for j,cond in enumerate((low,~low)):
                    cross[j,0]+=cond.sum();cross[j,1]+=(cond&(S<=ref1)).sum()
    print(f"Model                             tail{ref1:.0f}     tail6776    avg Monte Carlo    avg analytic")
    for name,(b1,b2,sm,an) in rows.items():
        print(f"{name:32}  {100*b1/draws:9.4f}%   {100*b2/draws:8.4f}%    {sm/draws:13.1f}    {an:12.1f}")
        assert abs(sm/draws-an) < .045*an+5, (name,sm/draws,an)
    p=chi2.cdf(5*121.3/D2,5)*chi2.cdf(7*344.8/D3,7)
    print(f"SI C2 and C3 at or below observed cut-sky powers: analytic {100*p:.4f}%")
    print(f"Among SI low-S skies, both individually at or below observed powers: {cross[0,1]}/{cross[:,1].sum()} = {100*cross[0,1]/cross[:,1].sum():.2f}%")
    print(f"Among SI skies with both low powers, low S: {cross[0,1]}/{cross[0,0]} = {100*cross[0,1]/cross[0,0]:.2f}%")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("theory")
    p.add_argument("--draws",type=int,default=1_000_000)
    p.add_argument("--seed",type=int,default=20261209)
    p.add_argument("--maxell",type=int,default=100)
    p.add_argument("--threshold",type=float,default=1388.)
    args=p.parse_args()
    X=np.loadtxt(args.theory)
    assert np.array_equal(X[:args.maxell-1,0],np.arange(2,args.maxell+1))
    test(X[:,1],args.draws,args.seed,args.maxell,args.threshold)
