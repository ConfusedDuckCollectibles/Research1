"""Recompute the fixed-diagonal bulk-flow covariance sensitivity."""
import argparse
import hashlib
from pathlib import Path
import fitz
import numpy as np
from scipy.integrate import trapezoid
from scipy.optimize import minimize, LinearConstraint
from scipy.special import hyp2f1, spherical_jn
from scipy.stats import chi2, norm

R = np.arange(40., 201., 20.)
M = np.array([(33,340,130),(35,376,184),(40,292,128),(40,288,128),
 (49,408,108),(50,407,141),(50,292,130),(58,290,112),(70,243,116),
 (100,416,78),(100,257,44),(139,381,90),(150,387,70),(150,282,64),
 (173,428,165),(200,419,63)],float)  # Table A.1, arXiv:2612.07462v1

def load(path, sha):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == sha
    return fitz.open(path)

def consensus(repair=False):
    x,y,s=M.T.copy()
    if repair:
        a,b=np.where(x==49)[0][0],np.where(x==173)[0][0]
        s[a],s[b]=s[b],s[a]
    def kernel(a,b):
        return 204.**2*np.exp(-.5*((a[:,None]-b)/20.)**2)
    A=kernel(x,x)+np.diag(s*s)
    K=kernel(R,x)
    return 371.+K@np.linalg.solve(A,y-371), kernel(R,R)-K@np.linalg.solve(A,K.T)

def measure(doc):
    p = doc[5]
    # Figure 1 vector coordinates, center and one-sigma box of the purple series.
    rows = []
    for q in p.get_drawings():
        a = q['rect']
        if q['type']=='s' and q['color']==(128/255.,0.,128/255.):
            match=True
        else:
            match=(q['type']=='s' and q['color'] is not None
                   and np.allclose(q['color'],(128/255.,0.,128/255.),atol=1e-6))
        if match and 70<a.x0<172 and a.y0>105 and 0.01<a.height<15:
            rows.append((a.x0, (197.09969-(a.y0+a.y1)/2)*100/19.54877, a.height*50/19.54877))
    b=np.array(sorted(rows))
    assert np.max(np.abs((b[:,0]-66.02533)*20/11.478067+20-R)) < .01
    return b[:,1],b[:,2]

def original(doc):
    # Published earlier analysis, Figure 9 bottom-right, log-radius axis.
    dashed=None
    for q in doc[9].get_drawings():
        a=q['rect']
        if q['color']==(0.,0.,1.) and q['type']=='s' and len(q['items'])==14 and a.x0>300 and a.width>170 and a.y0>250:
            assert dashed is None
            dashed=q['items']
    assert dashed is not None
    a=[row[1] for row in dashed]+[dashed[-1][2]]
    radius=np.rint(20*2**((np.array([x for x,y in a])-303.6847839)/56.794281))
    return np.array([(320.5293579-y)/.1326812 for r,(x,y) in zip(radius,a) if r in R])

def linear(kmin, samples=20001):
    # No-wiggle Eisenstein-Hu, near HugeMDPL parameters. k in h/Mpc.
    h,om,ob,ns,s8=.6777,.307115,.048206,.96,.8228
    k=np.geomspace(1e-5,20,samples)
    snd=44.5*np.log(9.83/(om*h*h))/np.sqrt(1+10*(ob*h*h)**.75)
    alpha=1-.328*np.log(431*om*h*h)*ob/om+.38*np.log(22.3*om*h*h)*(ob/om)**2
    gamma=om*h*(alpha+(1-alpha)/(1+(.43*k*h*snd)**4))
    q=k*(2.7255/2.7)**2/gamma
    L=np.log(2*np.e+1.8*q)
    C=14.2+731/(1+62.5*q)
    p=k**ns*(L/(L+C*q*q))**2
    def W(z): return 3*spherical_jn(1,z)/z
    p*=s8*s8/(trapezoid(k*k*p*W(8*k)**2,k)/(2*np.pi**2))
    # Explicitly insert the finite-box cut to avoid grid-dependent boundaries.
    if k[0]<kmin:
        first=k.searchsorted(kmin)
        p=np.r_[np.interp(kmin,k,p),p[first:]]
        k=np.r_[kmin,k[first:]]
    w=W(R[:,None]*k)
    return (100*om**.55)**2/(6*np.pi**2)*trapezoid(p*w[None,:,:]*w[:,None,:],k,axis=-1)

def moments(P):
    scale=np.sqrt(P.diagonal())
    outer=np.outer(scale,scale)
    rho=np.clip(P/outer,-1,1)
    mean=np.sqrt(8/np.pi)*scale
    S=outer*(8/np.pi)*(hyp2f1(-.5,-.5,1.5,rho*rho)-1)
    assert np.allclose(S.diagonal(), (3-8/np.pi)*scale**2, rtol=2e-12)
    return mean,S

def q(d,C):
    return float(d@np.linalg.solve(C,d))

def score_rows(d,C):
    L=np.linalg.cholesky(C)
    z=np.linalg.solve(L,d.T).T
    return np.sum(z*z,axis=1)

def sharp(d,S,s):
    # Feasible contest between latent signal residual and worst unknown
    # covariance with fixed marginal variances. Scaled u is in sigma units.
    G=np.linalg.inv(S)
    K=np.vstack((np.c_[np.eye(len(s)),-np.ones(len(s))],np.c_[-np.eye(len(s)),-np.ones(len(s))]))
    def f(a):
        r=d-s*a[:-1]
        return r@G@r+a[-1]**2, np.r_[-2*s*(G@r),2*a[-1]]
    o=minimize(f,np.zeros(len(s)+1),jac=True,method='SLSQP',
          constraints=LinearConstraint(K,-np.inf,0),options={'ftol':1e-11,'maxiter':1000})
    u=o.x[:-1]; t=max(np.max(np.abs(u)),o.x[-1]); v=u/t
    rho=np.outer(v,v)+np.diag(1-v*v)
    E=np.outer(s,s)*rho
    upper=q(d,S+E)
    w=G@(d-s*u)
    lower=2*d@w-w@S@w-np.sum(np.abs(s*w))**2
    assert np.allclose(E.diagonal(),s*s) and np.linalg.eigvalsh(E).min()>-1e-8
    assert abs(upper-lower)<5e-5
    return E, lower, upper

def run(args):
    first=load(args.december,"745b2c7d1ad57062ba438b16011cac17f89591700b0c9953808fe80a3cc76d25")
    prev=load(args.march,"7f82e7fae0818485e9aa98446026ab8326833c0f5f347b6ed552d48ee93d5ea6")
    y,s=measure(first); prior=original(prev); j=list(R).index(140.)
    print(f"140 h^-1 Mpc: December {y[j]:.2f} ± {s[j]:.2f}; March corrected center {prior[j]:.2f} km/s")
    shellvar=s*s*(R/100)**6
    assert np.all(np.diff(shellvar)>0)
    shell=np.minimum.outer(shellvar,shellvar)/np.outer((R/100)**3,(R/100)**3)
    A=np.tril(np.ones((len(R),len(R))))/(R[:,None]/100)**3
    assert np.allclose(shell,(A*np.diff(np.r_[0,shellvar]))@A.T)
    obs,C=consensus()
    fixed,F=consensus(repair=True)
    assert abs(obs[-1]-416.50)<.03
    for kmin in (0,2*np.pi/4000):
        P=linear(kmin); Pf=linear(kmin, 40001)
        assert np.max(np.abs(P-Pf))<.03
        mu,S=moments(P)
        best,lo,hi=sharp(y-mu,S,s)
        print(f"kmin={kmin:.6f}, min Q certified: [{lo:.4f}, {hi:.4f}]")
        gen=np.random.default_rng(12122304)
        v=gen.standard_normal((args.draws,3,len(R))) @ np.linalg.cholesky(P).T
        amplitudes=np.linalg.norm(v,axis=1)
        del v
        assert np.max(np.abs(amplitudes.mean(axis=0)-mu)/np.sqrt(S.diagonal()))<.013
        assert np.max(np.abs((np.cov(amplitudes,rowvar=False)-S)/np.outer(np.sqrt(S.diagonal()),np.sqrt(S.diagonal()))))<.023
        cases=[
          ("December diagonal",y,np.diag(s*s)),
          ("December nested-shell proxy",y,shell),
          ("December smooth corr + nugget",y,np.outer(s,s)*.8*np.exp(-.5*((R[:,None]-R)/40)**2)+np.diag(.2*s*s)),
          ("December min-Q covariance witness",y,best),
          ("March center, December diagonal (sensitivity)",prior,np.diag(s*s)),
          ("Literature GP diagonal",obs,np.diag(C.diagonal())),
          ("Literature GP full covariance",obs,C),
          ("Corrected literature GP diagonal",fixed,np.diag(F.diagonal())),
          ("Corrected literature GP full covariance",fixed,F),
        ]
        for name,data,E in cases:
            T=q(data-mu,S+E)
            eps=gen.standard_normal(amplitudes.shape)
            # Eigenvalue square root also accepts singular extremal covariance.
            w,U=np.linalg.eigh(E)
            eps=(eps*np.sqrt(np.maximum(w,0)))@U.T
            count=np.count_nonzero(score_rows(amplitudes+eps-mu,S+E)>=T)
            p=(count+1)/(args.draws+1)
            print(f"{name}: Q={T:.3f}; normal equivalent z={norm.isf(chi2.sf(T,9)/2):.3f}; "
                  f"simulation p={p:.6f} (SE~{np.sqrt(p*(1-p)/args.draws):.6f})")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("december"); p.add_argument("march")
    p.add_argument("--draws",type=int,default=750000)
    run(p.parse_args())
