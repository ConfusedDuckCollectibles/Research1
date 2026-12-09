"""Linear Gaussian nested-split null sensitivity, not a DESI data reanalysis."""
from math import erfc, sqrt
import numpy as np

def model(b, p, n0=1, f=None):
    b=np.array(b,dtype=float)
    f=np.full(len(b),1/len(b)) if f is None else np.array(f)
    assert b.shape==f.shape and np.isclose(f.sum(),1)
    masks=np.arange(len(b))[None,:] <= np.arange(len(b)-1)[:,None]
    F=masks@f
    W=np.where(masks,(f[None,:]/F[:,None]),-(f[None,:]/(1-F[:,None])))
    S=(W*(n0/f)[None,:])@W.T
    d=W@b
    bbar=f@b
    Y=p*bbar*bbar+n0
    C0=Y*S/2
    C=C0+(p*n0/2)*np.outer(d,d)
    popvar=f@((b-bbar)**2)
    cap=1+p*popvar/Y
    assert np.isclose(d@np.linalg.solve(S,d),popvar/n0)
    opt=np.linalg.solve(S,d) if popvar else np.ones(len(d))
    assert np.isclose((opt@C@opt)/(opt@C0@opt),cap)
    return C,C0,cap,W,S,d,Y,opt,f

def complex_norm(rng,n,sd=1):
    return (rng.normal(size=n)+1j*rng.normal(size=n))*sd/sqrt(2)

def simulate(b, p):
    b=np.array(b)
    C,C0,cap,W,S,d,Y,opt,f=model(b,p)
    rng=np.random.default_rng(38101)
    m=250_000
    matter=complex_norm(rng,m,sqrt(p))
    noise=complex_norm(rng,(m,len(f)),np.sqrt(1/f))
    X0=matter[:,None]*(f@b)+noise
    X=matter[:,None]*b[None,:]+noise
    # Independent covariance checks using raw tracer draws and bright/faint
    # products; compare both isotropic-mark and physical-mark variances.
    mask=(W>0)*f[None,:]
    bright=mask/mask.sum(axis=1)[:,None]
    faint=(f[None,:]-mask)/(1-mask.sum(axis=1))[:,None]
    I0=np.imag((X0@bright.T)*np.conj(X0@faint.T))
    I=np.imag((X@bright.T)*np.conj(X@faint.T))
    mc=np.array([(I0@opt).var(),(I@opt).var()])
    target=np.array([opt@C0@opt,opt@C@opt])
    assert np.allclose(mc,target,rtol=.025)
    # At fixed Y, split residual covariance changes by the same rank-one factor.
    hh=2+1j
    d0=complex_norm(rng,(m,W.shape[0]))@np.linalg.cholesky(S).T
    d1=d0+complex_norm(rng,m,sqrt(p/Y))[:,None]*d
    i0=np.imag(d0*hh.conjugate())
    i1=np.imag(d1*hh.conjugate())
    conditional=(i1@opt).var()/(i0@opt).var()
    assert abs(conditional-cap)<.025*cap
    print(f"Generic draw, P=1: sigma ratio exact={sqrt(cap):.4f}, raw tracer MC={sqrt(mc[1]/mc[0]):.4f}, fixed-parent MC={sqrt(conditional):.4f}")

def main():
    # Algebraic checks across nonuniform fractions, biases and strengths.
    rng=np.random.default_rng(821)
    for _ in range(40):
        f=rng.dirichlet(np.ones(5)*2)
        model(rng.uniform(.7,2.2,5),10**rng.uniform(-2,2),f=f)
    print("Model-limited maximum sigma inflation; brightest quintile contrast r; high-density limit")
    A=.0+1.01
    centered=(A-.077)/.257
    print(f"Scatter ratio from printed A and sigma A/sigma={A/.257:.3f}")
    print(f"Centered Gaussian z={centered:.3f}; one-sided Gaussian p={erfc(centered/sqrt(2))/2:.6f}")
    print(f"Permutation rank-tail p (+1 convention)={(3+1)/(20000+1):.6f}")
    for r in [1,1.5,2,3,4]:
        cv=.4*(r-1)/(.8+.2*r)
        print(f"r={r:3.1f}: inflation <= {sqrt(1+cv*cv):.4f}; centered z >= {centered/sqrt(1+cv*cv):.3f}")
    for target in [3.5,3.0]:
        cv=sqrt((centered/target)**2-1)
        r=(.4+.8*cv)/(.4-.2*cv)
        print(f"One bright quintile requires r >= {r:.3f} to reach z={target:.1f} via this term alone (ideal limit)")
    simulate([2,1,1,1,1],1)

if __name__=="__main__":
    main()
