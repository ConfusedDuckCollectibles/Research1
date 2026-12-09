"""Exact and Monte Carlo tails for coherent multipole amplitudes."""
import argparse
import math
import numpy as np
from scipy.integrate import quad
from scipy.stats import chi2
from tails import gram

def parity_exact(A,B,C,T):
    det=A*B-C*C
    assert det>0
    # x=g_even²; integrate over g_even>=0 under a half-normal law.
    stop=(B*T/det)**.25
    def kernel(g):
        x=g*g
        disc=max(0., B*T-det*x*x)
        lo=(-C*x-math.sqrt(disc))/B; hi=(-C*x+math.sqrt(disc))/B
        mass=chi2.cdf(max(hi,0),1)-chi2.cdf(max(lo,0),1)
        return math.sqrt(2/math.pi)*math.exp(-x/2)*mass
    return quad(kernel,0,stop,points=[min(stop,(T/A)**.25)],epsabs=3e-10,limit=200)[0]

def main(theory,draws,seed,maxell,T):
    ell=np.arange(2,maxell+1); n=2*ell+1
    d=np.loadtxt(theory)[:len(ell),1]
    G=gram(ell); S=d@G@d
    even=d*(ell%2==0); odd=d-even
    A=even@G@even; B=odd@G@odd; C=even@G@odd
    p=chi2.cdf(math.sqrt(T/S),1)
    p2=parity_exact(A,B,C,T)
    print(f"L={maxell}, threshold {T:.0f}, seed {seed}, N={draws}")
    print(f"Rank-one all multipoles: exact tail {100*p:.5f}%, mean {3*S:.3f}")
    print(f"Independent rank-one even and odd multipoles: exact tail {100*p2:.5f}%, mean {3*A+3*B+2*C:.3f}")
    print(f"Parity quadratic: A={A:.6f} B={B:.6f} C={C:.6f}")
    cases=[(0.,False),(0.,True),(.05,False),(.05,True),(.2,False),(.2,True)]
    counts=np.zeros((len(cases),2))
    rg=np.random.default_rng(seed)
    for i in range(0,draws,10000):
        z=min(10000,draws-i)
        g=rg.normal(size=(z,1));h=rg.normal(size=(z,1))
        eps=rg.normal(size=(z,len(ell)))
        rest=rg.chisquare(n-1,size=(z,len(ell)))
        for j,(eta,parity) in enumerate(cases):
            common=(np.where(ell%2==0,g,h) if parity else g)
            U=((np.sqrt((1-eta)*n)*common+math.sqrt(eta)*eps)**2+eta*rest)*d/n
            s=np.sum((U@G)*U,axis=1)
            counts[j]+=np.count_nonzero(s<=T),s.sum()
    for (eta,parity),(hits,ssum) in zip(cases,counts):
        extra=2*(1-eta)**2*(A+B if parity else S)
        diag=np.dot(G.diagonal(),2*(2*eta-eta**2)*d*d/n)
        exact_mean=S+extra+diag
        assert abs(ssum/draws-exact_mean)<.025*exact_mean
        print(f"eta={eta:g} parity={parity}: empirical tail {100*hits/draws:.4f}%; mean {ssum/draws:.1f}, analytic {exact_mean:.1f}")
    for j,ans in [(0,p),(1,p2)]:
        assert abs(counts[j,0]/draws-ans)<6*math.sqrt(ans*(1-ans)/draws)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("theory")
    p.add_argument("--draws",type=int,default=1000000)
    p.add_argument("--seed",type=int,default=9132026)
    p.add_argument("--maxell",type=int,default=100)
    p.add_argument("--threshold",type=float,default=1388.)
    a=p.parse_args()
    main(a.theory,a.draws,a.seed,a.maxell,a.threshold)
