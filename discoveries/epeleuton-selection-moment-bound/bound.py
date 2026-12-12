"""Exact population-moment sensitivity benchmark for the epeleuton phase 2 trial."""
from fractions import Fraction as F
from math import factorial

LO,HI=2,15
B0,B1,B2=F('-2.864'),F('1.455'),F('-.0117')

def trim(p):
    while p and not p[-1]: p.pop()
    return p

def negative_remainder(a,b):
    a=a[:]
    while len(a)>=len(b):
        power=len(a)-len(b)
        c=a[-1]/b[-1]
        for j,x in enumerate(b): a[power+j]-=c*x
        trim(a)
    return [-v for v in a]

def sign_changes(a):
    s=[(x>0) - (x<0) for x in a if x]
    return sum(j!=k for j,k in zip(s,s[1:]))

def certificate():
    # Multiply rate inequality by the positive sum of rate^k/k! over k=2..15
    # and divide by rate^2. Coefficients ordered from constant to leading.
    p=[F(0)]*(HI-LO+2)
    for k in range(LO,HI+1):
        p[k-LO] -= (B0+B1*k+B2*k*k)/factorial(k)
        p[k-LO+1] += F(1,factorial(k))
    seq=[p,[i*p[i] for i in range(1,len(p))]]
    while r:=negative_remainder(seq[-2],seq[-1]):
        seq.append(r)
    left=sign_changes(v[0] for v in seq)
    right=sign_changes(v[-1] for v in seq)
    assert p[0]>0 and left==right
    # Optional independent exact implementation, not required for the certificate.
    try: import sympy as sy
    except ImportError: pass
    else: assert sy.Poly.from_list(p[::-1],sy.Symbol('x')).count_roots(0,sy.oo)==0
    # Bound continues to hold when only a patient-specific fraction of events
    # are marked as medically attended, independently of other events.
    assert B2<=0 and -B0+B2*HI*(HI-1)>0
    return p[0],left,right

def cond(rate):
    p=[rate**k/factorial(k) for k in range(LO,HI+1)]
    z=sum(p)
    return sum(k*w for k,w in enumerate(p,LO))/z,sum(k*k*w for k,w in enumerate(p,LO))/z

def lower(mu,sd,n):
    return B0+B1*mu+B2*(mu**2+F(n-1,n)*sd**2)

def population_mix(mu,sd,n):
    rates=[F('0.00001'),F('9.50'),F('9.55')]
    pairs=list(map(cond,rates))
    cols=[[F(1),*t] for t in pairs]
    w=[list(x)+[y] for x,y in zip(zip(*cols),(F(1),mu,mu**2+F(n-1,n)*sd**2))]
    for i in range(3):
        j=next(j for j in range(i,3) if w[j][i]);w[i],w[j]=w[j],w[i]
        a=w[i][i];w[i]=[c/a for c in w[i]]
        for j in range(3):
            if j!=i:
                a=w[j][i];w[j]=[b-a*c for b,c in zip(w[j],w[i])]
    p=[r[-1] for r in w]
    assert all(z>0 for z in p) and sum(p)==1
    assert sum(w*a for w,(a,b) in zip(p,pairs))==mu
    assert sum(w*b for w,(a,b) in zip(p,pairs))==mu**2+F(n-1,n)*sd**2
    return rates,p,sum(w*x for w,x in zip(p,rates))

mu,sd=F('3.97'),F('3.60')
if __name__=='__main__':
    print('Sturm: polynomial at zero, variations at zero/infinity:',certificate())
    print('Nominal lower bound, n=29 and n=31:',*[f'{float(lower(mu,sd,n)):.6f}' for n in [29,31]])
    min_mu,max_mu,max_sd=F('3.965'),F('3.975'),F('3.605')
    assert B1+2*B2*max_mu>0
    print('Conservative bound allowing rounding:',float(lower(min_mu,max_sd,31)))
    rates,p,y=population_mix(mu,sd,29)
    print('Near-extremal rates and post-selection mixture:',list(zip(map(float,rates),map(float,p))))
    print('No-effect follow-up mean in this mix:',float(y))
    assert lower(mu,sd,29)<=y<F('2.584')
