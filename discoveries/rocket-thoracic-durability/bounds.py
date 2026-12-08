"""Aggregate-only outcome and missing-data bounds for two published trials."""
from fractions import Fraction
from itertools import product
from math import comb, erf, sqrt, ceil
from functools import lru_cache

def rd(a,n,b,m):
    return Fraction(a,n)-Fraction(b,m)

@lru_cache(None)
def exact(a,n,b,m):
    t=a+b
    w=lambda u:comb(n,u)*comb(m,t-u)
    cut=w(a)
    return float(Fraction(sum(w(u) for u in range(max(0,t-m),min(n,t)+1) if w(u)<=cut),comb(n+m,t)))

def show(name,a,n,b,m):
    print(name,(a,n,b,m), 'RDpp',round(100*float(rd(a,n,b,m)),6),
          'Fisher p',round(exact(a,n,b,m),8))

def basic(x):
    p,q=x[0]/x[1],x[2]/x[3]
    return p-q,p*(1-p)/x[1]+q*(1-q)/x[3]

def int_vats():
    lo=[None]*3
    hi=[None]*3
    nn=0
    for n in range(278,294):
        m=549-n
        for a,c,b,d in product(range(n-278+1),range(n-277+1),range(m-256+1),range(m-255+1)):
            r3=rd(57+a,n,70+b,m)
            r12=rd(45+c,n,46+d,m)
            key=n,a,c,b,d
            for i,r in enumerate((r3,r12,r12-r3)):
                if lo[i] is None or r<lo[i][0]:lo[i]=(r,key)
                if hi[i] is None or r>hi[i][0]:hi[i]=(r,key)
            nn+=1
    # Independent extremum formula: at fixed n, each RD uses opposite
    # assignments. The two phases' directions can vary independently.
    alt=[]
    for n in range(278,294):
        m=549-n
        a,b=rd(57,n,70+m-256,m),rd(57+n-278,n,70,m)
        c,d=rd(45,n,46+m-255,m),rd(45+n-277,n,46,m)
        alt.append(((a,c,c-b),(b,d,d-a)))
    assert [v[0] for v in lo]==[min(x[0][k] for x in alt)for k in range(3)]
    assert [v[0] for v in hi]==[max(x[1][k] for x in alt)for k in range(3)]
    print('ROCKet 549 VATS assignments',nn)
    for name,l,h in zip(('3m','12m','12m minus 3m'),lo,hi):
        print(name,round(float(100*l[0]),6),round(float(100*h[0]),6),
              'witness (N_K,missing K3,K12,C3,C12)',l[1],h[1])

if __name__=='__main__':
    for name,x in (
        ('ROCKet VATS 3m',(57,278,70,256)),
        ('ROCKet VATS 12m',(45,277,46,255)),
        ('ROCKet non-VATS 3m',(475,2075,505,2083)),
        ('ROCKet all thoracic 3m',(73,340,96,334)),
        ('Wang VATS cough pain 3m',(61,414,88,416)),
        ('Wang VATS cough pain >=3 3m, post hoc',(12,414,26,416)),
        ('ROCKet severe pain 12m',(168,2275,133,2245))):
        show(name,*x)
    v,w=basic((57,278,70,256));x,y=basic((475,2075,505,2083))
    print('Exploratory unadjusted VATS-versus-other RD interaction',
          100*(v-x), 'p', 1-erf(abs(v-x)/sqrt(2*(w+y))))
    int_vats()
    print('Wang surgery cohort lower/upper RDpp under missing outcomes',
          float(100*rd(61,435,88+22,438)),float(100*rd(61+21,435,88,438)))
    print('Wang all-randomized lower/upper RDpp under missing outcomes',
          float(100*rd(61,457,88+41,457)), float(100*rd(61+43,457,88,457)))
    print('ROCKet severe-pain-or-death 12m observed RDpp',
          float(100*rd(220,2327,186,2298)))
    print('ROCKet severe-pain-or-death 12m tipping count of 107 control unresolved, if no treated unresolved events',
          ceil(Fraction(220*2405,2426)-186))
