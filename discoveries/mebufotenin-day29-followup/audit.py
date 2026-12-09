"""Day-29 sensitivity from published summaries; no patient-level records."""
from fractions import Fraction as F
from itertools import product

N={'comparator':74,'arm8':46,'arm12':73}
O={'comparator':68,'arm8':43,'arm12':68}
Y={'comparator':F('5.5'),'arm8':F('12.5'),'arm12':F('11.1')} # improvement, observed arm mean
M={k:N[k]-O[k] for k in N}

def score(a,b):
    def v(k,m):
        return (O[k]*Y[k]+M[k]*m)/N[k]
    lo=v(a,-60)-v(b,60)
    hi=v(a,60)-v(b,-60)
    both=(Y[a]-Y[b])/(F(M[a],N[a])+F(M[b],N[b]))
    lab=f'{a} vs {b}'
    print(f'{lab}: scale-only mean interval {float(lo):+.4f} to {float(hi):+.4f}; symmetric departure tipping magnitude {float(both):.4f} points')
    print(f'  means among unmeasured at that tip: {float(Y[a]-both):+.4f} and {float(Y[b]+both):+.4f}')
    print(f'  minimum with only treated arm changed: {float(v(a,-60)-Y[b]):+.4f}; only comparator changed: {float(Y[a]-v(b,60)):+.4f}')
    assert v(a,-60)-Y[b]>0 and Y[a]-v(b,60)>0 and lo<0<hi

def possible(k,p):
    # All integer ratios that round to the whole percent in the paper,
    # allowing any crude numerator denominator between assessed and assigned.
    return [(r,n) for n in range(O[k],N[k]+1) for r in range(n+1)
            if F(2*p-1,2)<=100*F(r,n)<F(2*p+1,2)]

def binary(label,a,p,b,q):
    ac=possible(a,p); bc=possible(b,q)
    # Each reported responder must have an observed endpoint; the denominators
    # may include some missing people treated as not having responded.
    gaps=[F(x+ia,N[a])-F(y+ib,N[b])
          for (x,_),(y,_) in product(ac,bc)
          for ia,ib in product(range(M[a]+1),range(M[b]+1))]
    print(f'{label}, {a} vs {b}: rounded inputs {ac} / {bc}')
    print(f'  all missing-outcome and rounding assignments: {100*float(min(gaps)):+.4f} to {100*float(max(gaps)):+.4f} percentage points')
    assert min(gaps)>0
    # Independently minimize and maximize the two full-group risks before
    # subtracting; no pairwise assignment assumptions enter this check.
    assert min(gaps)==F(min(x for x,_ in ac),N[a])-F(max(y for y,_ in bc)+M[b],N[b])
    assert max(gaps)==F(max(x for x,_ in ac)+M[a],N[a])-F(min(y for y,_ in bc),N[b])

print('Assessed:',O,'unmeasured:',M)
for a in ('arm8','arm12'):score(a,'comparator')
binary('Response', 'arm8', 35,'comparator',12)
binary('Response','arm12',34,'comparator',12)
binary('Remission','arm8',26,'comparator',8)
binary('Remission','arm12',18,'comparator',8)
