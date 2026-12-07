"""Sharp bounds conditional on rounded public binary margins, not survival analysis."""
from fractions import Fraction as F
from itertools import product

def numerators(n,p):
    return [k for k in range(n+1) if (2*p-1)*n <= 200*k < (2*p+1)*n]

def margins(n,r,l,d,mode):
    out=set()
    for R in numerators(n,r):
        for L,D in product(numerators(R,l),numerators(R,d)):
            vals={"relapse":[L],"death":[D],"union":range(max(L,D), min(R,L+D)+1)}
            out.update((F(R,n),F(x,n)) for x in vals[mode])
    return sorted(out)

def sharp(a,e,b,f,monotone):
    low_q,high_q=(b,b) if monotone else (max(0,a+b-1),min(a,b))
    assert 0<low_q<=high_q
    ks={low_q,high_q} | {q for q in [e,f,a-e,b-f] if low_q<q<high_q}
    lows=[];highs=[]
    for q in ks:
        # Allocate observed outcomes to selected-only or always-selected.
        l1,h1=max(0,e-a+q),min(e,q)
        l0,h0=max(0,f-b+q),min(f,q)
        lows.append((l1-h0)/q)
        highs.append((h1-l0)/q)
    return min(lows),max(highs)

def show(label,bounds):
    return label+": "+" .. ".join(f"{float(100*x):.6f}" for x in bounds)+" pp"

for mode in ("relapse","death","union"):
    A=margins(244,88,7,10,mode)
    C=margins(243,76,33,14,mode)
    for label,mon in (("unrestricted",False),("monotone",True)):
        B=[sharp(a,e,b,f,mon) for (a,e),(b,f) in product(A,C)]
        print(show(f"{mode}, always remitters, {label}",(min(x[0] for x in B),max(x[1] for x in B))))
    observed=[e-f for (a,e),(b,f) in product(A,C)]
    full=[(1-a+e)-(1-b+f) for (a,e),(b,f) in product(A,C)]
    print(show(f"{mode}, documented postremission event among all assigned",(min(observed),max(observed))))
    print(show(f"{mode} or nonremission among all assigned",(min(full),max(full))))

# Allow all active post-remission deaths to conceal a relapse, even with zero overlap,
# while allowing no placebo deaths to conceal a relapse.
A=margins(244,88,7,10,"union")
C=margins(243,76,33,14,"relapse")
gap=max(e-f for (a,e),(b,f) in product(A,C))
print(show("maximum active-minus-placebo documented/hidden-through-death relapse risk",(gap,gap)))
print("Rounding-compatible counts")
for n,r,l,d in [(244,88,7,10),(243,76,33,14)]:
    for R in numerators(n,r):
        print(n,R,numerators(R,l),numerators(R,d))

A=margins(244,88,7,10,"relapse")
C=margins(243,76,33,14,"relapse")
from math import ceil
# At the smallest overlap, allocate the added event mass within always-remitters.
needed=min(ceil(244*(f-b+max(0,a+b-1)-e)) for (a,e),(b,f) in product(A,C))
assert needed == 15, needed
for hidden in (needed-1,needed):
    U=max(sharp(a,e+F(hidden,244),b,f,False)[1] for (a,e),(b,f) in product(A,C))
    print(show(f"{hidden} additional active documented events: maximal always-remitter relapse contrast",(U,U)))
