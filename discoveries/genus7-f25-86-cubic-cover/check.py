"""Exact arithmetic for the trace -6 cubic-cover obstruction."""
from itertools import product
from sympy import Poly, Symbol, factor_list

T=Symbol("T")
Q=25
def ell_trace(trace,n):
    a,b=2,trace
    for _ in range(n):
        a,b=b,trace*b-Q*a
    return a

N={n:Q**n+1-ell_trace(-6,n)-6*ell_trace(-9,n) for n in (1,2)}
E={n:Q**n+1-ell_trace(-6,n) for n in (1,2)}
assert N=={1:86,2:454}
assert E=={1:32,2:640}
assert (N[2]-N[1])%6==2
def partitions(n,lower):
    if n==0:
        yield ()
    for d in range(lower,n+1):
        for t in partitions(n-d,d): yield (d,*t)

print("C and base elliptic point counts:",N,E)
options=[]
for r,i in product(range(7),range(33)):
    if 2*r+3*i==3*E[1]-N[1]:
        partitions_here=list(partitions(6-r,2))
        options.append((r,i,partitions_here))
assert options==[(2,2,[(2,2),(4,)]),(5,0,[])]
assert not any((2*rest.count(2))%6==(N[2]-N[1])%6
               for _,_,possibilities in options for rest in possibilities)
print("Cyclic cubic branch cases:", options)
print("All excluded by extension-field orbit counts.")

def mod3(p):
    return Poly(p,T,modulus=3)

# Compare either ramified analogue or Frobenius standard characteristic factor
# to the product for the quadratic sign-cover permutation representation.
for type_,a,b in [
    ("split",(1-T)**2,(1-T)**2),
    ("transposition",1-T*T, (1-T)*(1+T)),
    ("3-cycle",1+T+T*T,(1-T)**2),
    ("simple ramification",1-T,1-T),
]:
    assert mod3(a)==mod3(b), type_

left=mod3((1-T)**2*(1+T*T)**6)
s3=[]
# The degree sum of totally ramified places is at most 6 by Hurwitz.
# For order-three inertia the sign cover splits (q = 1 modulo 3).
for degree_sum in range(7):
    for rr in partitions(degree_sum,1):
        f=mod3(1)
        for d in rr: f*=mod3((1-T**d)**2)
        pd,remainder=left.div(f)
        if not remainder.is_zero:
            continue
        gD=7-degree_sum
        assert pd.degree()==2*gD
        s3.append((rr,gD,pd))
assert [p[:2] for p in s3]==[((),7),((1,),6)]
for rr,gD,pd in s3:
    print(f"Totally ramified base degrees {rr}; discriminant genus {gD}; numerator mod 3: {factor_list(pd.as_expr(), modulus=3)[1]}")
