"""Explicit check on the opposite (minimal-trace) descent in characteristic five."""
from fractions import Fraction as Q
from sympy import Poly,symbols,gcd
from explicit_witness import field
z=symbols('z')
P=Poly(z**3+3*z+2,z,modulus=5)
B=Poly(z**3-z**2-1,z,modulus=5)
assert gcd(P,P.diff()).degree()==gcd(B,B.diff()).degree()==gcd(P,B).degree()==0
# The two cubic double covers share only infinity, so the biquadratic
# normalization has seven tame geometric branch locations. Hence
# 2g-2=-8+7*2=6 (g=4).
traces=[2,-1]
for i in range(2,8):traces.append(-traces[-1]-5*traces[-2])
counts=[]
for n in range(1,5):
    q,mod,add,mul,power=field(n)
    chi={x: (0 if x==0 else 1 if power(x,(q-1)//2)==1 else -1) for x in range(q)}
    c=[1,1,2]  # infinities of the cubic, cubic, and monic sextic quotients
    for x in range(q):
        xx=mul(x,x);xxx=mul(x,xx)
        a=mul(2,add(add(xxx,mul(3,x)),2))
        b=mul(2,add(add(xxx,mul(4,xx)),4))
        for j,y in enumerate((a,b,mul(a,b))):c[j]+=1+chi[y]
    N=sum(c)-2*(q+1)
    assert N==q+1-4*traces[n]
    counts.append(N)
    print('Degree',n,'quotients',c,'smooth curve count',N)
L=[Q(1)]; power_sums=[5**n+1-x for n,x in enumerate(counts,1)]
for i in range(1,5):
    L.append(-sum(L[i-j]*power_sums[j-1] for j in range(1,i+1))/i)
poly=L+[5*L[3],25*L[2],125*L[1],625]
assert Poly(sum(u*z**(8-j) for j,u in enumerate(poly)),z)==Poly((z*z+z+5)**4,z)
assert traces[7]==559 and 5**7+1-4*traces[7]==75890
print('Frobenius polynomial (T^2+T+5)^4, F_78125 count 75890')
