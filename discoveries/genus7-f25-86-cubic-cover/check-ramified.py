"""Exact cubic-cover congruence for the other remaining 86-point candidate."""
from sympy import Poly, Symbol, cancel, discriminant, factor_list

t=Symbol("t"); x=Symbol("x")
B=x**3-10*x**2+29*x-25
R=cancel(t**3*B.subs(x,t**-1+25*t+10)).expand()
assert R==1+20*t+204*t**2+1265*t**3+5100*t**4+12500*t**5+15625*t**6
M=lambda z:Poly(z,t,modulus=3)
factors=factor_list(M(R))[1]
assert len(factors)==1 and factors[0][0].degree()==6 and factors[0][1]==1
P=M((1+5*t)**8*R)
left=P*M((1-t)**4)
assert any(k%2 for _,k in factor_list(left)[1])
print("A cyclic cubic is impossible: the mod-3 numerator identity would require a square.")
s3=P.exquo(M((1+5*t)**2))*M((1-t)**2)
good=[d for d in range(1,7) if s3.rem(M((1-t**d)**2)).is_zero]
assert good==[1,3]
print("Possible degrees of totally ramified base places in a non-Galois cubic:",good)
assert s3.exquo(M((1-t)**8))==M(R)
assert Poly(B,x,modulus=3)==Poly(x**3+2*x*x+2*x+2,x,modulus=3)
# At total degree 4, D would have genus 3 and N >= 50, so sum of roots <= 6.
# For nonnegative roots the elementary symmetric polynomials satisfy Maclaurin.
candidates=[]
for d in range(7):
    if d%3!=1: continue
    for e2 in range(d*d//3+1):
        if e2%3!=2:continue
        for e3 in range(d**3//27+1):
            if e3%3!=1:continue
            p=x**3-d*x*x+e2*x-e3
            candidates.append((str(p),int(discriminant(p,x))))
assert len(candidates)==2 and all(d<0 for _,d in candidates)
print("Genus-three sign curve impossible; polynomial/discriminant:",candidates)
