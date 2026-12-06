from itertools import product
import sympy as s
x=s.symbols('x')
def V(sturm,t):
 vals=[s.sign(r.eval(t)) for r in sturm]
 v=[m for m in vals if m]
 return sum(a!=b for a,b in zip(v,v[1:]))
for T in [2,3]:
 count=[];brute=0
 for e2,e3,e4 in product(range(-20,21),range(-40,41),range(-80,81)):
  k=T+3
  B=256*e2+576*T+864
  C=256*e3+384*e2+432*T+432
  D=256*e4+192*e3+144*e2+108*T+81
  if not(0<=B<=96*k*k and 0<=C<=16*k**3 and 0<=D<=k**4):continue
  brute+=1
  R=s.Poly(x**4-T*x**3+e2*x*x-e3*x+e4,x)
  S=R.sqf_part()
  a,b=s.Rational(-718,1000),s.Rational(16718,1000)
  assert S.eval(a) and S.eval(b)
  E=S.sturm()
  if V(E,a)-V(E,b)!=S.degree():continue
  f=s.factor(R.as_expr().subs(x,x+8))
  count.append(str(f))
 print(T,brute,len(count),sorted(count),flush=True)
