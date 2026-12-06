import numpy as np
from math import exp,log,pi,sqrt
from scipy.optimize import brentq
from scipy.integrate import quad,solve_ivp
import sympy as sy
R=8.31446261815324
E=6371000.; EM=5.9722e24; G=6.67430e-11
P0=1e-4 # 1 bar in GPa
AV=.602214076 # Å³/cell -> cm³/mol of cells
# Two solid-composition liquid fits, ferric and ferrous, from Table 3 ZH24.
ZH=[(1204.764,21.350,3.626,.009340,34.526,68.644,35.271),(1180.114,24.220,3.382,.01231,35.794,71.103,36.595)]
D20=[(1204.764,23.195,3.216,.009340,34.526,68.644,35.271),(1180.114,26.947,2.803,.01231,35.794,71.103,36.595)]
KOM=[(6.88,148,5.8,9e-5,5.1,.56),(13.16,128,3.85,4.7e-5,4.5,1.4)]

def qs(M):
 v,k,k1,k2,a,b,c=M
 return (P0,(3*k-5*P0)/2,(9*k*k1-36*k+35*P0)/8,(9*k*k*k2+9*k*k1*k1-63*k*k1+143*k-105*P0)/16)
def bm(y,T,M):
 v,k,k1,k2,a,b,c=M; q1,q2,q3,q4=qs(M)
 h=y**(-2/3)-1
 return y**(-5/3)*(q1+h*(q2+h*(q3+h*q4)))+(T-3000)/1000*(a-b*y+c*y*y)
def root(P,T,M):
 # Compression branch continued through the reference state.
 # If roots lie above unit volume, select the first crossing in volume.
 grid=np.linspace(.22,1.6,220)
 for a,b in zip(grid[:-1],grid[1:]):
  if bm(a,T,M)>=P and bm(b,T,M)<=P:
   z=brentq(lambda y:bm(y,T,M)-P,a,b,xtol=5e-15)
   assert (bm(z+.000001,T,M)-bm(z-.000001,T,M))<0
   return z
 raise ValueError((P,T,M))
def vinet(P,T,M):
 v,k,k1,a,delta,kap=M
 w=brentq(lambda w:3*k*(1-w)*w**-2*exp(1.5*(k1-1)*(1-w))-P,.2,1.05)
 return v*w**3*exp(a*exp(-delta/kap*(1-w**(3*kap)))*(T-298))
def primitive(y,T,M):
 V,k,k1,k2,a,b,c=M; q1,q2,q3,q4=qs(M)
 return (-3*q4/(8*y**(8/3))+(-q3/2+3*q4/2)/y**2+(-3*q1/2+3*q2/2-3*q3/2+3*q4/2)/y**(2/3)+(-3*q2/4+3*q3/2-9*q4/4)/y**(4/3)+(T-3000)/1000*(a*y-b*y*y/2+c*y**3/3))
def integral(P,T,M,Plo=P0):
 y0=root(Plo,T,M); y1=root(P,T,M); v0=M[0]
 return v0*(y1*P-y0*Plo-primitive(y1,T,M)+primitive(y0,T,M))
def dV(P,T,F=ZH):
 # Two Fe atoms per simulation cell: the factor of 2 in the
 # disproportionation reaction cancels the factor of 1/2 per atom.
 return AV*(root(P,T,F[0])*F[0][0]-root(P,T,F[1])*F[1][0])+vinet(P,T,KOM[0])-vinet(P,T,KOM[1])
def check_integral(P,T,F=ZH,Plo=P0):
 bmterm=AV*(integral(P,T,F[0],Plo)-integral(P,T,F[1],Plo))
 vi=quad(lambda p:vinet(p,T,KOM[0])-vinet(p,T,KOM[1]),Plo,P,epsabs=1e-9)[0]
 num=quad(lambda p:dV(p,T,F),Plo,P,epsabs=1e-8)[0]
 assert abs(bmterm+vi-num)<1e-5
 return -1000*num/(R*T*log(10)) # pressure-only log10(K3) shift, Pilo to P at fixed T
def structure(Mrad,Rrad,f):
 m=Mrad*EM;r=Rrad*E;crho=10000.; rho=3*m/(4*pi*r**3)
 cr=(3*f*m/(4*pi*crho))**(1/3)
 mr=(1-f)*rho*crho/(crho-f*rho)
 pc=4*pi*G*mr/3*(.5*mr*(r*r-cr*cr)+(crho-mr)*cr*cr*(1-cr/r))
 num=quad(lambda x:mr*G*(f*m+4*pi/3*mr*(x**3-cr**3))/x**2,cr,r)[0]
 assert abs(pc/num-1)<1e-10
 return rho,mr,pc/1e9
def adiabat(P,Ts,Ps):
 def rhs(p,T):
  t=T[0]
  a=3.622e-5*exp(-2.377e-5*t-.0106*p)
  rho=2870-.082*t+162*p**.58
  cp=627+.411*t-.211*p
  return 1e9*a*t/(rho*cp)
 return solve_ivp(rhs,(Ps,P),[Ts],rtol=1e-10,atol=1e-9).y[0,-1]
y,T,q1,q2,q3,q4,a,b,c=sy.symbols('y T q1 q2 q3 q4 a b c',positive=True)
f=(-3*q4/(8*y**sy.Rational(8,3))+(-q3/2+3*q4/2)/y**2+(-3*q1/2+3*q2/2-3*q3/2+3*q4/2)/y**sy.Rational(2,3)+(-3*q2/4+3*q3/2-9*q4/4)/y**sy.Rational(4,3)+(T-3000)/1000*(a*y-b*y*y/2+c*y**3/3))
g=y**sy.Rational(-5,3)*sum(q*(y**sy.Rational(-2,3)-1)**i for i,q in enumerate((q1,q2,q3,q4)))+(T-3000)/1000*(a-b*y+c*y*y)
assert sy.simplify(sy.diff(f,y)-g)==0
for M,r,T,Ps in [(2,1.3,2689,.8),(4,1.5,3042,.7),(5,1.6,2989,.6)]:
 for f in (.3,.7):
  den,man,dp=structure(M,r,f);P=Ps+dp;t=adiabat(P,T,Ps)
  print(f, M, 'bulk/mantle densities',den/1000,man/1000,'CMB P/T',P,t,'pressure-only dlogK3',check_integral(P,t,ZH,Ps),
        'dV(P,T) ZH vs D20',dV(P,t),dV(P,t,D20))
for P in [1,25,55,100,140,200,300,500]:
 print('isothermal dV',P,[(T,round(dV(P,T),5),round(dV(P,T,D20),5)) for T in (2500,3000,4000,4500)])
for M in (2,3,4,5):
 print('Fig2',M,*[(f,s,tuple(round(x,2) for x in structure(M,s*1.23*(M/2.04)**.589,f))) for f in (.3,.7) for s in (.8,)])

# Alternate independent EOS evaluation and bisection.
def bm9(y,T,M):
 v0,k,k1,k2,a,b,c=M
 em=y**(-2/3)-1
 return ((3*P0+1.5*(3*k-5*P0)*em+3*(9*k*k1-36*k+35*P0)/8*em**2
          +3*(9*k*k*k2+9*k*k1*k1-63*k*k1+143*k-105*P0)/16*em**3)/(3*y**(5/3))
         +(T-3000)/1000*(a-b*y+c*y*y))
def inv2(P,T,M):
 lo,hi=.25,1.15
 assert bm9(lo,T,M)>P>bm9(hi,T,M)
 for _ in range(55):
  mid=(lo+hi)/2
  if bm9(mid,T,M)>P:lo=mid
  else:hi=mid
 return (lo+hi)/2
def dV2(P,T,F):
 a,b=(inv2(P,T,M)*M[0] for M in F)
 return .602214076*(a-b)+vinet(P,T,KOM[0])-vinet(P,T,KOM[1])
for T in (2500,3000,3500,4000,4217.637281253567,4500,5000):
 p=brentq(lambda p:dV2(p,T,ZH),250,500)
 assert abs(p-brentq(lambda p:dV(p,T,ZH),250,500))<1e-6
 assert dV2(350,T,D20)<0 and dV2(500,T,D20)<0
 print('high-P zero GPa T=',round(T,2),round(p,6))
for F in (ZH,D20):
 T=4217.637281253567
 val=quad(lambda p: dV2(p,T,F),363.0441949139913,432.4932366388073)[0]
 delta=-1000*val/(R*T*log(10))
 print('fixed T 4M-earth to 5M-earth nominal pressures log10 K3 delta',delta)
P=432.4932366388073;T=4217.637281253567
for F in (ZH,D20):
 l=(check_integral(P+.1,T,F,.6)-check_integral(P-.1,T,F,.6))/.2
 assert abs(l+1000*dV2(P,T,F)/(R*T*log(10)))<1e-8
 print('local log10 K3/GPa finite difference',l)
